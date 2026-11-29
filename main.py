"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input) with
keys "timestamps" and "values", writes one JSON line per matching .out file
in MAKEFUN_OUTPUT_DIR (default /output) with keys "label" and "onset_time".

Approach (all in log10 amplitude space, where changes are multiplicative):
  1. Split inactive floor readings from active ones with a 1-D Otsu split on
     log values, accepted only when the low cluster is genuinely low
     (geomean < 0.25) and well separated (ratio > 2x).
  2. Robustly smooth the active series with a rolling median (kills isolated
     sensor glitches) and apply rules A/B/C for insufficient_data.
  3. Fit three change-point models by exhaustive scan with prefix sums:
     step (constant/constant), rise (constant/linear), spike (3-segment).
     Pick by fit quality plus shape checks (is the end still rising?
     did the level recover toward baseline after a peak?).
  4. Onset is the change point of the winning model.
"""
import json
import math
import os

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def med(a):
    b = sorted(a)
    n = len(b)
    if n == 0:
        return 0.0
    return b[n // 2] if n % 2 else 0.5 * (b[n // 2 - 1] + b[n // 2])


def log10(x):
    return math.log10(x) if x > 0 else -9.0


def otsu_threshold(xs):
    """Best 2-class split of sorted xs by between-class variance.

    Returns (index, low_mean, high_mean) or None.
    """
    n = len(xs)
    if n < 4:
        return None
    total = sum(xs)
    s1 = 0.0
    best = None
    for i in range(n - 1):
        s1 += xs[i]
        n1 = i + 1
        n2 = n - n1
        if n2 < 2:
            break
        m1 = s1 / n1
        m2 = (total - s1) / n2
        d = m2 - m1
        score = n1 * n2 * d * d
        if best is None or score > best[0]:
            best = (score, i, m1, m2)
    return best


def active_mask(values):
    """True for readings that are active (not low inactive floor)."""
    n = len(values)
    if n == 0:
        return []
    logs = sorted(log10(v) for v in values)
    split = otsu_threshold(logs)
    if split is None:
        return [True] * n
    _, i, m1, m2 = split
    # Accept the split as floor/active only when the low cluster is
    # genuinely a low floor in absolute terms and clearly separated.
    if 10.0 ** m1 < 0.25 and (m2 - m1) > math.log10(2.0):
        thr = 0.5 * (logs[i] + logs[i + 1])
        return [log10(v) > thr for v in values]
    return [True] * n


def rolling_median(a, w=5):
    """Median filter; kills isolated glitches, keeps real level shifts."""
    n = len(a)
    h = w // 2
    out = []
    for i in range(n):
        lo = i - h
        if lo < 0:
            lo = 0
        hi = i + h + 1
        if hi > n:
            hi = n
        out.append(med(a[lo:hi]))
    return out


def prefix(a):
    p = [0.0]
    for x in a:
        p.append(p[-1] + x)
    return p


def seg_sse(ps, ps2, i, j):
    """SSE of a constant fit to s[i:j] from prefix sums."""
    n = j - i
    if n <= 0:
        return 0.0
    s = ps[j] - ps[i]
    s2 = ps2[j] - ps2[i]
    v = s2 - s * s / n
    return v if v > 0.0 else 0.0


def seg_lin_sse(pt, pt2, ps, pts, ps2, i, j):
    """SSE of a linear fit of s vs t over s[i:j] from prefix sums."""
    n = j - i
    if n <= 1:
        return 0.0
    st = pt[j] - pt[i]
    stt = pt2[j] - pt2[i]
    ss = ps[j] - ps[i]
    sts = pts[j] - pts[i]
    ss2 = ps2[j] - ps2[i]
    sxx = stt - st * st / n
    sxy = sts - st * ss / n
    syy = ss2 - ss * ss / n
    if sxx <= 1e-12:
        return syy if syy > 0 else 0.0
    v = syy - sxy * sxy / sxx
    return v if v > 0.0 else 0.0


def lin_fit_end(pt, pt2, ps, pts, i, j, t_end):
    """Fitted value at t_end of the linear fit over s[i:j]."""
    n = j - i
    if n <= 1:
        return ps[j] - ps[i] if n == 1 else 0.0
    st = pt[j] - pt[i]
    stt = pt2[j] - pt2[i]
    ss = ps[j] - ps[i]
    sts = pts[j] - pts[i]
    sxx = stt - st * st / n
    if sxx <= 1e-12:
        return ss / n
    slope = (sts - st * ss / n) / sxx
    inter = ss / n - slope * st / n
    return inter + slope * t_end


def rule_c(t, s):
    """True when a clear upward departure sits only at the very end with
    2-5 elevated readings and its midpoint is < 7 days before the end."""
    n = len(s)
    if n < 11:
        return False
    base = med(s[:-6])
    early = med(s[:max(6, n // 4)])
    for k in (2, 3, 4, 5):
        if n < k + 8:
            continue
        tail = s[n - k:]
        pre = s[n - k - 8:n - k]
        if med(tail) - med(pre) <= 0.13:
            continue
        if med(tail) - base <= 0.13:
            continue
        # No earlier confirmed departure before the tail.
        if abs(med(pre) - early) > 0.09:
            continue
        # A return to an earlier high regime is not rule C.
        if abs(med(tail) - early) < 0.08:
            continue
        # A transient that decayed back before the end is not rule C.
        if s[-1] - base < 0.10:
            continue
        midpoint = 0.5 * (t[n - k - 1] + t[n - k])
        if t[-1] - midpoint < 7.0:
            return True
    return False


def rise_onset(t, s, j):
    """Onset of a gradual rise: first time the smoothed level departs
    sustainably above the upper pre-change operating level.

    The change-point scan's split lands early when the pre-change series
    drifts or alternates between operating levels, so the split time alone
    is a poor onset. The 90th percentile of the pre-change segment tracks
    the upper operating level; the first 4-reading median above it by 0.04
    in log10 (~10%) marks the departure.
    """
    pre = sorted(s[:j])
    if len(pre) < 6:
        return t[j]
    ub = pre[min(len(pre) - 1, int(0.90 * (len(pre) - 1)))]
    thr = ub + 0.04
    for i in range(len(s) - 3):
        if med(s[i:i + 4]) > thr:
            return t[i]
    return t[j]


def classify(t, v):
    """Return (label, onset_time or None)."""
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    mask = active_mask(v)
    ta = [t[i] for i in range(n) if mask[i]]
    va = [log10(v[i]) for i in range(n) if mask[i]]
    m = len(ta)
    # Rule A: fewer than 15 active readings.
    if m < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days.
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None
    s = rolling_median(va, 5)
    # Rule C: tail-only departure with 2-5 elevated readings.
    if rule_c(ta, s):
        return "insufficient_data", None

    ps = prefix(s)
    ps2 = prefix([x * x for x in s])
    pt = prefix(ta)
    pt2 = prefix([x * x for x in ta])
    pts = prefix([ta[i] * s[i] for i in range(m)])
    null_sse = seg_sse(ps, ps2, 0, m)

    # Candidate change points: >=6 readings spanning >=10 days before,
    # >=7 readings spanning >=14 days after (confirmed-change geometry).
    cands = []
    for j in range(6, m - 6):
        if ta[j - 1] - ta[0] < 10.0:
            continue
        if ta[-1] - ta[j] < 14.0:
            continue
        cands.append(j)
    if not cands:
        return "no_change", None

    # Step model: constant / constant.
    best_step = None
    for j in cands:
        e = seg_sse(ps, ps2, 0, j) + seg_sse(ps, ps2, j, m)
        if best_step is None or e < best_step[0]:
            best_step = (e, j)
    # Rise model: constant / linear-in-log.
    best_rise = None
    for j in cands:
        e = seg_sse(ps, ps2, 0, j) + seg_lin_sse(pt, pt2, ps, pts, ps2, j, m)
        if best_rise is None or e < best_rise[0]:
            best_rise = (e, j)

    def seg_mean(i, j):
        return (ps[j] - ps[i]) / (j - i)

    # Noise scale from first differences of the smoothed series.
    diffs = [abs(s[i + 1] - s[i]) for i in range(m - 1)]
    sigma = 1.4826 * med(diffs) / 1.4142 if diffs else 0.05
    if sigma < 0.01:
        sigma = 0.01

    step_sse, step_j = best_step
    rise_sse, rise_j = best_rise
    pre_step = seg_mean(0, step_j)
    post_step = seg_mean(step_j, m)
    step_jump = post_step - pre_step
    pre_rise = seg_mean(0, rise_j)
    end_rise = lin_fit_end(pt, pt2, ps, pts, rise_j, m, ta[-1])
    rise_total = end_rise - pre_rise

    # Spike detection from binned medians.
    spike = None
    nb = max(5, min(12, m // 6))
    bins = []
    for b in range(nb):
        lo = b * m // nb
        hi = (b + 1) * m // nb
        if hi > lo:
            bins.append((med(ta[lo:hi]), med(s[lo:hi]), lo, hi))
    if len(bins) >= 5:
        peak_i = max(range(len(bins)), key=lambda k: bins[k][1])
        if 0 < peak_i < len(bins) - 1:
            pre_level = med(s[:bins[1][3]])
            post_level = med(s[bins[-2][2]:])
            peak_level = bins[peak_i][1]
            if (peak_level - pre_level > 0.10
                    and peak_level - post_level > 0.07
                    and post_level - pre_level < 0.5 * (peak_level - pre_level)):
                # Onset: first reading crossing halfway baseline->peak.
                thr = pre_level + 0.5 * (peak_level - pre_level)
                pk_lo = bins[peak_i][2]
                j1 = pk_lo
                while j1 > 0 and s[j1 - 1] > thr:
                    j1 -= 1
                # Recovery: first index after the peak back below halfway.
                j2 = bins[peak_i][3]
                while j2 < m and s[j2] > thr:
                    j2 += 1
                if j1 >= 6 and m - j2 >= 7 and ta[j1 - 1] - ta[0] >= 10.0 \
                        and ta[-1] - ta[j2] >= 0.0 \
                        and j2 - j1 >= 5 and ta[j2 - 1] - ta[j1] >= 2.0:
                    e3 = (seg_sse(ps, ps2, 0, j1)
                          + seg_sse(ps, ps2, j1, j2)
                          + seg_sse(ps, ps2, j2, m))
                    spike = (e3, j1, pre_level, peak_level, post_level)

    # Still rising at the very end? (last quarter, 2nd half vs 1st half)
    q = m // 4
    end_trend = 0.0
    if q >= 4:
        end_trend = med(s[m - q // 2:]) - med(s[m - q:m - q // 2])

    if spike is not None and spike[0] < 0.85 * step_sse:
        return "spike_recovery", round(ta[spike[1]], 4)
    if rise_total > 0.07 and rise_sse < 0.9 * step_sse and end_trend > 0.03:
        return "sustained_rise", round(rise_onset(ta, s, rise_j), 4)
    if step_jump > 0.07 and step_jump > 2.5 * sigma and step_sse < 0.8 * null_sse:
        return "step_stable", round(ta[step_j], 4)
    return "no_change", None


def process(indir, outdir):
    try:
        names = sorted(os.listdir(indir))
    except OSError:
        return
    os.makedirs(outdir, exist_ok=True)
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        try:
            with open(os.path.join(indir, name), "r", encoding="utf-8") as f:
                data = json.loads(f.readline())
            t = [float(x) for x in data["timestamps"]]
            v = [float(x) for x in data["values"]]
            label, onset = classify(t, v)
        except Exception:
            label, onset = "no_change", None
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(outdir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    process(indir, outdir)


if __name__ == "__main__":
    main()
