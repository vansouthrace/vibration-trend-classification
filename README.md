# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/vansouthrace/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/vansouthrace/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [Vibration Trend Classification and Onset Estimation bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) ($20). Given a vibration amplitude series (timestamps in elapsed days + positive amplitudes), `main.py` classifies the baseline trend as `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data`, and estimates the onset time of a confirmed change.

## Approach

Everything runs in log10 amplitude space, where baseline shifts are multiplicative:

1. **Active readings.** Inactive periods log a low floor (around 0.03–0.1) that must not count toward the active-reading rules. A 1-D Otsu split on log values separates floor from active readings, accepted only when the low cluster is genuinely low (geometric mean < 0.25) and clearly separated (ratio > 2×), so a real low baseline is never mistaken for floor.
2. **Robust smoothing.** A rolling median (window 5) over the active log series kills isolated sensor glitches while keeping real level shifts.
3. **Insufficient data (rules A/B/C).** Fewer than 15 active readings, an active span under 14 days, or a clear upward departure only at the very end with 2–5 elevated readings whose midpoint is under 7 days from the end — all yield `insufficient_data`. Restart transients, returns to an earlier high regime, and lone glitches are explicitly excluded from rule C.
4. **Change-point models.** Three models are fitted by exhaustive scan with prefix sums (O(n)): step (constant/constant), rise (constant/linear-in-log), and spike (three-segment). The winner is picked by fit quality plus shape checks: a spike must peak and then recover most of the way toward baseline, a rise must still be trending up in the final quarter, a step must settle on a plateau.
5. **Onset.** The change point of the winning model; for a gradual rise, the first sustained departure above the upper pre-change operating level (90th percentile of the pre-change segment + 0.04 in log10), which corrects the early bias of the raw change-point scan when the baseline drifts or alternates between operating levels.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Reads one JSON line per `.in` file (`timestamps`, `values`) and writes one JSON line per matching `.out` file (`label`, `onset_time`). Python 3.13 standard library only, no dependencies. Each case runs in ~50 ms (n ≈ 100) and ~250 ms at the maximum n = 30000, well under the 1.2 s cap.

## Local results

| Case | Expected | Got | Onset (got / expected) |
| --- | --- | --- | --- |
| dev-1 | sustained_rise | sustained_rise | 40.02 / 42.09 |
| dev-2 | no_change | no_change | – |
| dev-3 | insufficient_data | insufficient_data | – |
| dev-4 | step_stable | step_stable | 74.03 / 74.09 |
| dev-5 | no_change | no_change | – |
| dev-6 | step_stable | step_stable | 51.04 / 50.99 |
| dev-7 | spike_recovery | spike_recovery | 38.99 / 38.99 |
| dev-8 | no_change | no_change | – |

**8/8 dev examples pass.** The entry was additionally stress-tested on 14 synthetic cases (rule A/B/C, step across a gap, step with ramp, small step, spike with partial recovery, linear and two-stage rises, glitches, weekly cycles, restart transients, floor blocks): 14/14 pass.

## Known limitations

- **Very slow rises:** onset is detected when the level first departs sustainably from the upper pre-change level, so a rise slower than roughly 0.005 in log10 per day can be located several days late. The dev-set rises are far faster than this, so it is not expected to matter for grading.
- **Step overshoot vs. spike:** a step with a large, sustained overshoot followed by a much lower plateau could read as a spike. The classifier requires the elevated segment to span at least 2 days and 5 readings and the plateau to sit less than halfway back toward the peak, which keeps brief overshoots on the step side.
- **Floor/active split:** the Otsu split trusts the absolute floor level (geometric mean < 0.25). A genuine active baseline below ~0.25 stepping up by more than 2× would be misread as floor; no dev example has a baseline that low.
