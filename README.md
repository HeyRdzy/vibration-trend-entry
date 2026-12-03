[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/HeyRdzy/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/HeyRdzy/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): classify a vibration time series into `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data`, with an onset time for genuine changes.

## The entry

`main.py` — pure Python 3.13, standard library only. It reads one JSON line per `.in` file from `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line per matching `.out` in `MAKEFUN_OUTPUT_DIR` (default `/output`).

Pipeline (all thresholds relative to the series' own robust scale, in log10 space — scale-free across the 0.02–78.8 amplitude range):

1. **Floor split** — inactive periods log low floor readings; an iterative largest-gap split separates them from active readings (interleaved floors need ≥ 6 low/high switches, so a spike or step is never mistaken for a floor).
2. **Rules A/B** — fewer than 15 active readings, or an active span under 14 days, means `insufficient_data` regardless of shape.
3. **Glitch removal** — isolated 1–2 point excursions vs a local median, never flagging the first/last 2 readings (an elevated tail reading is not a glitch).
4. **Change scan** — prefix-sum scan for the split with the strongest departure (t-stat ≥ 6, departure ≥ 0.065 dex), with a first-3-post-readings guard against reach-back.
5. **Shape classification** — recovery toward baseline → `spike_recovery`; still rising at the end (late-third slope / curvature) → `sustained_rise`; flat at a new level → `step_stable`; a slow rise whose scan split lands late is caught by a pre-split level + end-rise check and timed by a value-space line intersection.
6. **Onset** — quadratic kink for linear/accelerating rises, low crossing for strongly concave (slowing) rises (decided by a gap-robust residual concavity test), half-departure crossing for steps and spikes, midpoint of the bracketing readings.
7. **Rule C** — a clear upward departure only at the very end (2–5 elevated readings, under 7 days) means `insufficient_data`; a return to an earlier high regime, a tail transient, or a lone glitch does not trigger it.

## Verification

- Dev examples: **8/8** (onsets within 4 days of the reference brackets).
- Synthetic suite (75 cases generated from the brief: all labels × temporary effects — gaps, floor readings, glitches, restart transients, recurring levels, cycles, heavy-tailed correlated noise): **73/75**. Remaining misses are onset errors on two weak/slow rises, labels correct.
- Stress: **252–306 ms per case at n = 30,000** (cap 1.2 s, interpreter start included).
- Deterministic: byte-identical outputs across repeated runs.

## License

MIT — see [LICENSE](LICENSE).
