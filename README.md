[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/argasap87/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/argasap87/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Machines rarely fail loudly — they drift, step, or spike first, and the hard
part is telling those apart from a sensor that just went quiet, a restart
hiccup, or a lone glitch. This entry works in log-amplitude, first finds the
dead floor (the widest gap in the low tail of the readings) and throws it
away, then runs two independent change detectors that must agree: a
log-CUSUM that fires on sustained departure from the early baseline, and a
time-weighted segment-cost scan that finds the single split that best
explains the series. A change only counts if it survives the rule-A/B/C
data gates, persists at least 14 days, and sits on a genuinely new level —
a brief restart transient or a return to an old operating level is not a
step, and a peak that melts back to baseline is a spike, not a rise. Onset
is pinned to the last calm reading before the CUSUM fires, so it lands
inside the bracketing interval instead of mid-ramp.

## Run locally

```sh
MAKEFUN_INPUT_DIR=/path/to/input MAKEFUN_OUTPUT_DIR=/path/to/output python3 main.py
```

Each `*.in` file (one JSON line with `timestamps` and `values`) produces a
matching `*.out` file with `label` and `onset_time`. Python 3.13, standard
library only, no network.
