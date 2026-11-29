[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Petrussilvesterlaia/vibration-trend-20261129/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Petrussilvesterlaia/vibration-trend-20261129/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08` ($20,
winner-take-all). One file, `main.py`, Python 3.13 standard library only,
deterministic, no network access.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

For every `<id>.in` in the input directory (one JSON line with
`timestamps` and `values`), it writes `<id>.out` with one JSON line:
`{"label": ..., "onset_time": ...}` (`onset_time` is `null` unless the
label is a change).

## Method

All levels are compared in log space, since the changes are
multiplicative.

1. **Inactive floor readings** are split off: the largest gap between
   consecutive sorted log values in the lower half of the distribution,
   accepted only when the lower side sits clearly below the series
   median. A heavy-tail outlier cannot fake this gap, because only gaps
   below the median are considered.
2. **Isolated glitches** (one reading far from both neighbours while the
   neighbours agree) are dropped for detection. They still count as
   active readings/timestamps for rules A/B/C.
3. **Rules A/B**: fewer than 15 active readings, or an active span under
   14 days, means `insufficient_data`.
4. **Change search**: the strongest sustained upward level shift is
   found with a mean scan over 10-reading windows; the onset is then
   walked back to the first reading whose forward level (first readings
   within 3 days) is clearly above the pre-change level and stays there
   (persistence + long-horizon validation, so a brief restart transient
   or a run of one operating level is rejected). A short walk-back at a
   lower bar catches slow rises/ramps. The pre-change level comes from a
   20-reading window just before the change region, long enough to mix
   recurring operating levels.
5. **Shape**: a peak that the tail leaves behind is `spike_recovery`; a
   post-onset level that keeps climbing is `sustained_rise`; otherwise
   `step_stable`. A tail level that was already sustained before the
   onset (85th percentile of the pre-onset readings) is recurring
   operating levels, i.e. `no_change`.
6. **Rule C**: with no confirmed change, a clear departure confined to
   the last 2–5 active readings, ending within 7 days of its midpoint,
   means `insufficient_data` — unless it is a return to an earlier high
   regime or a decaying restart transient. Otherwise `no_change`.

## Local results

Dev examples (kit `examples/`): **8/8 labels correct**, every onset
within the 4-day tolerance (largest error −2.1 days on dev-1).

| case | reference | got | onset error |
| ---- | --------- | --- | ----------- |
| dev-1 | sustained_rise / 42.09 | sustained_rise / 40.02 | −2.07 d |
| dev-2 | no_change | no_change | — |
| dev-3 | insufficient_data | insufficient_data | — |
| dev-4 | step_stable / 74.09 | step_stable / 73.78 | −0.31 d |
| dev-5 | no_change | no_change | — |
| dev-6 | step_stable / 50.99 | step_stable / 49.70 | −1.29 d |
| dev-7 | spike_recovery / 38.99 | spike_recovery / 38.00 | −0.99 d |
| dev-8 | no_change | no_change | — |

Also stress-tested on 57 self-made synthetic cases (steps incl. gap
and ramp, linear/accelerating/two-stage/decelerating rises, full and
partial spikes, drift, operating-level mimics, restart transients, and
rules A/B/C): 54/57 labels correct. The remaining misses are
slow-departing synthetic rises whose +16% point falls more than 4 days
after the true onset, and drift/mimic cases that sit within 0.02 log of
the smallest real step — both at the edge of what the data can separate.

A synthetic 30,000-reading series runs in ~0.27 s (limit 1.2 s/case).

## License

MIT — see `LICENSE`.
