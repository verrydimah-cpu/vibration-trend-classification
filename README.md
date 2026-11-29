# Vibration Trend Classification and Onset Estimation

Classifies an irregularly sampled vibration series into one of five labels
(`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`) and estimates the onset time of any change.

Approach: the series is split into active vs. low inactive (floor) readings at
the largest ratio gap in the sorted values, then the `insufficient_data`
count/span rules are applied to the full active set. Isolated sensor glitches
are removed by a neighbor-agreement test, and all level comparisons are done
in log space with a noise-adaptive threshold derived from the median absolute
successive difference. A persistent departure is located with expanding
window medians, verified against a pre/post median gate, screened for
decaying restart transients, and classified by its post-onset block-median
profile: a return to baseline level marks a spike, a still-rising tail marks
a sustained rise, otherwise it is a stable step. Rise onsets are refined by a
log-linear fit over the early growth blocks, and a short elevated tail of
2–5 readings at the very end is reported as `insufficient_data` (rule C).

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

For every `<id>.in` in the input directory (a JSON line with `timestamps`
and `values`), it writes `<id>.out` in the output directory (a JSON line
with `label` and `onset_time`). Python 3.13, standard library only.
