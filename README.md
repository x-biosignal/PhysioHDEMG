# PhysioHDEMG

[![r-universe](https://x-biosignal.r-universe.dev/badges/PhysioHDEMG)](https://x-biosignal.r-universe.dev/PhysioHDEMG)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

`PhysioHDEMG` decomposes high-density surface EMG electrode-grid recordings
into motor-unit discharge patterns. It includes simulation, pulse-train and
firing-statistic accessors, spatial motor-unit action-potential maps, and an
optional bridge to the shared `PhysioExperiment` data model.

## Installation

```r
# the containers build on Bioconductor, so its repositories are needed too
install.packages("BiocManager", repos = "https://cloud.r-project.org")
options(repos = c(
  xbiosignal = "https://x-biosignal.r-universe.dev",
  BiocManager::repositories()
))
install.packages("PhysioHDEMG")
```

## Quick start

```r
library(PhysioHDEMG)

sim <- make_hdemg_sim(
  n_units = 2,
  duration_sec = 3,
  grid = c(4, 4),
  noise_sd = 0.005,
  seed = 1
)

decomposition <- hdEMGDecompose(
  sim,
  n_units = 4,
  extension_factor = 10,
  seed = 1
)

muFiringStats(decomposition)

# Inspect where each unit came from when using the optional search.
fit <- hdEMGDecompose(sim, n_units = 4, extension_factor = 10,
                      extended_search = TRUE, seed = 1)
merge(fit$quality, fit$search, by = "unit")
muTrainOverlap(fit)
```

## Main functions

| Function | Purpose |
|---|---|
| `make_hdemg_sim()` | Generate a grid recording with known motor units |
| `hdEMGDecompose()` | Estimate accepted motor-unit discharge patterns |
| `muPulseTrains()` | Return discharges in a tabular form |
| `muFiringStats()` | Summarize discharge rate, timing, and quality measures |
| `muTrainOverlap()` | Compare pairs of trains for shared or nearly contained discharges |
| `muActionPotentialMaps()` | Recover spatial and waveform summaries by unit |
| `hdemgToPhysioExperiment()` | Convert a matrix to the shared ecosystem model |

For a noisy recording, `hdEMGDecompose()` can recover additional units by
learning a short waveform from a rejected candidate's putative discharges.
The filtered peaks must agree with the initial train and pass the same
quality thresholds. Previously accepted trains are kept. Inspect
`lengths(decomposition$temporal_filters) > 1` to identify temporally
refined units, or set `temporal_refinement = FALSE` to skip this step.

### Recordings with overlapping motor units

When `bandpass` is supplied, the function also tries to separate overlapping
units if the initial search found at least one accepted train and left
candidate slots available. It suppresses the waveforms of accepted units
during the search, then estimates new filters on the original whitened
observations. Each new train must be stable after refitting and meet the
thresholds you specified. The extra search takes more time and can miss
short or irregular trains.

For a recording sampled at 2,048 Hz, one setting evaluated on real data is
`bandpass = c(20, 500)`, `extension_factor = 16`, `pnr_threshold = 18`
and `sil_threshold = 0.78`. The thresholds are study-specific. To compare
with the previous search, rerun with `residual_search = FALSE` and use
`matchMotorUnits()` to compare discharge times. Unit numbers can change
when an earlier train is added. For an already conditioned input, set
`residual_search = TRUE` to request this search without another band-pass.

### Recordings with uneven recruitment

When a few strong units dominate part of a contraction, the first search
can repeatedly find the same waveforms. Set `extended_search = TRUE` to
try a peak in each of 16 intervals and to separate groups of waveforms
within irregular trains. This adds computation and is off by default.
Use one contraction at a time, since long pauses can cause a train to fail
the discharge-interval check.

The lower-limb recordings used the 2,048 Hz settings above with
`n_units = 16` and `extended_search = TRUE`.

In `fit$search`, `existing` identifies trains from the preceding steps,
`interval` marks a train found from a time interval, and `group` marks a
train separated from an irregular mixture. When at least one group passes
all checks, the original mixture moves to `fit$mixed_parents`. This keeps
it out of unit counts, discharge totals, firing statistics, maps and
reference matches. If no group passes, the original train stays active.

For a group in row `i`, inspect the original discharges with
`fit$mixed_parents[[fit$search$mixed_parent[i]]]$pulse_train`.
Several groups can share one archive entry. The old `parent` column is
now `NA` because there is no active parent unit. Some events in the
mixture may come from real units that remain unresolved. Recompute older
extended-search results to apply this change.

### Partly overlapping trains

By default, `hdEMGDecompose()` also checks for partial duplicates, even
when extended search is off. A short train can share most of its events
with a much longer one while having a low overall rate of agreement.
The check requires consistent timing and similar multi-electrode waveforms
at events that occur separately. For nearly contained trains with too few
isolated events, it requires strong agreement of the projected signals
outside the event windows as well. See `?hdEMGDecompose` for thresholds.

Only the longer train contributes to counts, firing statistics, maps and
reference matches of a flagged pair. The shorter train is saved intact in
`fit$partial_duplicates`. Each entry gives the surviving `retained_unit`,
the original `pulse_train` and filters, and the evidence for the decision.
Some excluded events may be genuine. The procedure never adds them to
the longer train. Rerun with `resolve_partial = FALSE` to compare results.

Use `muTrainOverlap(fit)` to inspect the remaining pairs. This diagnostic
uses a wider timing tolerance by default and reports the shift that
maximises the match count. The automatic check uses the most frequent
offset. Strong synchrony and similar waveforms can still make different
units difficult to distinguish. Use `tol = 0, max_lag = 0` in
`muTrainOverlap()` to count exact sample coincidences.

Decomposition quality depends on the recording, electrode layout, signal
quality, and thresholds. Returned units and quality measures should be
validated for the intended research protocol.

## Ecosystem role

The package owns HD-sEMG motor-unit decomposition. Conventional EMG features
remain in `PhysioEMG`; common data structures and provenance are supplied by
`PhysioCore` when that optional integration is used.

## Documentation

- [Function reference](https://x-biosignal.r-universe.dev/PhysioHDEMG)
- [Source repository](https://github.com/x-biosignal/PhysioHDEMG)
- [Issue tracker](https://github.com/x-biosignal/PhysioHDEMG/issues)

## Citation

For source installs without a citation file or date, “n.d.” means no date.

```r
desc <- packageDescription("PhysioHDEMG")
if (nzchar(system.file("CITATION", package = desc$Package)) ||
    any(c("Date/Publication", "Date", "Packaged") %in% names(desc))) {
  citation("PhysioHDEMG")
} else {
  bibentry("Manual", title = paste(desc$Package, desc$Title, sep = ": "),
           author = as.person(desc$Author), year = "n.d.",
           note = paste("R package version", desc$Version),
           url = sub(",.*", "", desc$URL))
}
```

See the ecosystem [governance](https://github.com/x-biosignal/PhysioExperiment/blob/main/GOVERNANCE.md),
[support policy](https://github.com/x-biosignal/PhysioExperiment/blob/main/SUPPORT.md),
and [contribution guide](https://github.com/x-biosignal/PhysioExperiment/blob/main/CONTRIBUTING.md).

## Author and license

Author and maintainer: **Yusuke Matsui**. Licensed under the [MIT License](LICENSE).
