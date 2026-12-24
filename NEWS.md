# PhysioHDEMG 0.3.0

* `hdEMGDecompose()` now screens for partial duplicates across all search
  paths using timing and multichannel waveform evidence. The shorter train
  is saved in `partial_duplicates` for review and excluded from summaries.
  Set `resolve_partial = FALSE` to disable this final step.
* `hdEMGDecompose(extended_search = TRUE)` now searches across time
  intervals and groups similar waveforms within irregular discharge trains.
  When a waveform group is accepted, its mixed parent is excluded from
  unit counts and summaries. Use `search$mixed_parent` to look up the
  original train and filters in `mixed_parents`. The legacy `parent`
  column is now `NA`. The default search is unchanged.
* `muTrainOverlap()` reports lag-adjusted agreement and the fraction of
  the shorter train matched for each pair of active units.
* With a band-pass filter, `hdEMGDecompose()` now uses spare candidate
  slots to search for units obscured by previously detected waveforms.
  Set `residual_search = FALSE` for the previous search. The extra pass
  preserves accepted trains and checks the quality and timing of each
  new train before and after refitting its spatial filter.
* A degenerate fixed-point update now skips that seed instead of failing
  during convergence testing.

* `hdEMGDecompose()` now tries a short, noise-weighted temporal matched
  filter on rejected candidates. It retains the original quality thresholds
  and checks agreement with the initial discharges. The result includes
  `temporal_filters` for replay. Set `temporal_refinement = FALSE` to
  reproduce the previous detection procedure.

* `hdEMGDecompose()` now limits noise amplification during whitening using
  the lower tail of the covariance spectrum. This improves separation of
  simulated motor units on redundant grids. Quality gates are unchanged.

* `hdEMGDecompose()` now stops refining an unchanged discharge set, marks
  exclusion intervals during peak selection and avoids a dense diagonal
  matrix for whitening. Lag comparisons sort the two trains once.

# PhysioHDEMG 0.2.1

## Documentation

* `?PhysioHDEMG` now answers: a package help page gives one paragraph on what the
  package is for, the main entry points grouped by task, and where to go next.
* A vignette carries one task end to end on synthetic or bundled data, offline,
  and is built and run by `R CMD check`.
* Runnable `@examples` added or corrected across 4 help pages. Each runs
  offline in seconds, writes nothing outside `tempdir()`, and is executed by
  `R CMD check`; anything needing a device, a download or an optional backend is
  fenced with the reason stated.

# PhysioHDEMG 0.2.0

- `readHDEMG()`: read an HD-sEMG electrode-grid recording from an HDF5 file (a
  `signal` dataset and a `sampling_rate`, an optional `grid`, and an optional
  `reference_mus` group of per-unit discharge-sample vectors) into a
  `PhysioExperiment`, orienting the signal to time x channels and carrying any
  bundled reference decomposition in metadata `reference_mupulses`. The on-disk
  ingest counterpart of `hdemgToPhysioExperiment()`; requires `rhdf5`.
- `matchMotorUnits()`: match a decomposition to a reference motor-unit set with a
  lag-aware rate-of-agreement -- for each reference unit, the best-matching
  decomposed unit (allowing a constant latency up to `max_lag`) and the fraction
  of discharges the two share within `tol`. Scores cross-tool *recovery* ("which
  reference units did we recover, and which did we miss") rather than
  bit-identical agreement.


# PhysioHDEMG 0.1.1

## Validation & features

- Validated `hdEMGDecompose()` against **openhdemg** on a real 64-channel HD-sEMG
  recording (VAL-12/VAL-13): it recovers **4 of 5 reference motor units at
  rate-of-agreement 0.79-0.99** (lag-aligned). (An earlier report of ~0.02
  agreement was a measurement artifact from omitting the constant decomposition
  lag when matching discharge times; lag alignment is standard and PhysioHDEMG's
  own `test-decompose.R` already uses it.)
- Added a `bandpass` argument to `hdEMGDecompose()` for zero-phase band-pass
  conditioning of real HD-sEMG (e.g. `bandpass = c(20, 500)`). Documented that
  real recordings need lower quality thresholds (`pnr_threshold ~ 20`,
  `sil_threshold ~ 0.85`) than the clean-data defaults.

# PhysioHDEMG 0.1.0

- Initial release: HD-sEMG I/O, simulation, convolutive blind-source-separation
  motor-unit decomposition, firing statistics, and action-potential maps.
