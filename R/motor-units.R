# Motor-unit accessors: discharge pulse trains, firing statistics, and spatial
# action-potential maps derived from an hdemg_decomposition.

#' Motor-unit discharge pulse trains
#'
#' Returns the discharge instants of every decomposed motor unit in tidy form.
#'
#' @param decomposition An `hdemg_decomposition` from [hdEMGDecompose()].
#' @return A data frame with one row per discharge: `unit` (integer),
#'   `discharge` (sample index), and `time_sec` (discharge time in seconds).
#' @seealso [hdEMGDecompose()], [muFiringStats()]
#' @export
#' @examples
#' sim <- make_hdemg_sim(n_units = 2, duration_sec = 3, grid = c(4, 4),
#'                       noise_sd = 0.005, seed = 1)
#' dec <- hdEMGDecompose(sim, n_units = 4, extension_factor = 10, seed = 1)
#' head(muPulseTrains(dec))
muPulseTrains <- function(decomposition) {
  stopifnot(inherits(decomposition, "hdemg_decomposition"))
  sr <- decomposition$sampling_rate
  pt <- decomposition$pulse_trains
  if (!length(pt)) {
    return(data.frame(unit = integer(0), discharge = integer(0),
                      time_sec = numeric(0)))
  }
  do.call(rbind, lapply(seq_along(pt), function(u) {
    data.frame(unit = u, discharge = pt[[u]],
               time_sec = (pt[[u]] - 1) / sr, stringsAsFactors = FALSE)
  }))
}

#' Check for overlapping motor-unit discharge trains
#'
#' Compares each pair of active units once, matching discharges one to one
#' after a constant time shift. A short train can be almost entirely
#' contained in a longer train even when their rate of agreement is low.
#' Inspect the waveforms and recruitment periods of such pairs before
#' pooling discharges. Coincidence alone does not establish duplication.
#'
#' @param decomposition An `hdemg_decomposition` from [hdEMGDecompose()].
#' @param tol Non-negative integer matching tolerance in samples.
#'   The default is 2 ms rounded to samples, with a minimum of one sample.
#' @param max_lag Non-negative integer maximum absolute shift in samples.
#'   The default is 20 ms rounded to samples. Use zero for no shift.
#' @return A data frame with one row per unordered pair of active units.
#'   `unit_a` and `unit_b` identify the two trains, `n_a` and `n_b` give
#'   their lengths, and `matched` is the largest number of paired events.
#'   `lag` is the shift added to train B (smallest maximising lag, or
#'   `NA` for no matches). `roa` is `matched / (n_a + n_b - matched)`.
#'   `fraction_shorter` is `matched / min(n_a, n_b)`. This diagnostic
#'   leaves the decomposition unchanged.
#' @seealso [muPulseTrains()], [muActionPotentialMaps()], [matchMotorUnits()]
#' @export
#' @examples
#' sim <- make_hdemg_sim(n_units = 2, duration_sec = 3, grid = c(4, 4),
#'                       noise_sd = 0.005, seed = 1)
#' dec <- hdEMGDecompose(sim, n_units = 4, extension_factor = 10, seed = 1)
#' muTrainOverlap(dec)
muTrainOverlap <- function(decomposition, tol = NULL, max_lag = NULL) {
  stopifnot(inherits(decomposition, "hdemg_decomposition"))
  sr <- decomposition$sampling_rate
  if (is.null(tol)) tol <- max(1L, round(0.002 * sr))
  if (is.null(max_lag)) max_lag <- round(0.020 * sr)
  samples <- function(n) {
    is.numeric(n) && length(n) == 1L && is.finite(n) &&
      n >= 0 && n <= .Machine$integer.max && n == floor(n)
  }
  stopifnot(samples(tol), samples(max_lag))
  pt <- decomposition$pulse_trains
  if (length(pt) < 2L) {
    return(data.frame(unit_a = integer(), unit_b = integer(), n_a = integer(),
                      n_b = integer(), matched = integer(), lag = integer(),
                      roa = numeric(), fraction_shorter = numeric()))
  }
  pairs <- utils::combn(seq_along(pt), 2L)
  a <- pairs[1L, ]
  b <- pairs[2L, ]
  n <- lengths(pt)
  scores <- Map(function(i, j) {
    .hd_roa(pt[[i]], pt[[j]], tol, as.integer(max_lag))
  }, a, b)
  hits <- vapply(scores, `[[`, integer(1), "matched")
  lag <- vapply(scores, `[[`, integer(1), "lag")
  lag[hits == 0L] <- NA_integer_
  data.frame(unit_a = a, unit_b = b, n_a = n[a], n_b = n[b],
             matched = hits, lag = lag, roa = hits / (n[a] + n[b] - hits),
             fraction_shorter = hits / pmin(n[a], n[b]))
}

#' Motor-unit firing statistics
#'
#' Per-unit discharge-rate and recruitment statistics: the mean discharge rate,
#' the mean and coefficient of variation of the inter-spike interval, the
#' recruitment (first discharge) and derecruitment (last discharge) times, and
#' the decomposition quality (pulse-to-noise ratio and silhouette).
#'
#' @param decomposition An `hdemg_decomposition` from [hdEMGDecompose()].
#' @return A data frame with one row per motor unit and columns `unit`,
#'   `n_discharges`, `discharge_rate` (Hz), `mean_isi_sec`, `cov_isi`,
#'   `recruitment_sec`, `derecruitment_sec`, `pnr_db`, `sil`.
#' @references De Luca, C.J. et al. (1982). Behaviour of human motor units in
#'   different muscles during linearly varying contractions. J Physiol 329:113-128.
#' @seealso [hdEMGDecompose()], [muPulseTrains()]
#' @export
#' @examples
#' sim <- make_hdemg_sim(n_units = 2, duration_sec = 3, grid = c(4, 4),
#'                       noise_sd = 0.005, seed = 1)
#' dec <- hdEMGDecompose(sim, n_units = 4, extension_factor = 10, seed = 1)
#' muFiringStats(dec)
muFiringStats <- function(decomposition) {
  stopifnot(inherits(decomposition, "hdemg_decomposition"))
  sr <- decomposition$sampling_rate
  dur <- decomposition$n_time / sr
  pt <- decomposition$pulse_trains
  q <- decomposition$quality
  if (!length(pt)) {
    return(data.frame(
      unit = integer(0), n_discharges = integer(0), discharge_rate = numeric(0),
      mean_isi_sec = numeric(0), cov_isi = numeric(0),
      recruitment_sec = numeric(0), derecruitment_sec = numeric(0),
      pnr_db = numeric(0), sil = numeric(0)))
  }
  rows <- lapply(seq_along(pt), function(u) {
    sp <- sort(pt[[u]])
    isi <- diff(sp) / sr
    data.frame(
      unit = u, n_discharges = length(sp),
      discharge_rate = length(sp) / dur,
      mean_isi_sec = if (length(isi)) mean(isi) else NA_real_,
      cov_isi = if (length(isi) > 1L && mean(isi) > 0) {
        stats::sd(isi) / mean(isi)
      } else {
        NA_real_
      },
      recruitment_sec = (sp[1] - 1) / sr,
      derecruitment_sec = (sp[length(sp)] - 1) / sr,
      pnr_db = q$pnr_db[u], sil = q$sil[u], stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' Motor-unit action-potential maps
#'
#' Spike-triggered average of the raw HD-sEMG for each motor unit, yielding the
#' multi-channel action-potential waveform and its peak-to-peak amplitude across
#' the electrode grid (the spatial "map" used to localise the unit).
#'
#' @param decomposition An `hdemg_decomposition` from [hdEMGDecompose()].
#' @param window_ms Half-window in milliseconds averaged around each discharge
#'   (default 15).
#' @return A length-`n_units` list; each element has `waveform`
#'   (`(2*w+1) x n_channels` spike-triggered average), `amplitude` (per-channel
#'   peak-to-peak), `map` (the amplitude reshaped to the `rows x cols` grid, or
#'   `NULL` if the grid is unknown), and `peak_channel` (the strongest channel).
#' @references Farina, D. et al. (2016). Reflections on the evolution of
#'   surface EMG decomposition. J Electromyogr Kinesiol 26:39-46.
#' @seealso [hdEMGDecompose()]
#' @export
#' @examples
#' sim <- make_hdemg_sim(n_units = 2, duration_sec = 3, grid = c(4, 4),
#'                       noise_sd = 0.005, seed = 1)
#' dec <- hdEMGDecompose(sim, n_units = 4, extension_factor = 10, seed = 1)
#' maps <- muActionPotentialMaps(dec)
#' maps[[1]]$peak_channel
muActionPotentialMaps <- function(decomposition, window_ms = 15) {
  stopifnot(inherits(decomposition, "hdemg_decomposition"))
  stopifnot(is.numeric(window_ms), length(window_ms) == 1L, window_ms > 0)
  sig <- decomposition$signal
  sr <- decomposition$sampling_rate
  grid <- decomposition$grid
  N <- nrow(sig); M <- ncol(sig)
  w <- max(1L, as.integer(round(window_ms / 1000 * sr)))
  offs <- (-w):w

  lapply(decomposition$pulse_trains, function(sp) {
    sp <- sp[sp > w & sp <= (N - w)]
    if (!length(sp)) {
      wave <- matrix(NA_real_, length(offs), M)
    } else {
      acc <- matrix(0, length(offs), M)
      for (s in sp) acc <- acc + sig[s + offs, , drop = FALSE]
      wave <- acc / length(sp)
    }
    amp <- apply(wave, 2, function(v) max(v) - min(v))
    map <- if (!is.null(grid) && length(grid) == 2L &&
               prod(grid) == M) {
      matrix(amp, nrow = grid[1], ncol = grid[2])
    } else {
      NULL
    }
    list(waveform = wave, amplitude = amp, map = map,
         peak_channel = if (all(is.na(amp))) NA_integer_ else which.max(amp))
  })
}

#' Match decomposed motor units to a reference decomposition
#'
#' Scores a decomposition against a reference set of motor-unit discharge
#' patterns with a lag-aware rate-of-agreement (RoA): for each reference unit the
#' best-matching decomposed unit is found (allowing a constant latency of up to
#' `max_lag` samples), and the RoA -- the fraction of discharges the two share
#' within `tol` samples, `matched / (n_a + n_b - matched)` -- is reported. This
#' scores cross-tool *recovery* ("did we recover the units a reference finds, and
#' which do we miss") rather than bit-identical agreement, so a constant latency
#' between two decompositions does not penalise a correct match.
#'
#' @param decomposition An `hdemg_decomposition` from [hdEMGDecompose()].
#' @param reference The reference decomposition: a list of integer discharge-
#'   sample vectors (one per reference unit), or a `PhysioExperiment` carrying
#'   them in metadata `reference_mupulses` (e.g. from [readHDEMG()]).
#' @param tol Matching tolerance in samples (default 1).
#' @param max_lag Maximum constant latency in samples to search when matching
#'   (default 0 = exact alignment; use a few milliseconds' worth for cross-tool
#'   scoring).
#' @return A data frame (class `mu_match`), one row per reference unit, with
#'   columns `ref_mu`, `n_discharges`, `matched_unit`, `roa_lag_aware`,
#'   `roa_no_lag`, `lag`, `pnr_db`, `sil`.
#' @references Holobar A, Minetto MA, Farina D (2014). Accurate identification of
#'   motor unit discharge patterns from high-density surface EMG and validation
#'   with a novel signal-based performance metric. J Neural Eng 11:016008.
#' @seealso [hdEMGDecompose()], [readHDEMG()], [muPulseTrains()]
#' @export
#' @examples
#' # Score a decomposition against the simulator's known discharge times.
#' sim <- make_hdemg_sim(n_units = 2, duration_sec = 3, grid = c(4, 4),
#'                       noise_sd = 0.005, seed = 1)
#' dec <- hdEMGDecompose(sim, n_units = 4, extension_factor = 10, seed = 1)
#' matchMotorUnits(dec, sim$spikes, tol = 2, max_lag = 5)
matchMotorUnits <- function(decomposition, reference, tol = 1L, max_lag = 0L) {
  stopifnot(inherits(decomposition, "hdemg_decomposition"))
  if (inherits(reference, "PhysioExperiment")) {
    if (!requireNamespace("S4Vectors", quietly = TRUE)) {
      stop("matchMotorUnits() on a PhysioExperiment requires the S4Vectors ",
           "package.", call. = FALSE)
    }
    reference <- S4Vectors::metadata(reference)$reference_mupulses
  }
  if (is.null(reference) || !length(reference)) {
    stop("no reference motor units to match against (empty `reference`).",
         call. = FALSE)
  }
  reference <- lapply(reference, as.integer)
  tol <- as.integer(tol); max_lag <- as.integer(max_lag)
  pt <- decomposition$pulse_trains
  q  <- decomposition$quality
  rows <- lapply(seq_along(reference), function(i) {
    ref <- reference[[i]]
    if (!length(pt)) {
      return(data.frame(ref_mu = i, n_discharges = length(ref),
                        matched_unit = NA_integer_, roa_lag_aware = 0,
                        roa_no_lag = 0, lag = 0L, pnr_db = NA_real_, sil = NA_real_))
    }
    la   <- lapply(seq_along(pt), function(u) .hd_roa(ref, pt[[u]], tol, max_lag))
    roas <- vapply(la, function(x) x$roa, numeric(1))
    u    <- which.max(roas)
    data.frame(ref_mu = i, n_discharges = length(ref), matched_unit = u,
               roa_lag_aware = roas[u],
               roa_no_lag = .hd_roa(ref, pt[[u]], tol, 0L)$roa,
               lag = la[[u]]$lag,
               pnr_db = q$pnr_db[u], sil = q$sil[u])
  })
  out <- do.call(rbind, rows)
  class(out) <- c("mu_match", "data.frame")
  out
}
