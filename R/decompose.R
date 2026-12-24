# Convolutive blind source separation for HD-sEMG motor-unit decomposition
# (Holobar & Zazula 2007; Negro et al. 2016). The observations are extended and
# whitened, a fixed-point contrast maximisation seeds each source, and a
# convolution-kernel-compensation refinement locks the separation vector onto a
# single motor-unit discharge pattern.

#' Extend a channels x time matrix by delayed copies
#' @keywords internal
#' @noRd
.hd_extend <- function(X, R) {
  M <- nrow(X); N <- ncol(X)
  Xe <- matrix(0, nrow = M * R, ncol = N)
  for (d in seq_len(R) - 1L) {
    if (d == 0L) {
      block <- X
    } else {
      block <- cbind(matrix(0, M, d), X[, seq_len(N - d), drop = FALSE])
    }
    Xe[(d * M + 1L):(d * M + M), ] <- block
  }
  Xe
}

#' Centre and whiten an extended observation matrix
#' @keywords internal
#' @noRd
.hd_whiten <- function(Xe, reg = 1e-8) {
  mu <- rowMeans(Xe)
  Xc <- Xe - mu
  N <- ncol(Xc)
  C <- tcrossprod(Xc) / N
  eg <- eigen(C, symmetric = TRUE)
  d <- eg$values
  # Whitening weak directions can amplify sensor noise until it dominates
  # the activity used for seeding. Estimate its variance near the lower
  # decile of the descending spectrum, tolerating a few null directions.
  # The 10-fold RMS margin is capped at 10% of the leading RMS so that a
  # broad spectrum cannot cause us to discard all of the signal.
  noise_var <- d[ceiling(0.9 * length(d))]
  cutoff <- max(reg * d[1L], min(0.01 * d[1L], 100 * noise_var))
  keep <- d > cutoff
  d <- d[keep]
  V <- eg$vectors[, keep, drop = FALSE]
  Wh <- t(V) * (1 / sqrt(d))
  list(Z = Wh %*% Xc, whiten = Wh, mean = mu)
}

#' Local maxima with a minimum separation (descending-height suppression)
#' @keywords internal
#' @noRd
.hd_bandpass <- function(D, sr, low, high) {
  # dependency-free zero-phase band-pass (FFT brick-wall) for conditioning real
  # HD-sEMG before decomposition; removes DC/baseline drift and high-frequency
  # noise so real motor-unit sources separate cleanly.
  N <- nrow(D)
  fr <- (seq_len(N) - 1L) / N * sr
  fr <- pmin(fr, sr - fr)                     # fold to [0, Nyquist]
  keep <- as.numeric(fr >= low & fr <= high)
  apply(D, 2L, function(x) Re(stats::fft(stats::fft(x) * keep, inverse = TRUE)) / N)
}

.hd_peaks <- function(v, min_dist) {
  n <- length(v)
  if (n < 3L) return(integer(0))
  is_pk <- which(v[2:(n - 1L)] > v[1:(n - 2L)] &
                   v[2:(n - 1L)] >= v[3:n]) + 1L
  if (!length(is_pk)) return(integer(0))
  ord <- is_pk[order(v[is_pk], decreasing = TRUE)]
  # Mark the full exclusion interval once per accepted peak.
  blocked <- logical(n)
  keep <- integer(length(ord))
  count <- 0L
  for (p in ord) {
    if (blocked[p]) next
    count <- count + 1L
    keep[count] <- p
    blocked[max(1L, p - min_dist):min(n, p + min_dist)] <- TRUE
  }
  sort(keep[seq_len(count)])
}

#' One-dimensional 2-means split (spike vs noise peak heights)
#' @keywords internal
#' @noRd
.hd_kmeans2 <- function(vals) {
  u <- unique(vals)
  if (length(u) < 2L) {
    return(list(high = rep(TRUE, length(vals)), centers = c(NA, NA), sil = 0))
  }
  km <- tryCatch(
    stats::kmeans(vals, centers = matrix(c(min(vals), max(vals)), ncol = 1),
                  algorithm = "Lloyd", iter.max = 50),
    error = function(e) NULL)
  if (is.null(km)) {
    thr <- stats::median(vals)
    high <- vals > thr
    return(list(high = high, centers = c(NA, NA), sil = 0))
  }
  hi_cluster <- which.max(km$centers)
  high <- km$cluster == hi_cluster
  list(high = high, centers = as.numeric(km$centers),
       sil = .hd_silhouette2(vals, km$cluster))
}

#' Mean silhouette of a 1-D two-cluster assignment
#' @keywords internal
#' @noRd
.hd_silhouette2 <- function(vals, cluster) {
  cl <- sort(unique(cluster))
  if (length(cl) < 2L) return(0)
  a <- cl[1]; b <- cl[2]
  va <- vals[cluster == a]; vb <- vals[cluster == b]
  sil_one <- function(x, own, other) {
    ai <- mean(abs(x - own))
    bi <- mean(abs(x - other))
    (bi - ai) / max(ai, bi)
  }
  s <- c(vapply(va, function(x) sil_one(x, va, vb), numeric(1)),
         vapply(vb, function(x) sil_one(x, vb, va), numeric(1)))
  mean(s[is.finite(s)])
}

#' Rate of agreement between two spike-index vectors (best integer lag)
#' @keywords internal
#' @noRd
.hd_roa <- function(a, b, tol = 1L, max_lag = 0L) {
  if (!length(a) || !length(b)) return(list(roa = 0, lag = 0L, matched = 0L))
  best <- list(roa = -1, lag = 0L, matched = 0L)
  as <- sort(a)
  b <- sort(b)
  for (lag in (-max_lag):max_lag) {
    matched <- 0L
    bs <- b + lag
    # greedy two-pointer match within tolerance
    j <- 1L
    for (ai in as) {
      while (j <= length(bs) && bs[j] < ai - tol) j <- j + 1L
      if (j <= length(bs) && abs(bs[j] - ai) <= tol) {
        matched <- matched + 1L
        j <- j + 1L
      }
    }
    roa <- matched / (length(a) + length(b) - matched)
    if (roa > best$roa) best <- list(roa = roa, lag = lag, matched = matched)
  }
  best
}

#' Decompose HD-sEMG into motor-unit discharge patterns
#'
#' Decomposes a high-density surface EMG electrode-grid recording into its
#' constituent motor-unit pulse trains by convolutive blind source separation:
#' the channels are extended by delayed copies and whitened, each candidate
#' source is seeded by a fixed-point contrast (log-cosh) maximisation and then
#' refined by convolution-kernel compensation (the separation vector is
#' iteratively set to the average whitened observation at the estimated
#' discharge times), and discharge times are read off by peak detection with a
#' two-class (spike / noise) split. Sources are accepted on a pulse-to-noise
#' ratio and silhouette quality gate, and duplicate units are merged.
#'
#' @param x HD-sEMG data: an `n_time x n_channels` numeric matrix, an
#'   `hdemg_sim` object from [make_hdemg_sim()], or a `PhysioExperiment`
#'   (requires the PhysioCore package).
#' @param n_units Maximum number of distinct initial candidates and maximum
#'   number of returned units (default 8).
#' @param extension_factor Number of delayed copies per channel used to build
#'   the extended observations (default 16).
#' @param sampling_rate Sampling rate in Hz; required when `x` is a bare matrix
#'   (taken from the object otherwise).
#' @param assay_name Assay to use when `x` is a `PhysioExperiment`
#'   (default: the first assay).
#' @param refractory_sec Minimum inter-discharge interval in seconds used for
#'   peak separation (default 0.02).
#' @param pnr_threshold Minimum pulse-to-noise ratio in dB for an accepted unit
#'   (default 26).
#' @param sil_threshold Minimum silhouette for an accepted unit (default 0.9).
#' @param max_iter Maximum fixed-point iterations per source (default 100).
#' @param tol Convergence tolerance on the separation vector (default 1e-4).
#' @param bandpass Optional length-2 numeric `c(low, high)` in Hz to band-pass the
#'   signal (zero-phase) before decomposition. Recommended for real HD-sEMG
#'   (e.g. `c(20, 500)`) to remove baseline drift and high-frequency noise;
#'   `NULL` (default) leaves the signal unchanged.
#' @param seed Optional integer random seed for reproducibility.
#' @param temporal_refinement If `TRUE` (default), try a short temporal matched
#'   filter on candidates that failed the quality gate.
#' @param residual_search Search for additional units after projecting out
#'   the waveforms of accepted units. Enabled by default when `bandpass` is
#'   supplied.
#' @param extended_search If `TRUE`, also search across time intervals and
#'   examine irregular trains for mixtures of waveforms. A mixed parent
#'   with an accepted waveform group is set aside for review. This slower
#'   search is independent of `residual_search` and defaults to `FALSE`.
#' @param resolve_partial If `TRUE` (default), set aside likely partial
#'   duplicates after all search steps. Set to `FALSE` to review the trains
#'   before this final check. The earlier duplicate and mixed-parent checks
#'   still apply.
#'
#' @details
#' Whitening discards directions whose variance is at most 100 times the
#' estimated noise variance (the lower decile of the covariance spectrum).
#' This cutoff is bounded between `1e-8` and `0.01` times the largest
#' eigenvalue. This limits noise amplification on redundant grids but can
#' also suppress weak motor units.
#'
#' Temporal refinement estimates the mean waveform around candidate discharges
#' and weights it by the inverse background covariance, regularised by adding
#' 10 percent of the largest background variance to its diagonal. The window
#' extends 6 ms on either side, capped at 32 samples and half the refractory
#' interval. At least five complete discharge windows and five background
#' windows per filter coefficient are required. Discharges are detected again
#' on the filtered source. Acceptance requires improved PNR, the same PNR and
#' silhouette thresholds, consistent peak polarity, and at least 0.90 agreement
#' with the original train within 2 ms (rounded to samples, minimum one,
#' capped at the window radius) without a lag search. Previously accepted
#' trains take precedence. Quality measures describe the final source on the
#' same recording used to estimate the filters.
#'
#' Residual search requires an accepted unit and unused candidate slots.
#' It estimates a subspace from time-shifted, spike-triggered averages in
#' whitened coordinates. Up to two passes try four peaks each, with at most
#' 16 fixed-point iterations per peak. If the first pass finds no new unit,
#' the second tries a skewness contrast at peaks of the original activity.
#' The search then refits each new projection at the strongest lag of its
#' average waveform. Both estimates must pass the requested quality gates,
#' contain at least five discharges with at least 90 percent of one polarity,
#' and have an inter-discharge interval coefficient of variation at most 0.5.
#' The two trains must agree at least 90 percent after accounting for the
#' refit lag. These safeguards may exclude irregular or brief activity.
#'
#' Extended search can fill unused output slots even if the initial search
#' exhausted its candidate budget. After suppressing regular units, it tries
#' one activity peak in each of 16 time intervals with a skewness contrast.
#' It also examines up to three irregular trains with short intervals. It
#' groups their events by waveform in two principal coordinates, estimates
#' new sources from each group and re-detects discharges on the full record.
#' New candidates require at least ten discharges and must pass the same
#' quality and stability checks as in residual search. For a group and its
#' parent only, a narrower coincidence window tests whether the new train
#' contains distinct discharges.
#'
#' If any group passes all checks, its entire parent train is moved to
#' `mixed_parents` once. The remaining events in that mixture have no
#' validated single-unit assignment. They may include genuine discharges.
#' A parent with no accepted group stays in the output. This step does
#' not remove coincident events from other units or refill freed slots.
#' The final partial-duplicate check compares longer trains first. It
#' requires a unique most frequent time offset within 20 ms (capped at
#' the refractory interval), with at least 20 matches and 70 percent of
#' the shorter train aligned within 0.5 ms of that offset. Windows extend
#' 10 ms each way, capped at half the refractory interval. Times are
#' rounded to samples. Waveforms are averaged over the matched events
#' and over events unique to each train whose windows do not overlap
#' the other train. Each average needs ten complete windows. After
#' subtracting temporal and spatial means, all three pairs of averages
#' must have cosine similarity of at least 0.90.
#'
#' If the shorter train has fewer than ten isolated windows, the check
#' instead requires at least 90 percent containment, similarity of at least
#' 0.95 between the shared and longer-only averages and absolute correlation
#' of the aligned source projections of at least 0.90 outside both trains'
#' windows. These are heuristic safeguards. Independent units with similar
#' waveforms and strong synchrony may still be confused. Only the longer
#' train contributes to summaries of a flagged pair. The shorter train is
#' archived intact. Use [muTrainOverlap()] to inspect the remaining pairs.
#' Unit numbers follow the first discharge of each retained train and can
#' change between runs. Set all three refinement and search flags to
#' `FALSE` for the original spatial decomposition alone.
#'
#' The default quality gate (`pnr_threshold = 26`, `sil_threshold = 0.9`) is tuned
#' for clean data (e.g. [make_hdemg_sim()]). Real HD-sEMG motor units typically
#' have lower quality (PNR ~20-23 dB, silhouette ~0.85-0.92); for real recordings,
#' band-pass the signal (`bandpass = c(20, 500)`) and relax the thresholds
#' (`pnr_threshold ~ 20`, `sil_threshold ~ 0.85`). Where reference discharge
#' times are available, check the agreement with [matchMotorUnits()].
#'
#' @return An `hdemg_decomposition` object with `pulse_trains` (list of
#'   discharge sample indices), a `quality` data frame
#'   (`unit`, `n_discharges`, `discharge_rate`, `pnr_db`, `sil`), the separation
#'   `filters` (one column per unit in whitened coordinates), and a list of
#'   `temporal_filters` in the same order. A scalar 1 denotes no refinement.
#'   For a filter `h` of length `2*k+1`, apply `sum(h * s[(t+k):(t-k)])`
#'   to the spatial projection `s` at sample `t`, with zeros outside the record.
#'   The object retains `signal`/`grid`/`sampling_rate` for downstream
#'   firing statistics and action-potential maps. With `extended_search = TRUE`,
#'   `search` records the origin of each unit (`existing`, `interval` or
#'   `group`). For a group, `search$mixed_parent` indexes the separate
#'   `mixed_parents` list. Each entry contains `pulse_train`, `filter`,
#'   `temporal_filter`, `pnr_db` and `sil` for the original mixture.
#'   The legacy active-unit link `search$parent` is now `NA`.
#'   With `resolve_partial = TRUE`, each entry of `partial_duplicates`
#'   contains the excluded train, filters and quality as above, its
#'   `origin` and `mixed_parent`, the final `retained_unit`, the `lag` added
#'   to the excluded train, `matched`, `fraction_shorter`, minimum waveform
#'   `similarity` and `background_correlation` (`NA` when unused).
#' @references Holobar, A. & Zazula, D. (2007). Multichannel blind source
#'   separation using convolution kernel compensation. IEEE TSP 55(9):4487-4496.
#'   Negro, F. et al. (2016). J Neural Eng 13(2):026027.
#' @seealso [make_hdemg_sim()], [muFiringStats()], [muActionPotentialMaps()]
#' @export
#' @examples
#' sim <- make_hdemg_sim(n_units = 2, duration_sec = 3, grid = c(4, 4),
#'                       noise_sd = 0.005, seed = 1)
#' dec <- hdEMGDecompose(sim, n_units = 4, extension_factor = 10, seed = 1)
#' dec$quality
hdEMGDecompose <- function(x, n_units = 8, extension_factor = 16,
                           sampling_rate = NULL, assay_name = NULL,
                           refractory_sec = 0.02, pnr_threshold = 26,
                           sil_threshold = 0.9, max_iter = 100, tol = 1e-4,
                           bandpass = NULL, seed = NULL,
                           temporal_refinement = TRUE,
                           residual_search = !is.null(bandpass),
                           extended_search = FALSE,
                           resolve_partial = TRUE) {
  parsed <- .hd_input(x, sampling_rate, assay_name)
  D <- parsed$signal            # n_time x n_channels
  sr <- parsed$sampling_rate
  grid <- parsed$grid
  if (!is.null(bandpass)) {
    stopifnot(is.numeric(bandpass), length(bandpass) == 2L,
              bandpass[1] >= 0, bandpass[2] > bandpass[1], bandpass[2] <= sr / 2)
    D <- .hd_bandpass(D, sr, bandpass[1], bandpass[2])
  }
  stopifnot(is.numeric(n_units), length(n_units) == 1L, n_units >= 1)
  stopifnot(is.numeric(extension_factor), length(extension_factor) == 1L,
            extension_factor >= 1)
  stopifnot(is.numeric(refractory_sec), length(refractory_sec) == 1L,
            is.finite(refractory_sec), refractory_sec > 0)
  stopifnot(is.numeric(pnr_threshold), length(pnr_threshold) == 1L,
            is.finite(pnr_threshold))
  stopifnot(is.numeric(sil_threshold), length(sil_threshold) == 1L,
            is.finite(sil_threshold))
  stopifnot(is.logical(temporal_refinement), length(temporal_refinement) == 1L,
            !is.na(temporal_refinement))
  stopifnot(is.logical(residual_search), length(residual_search) == 1L,
            !is.na(residual_search))
  stopifnot(is.logical(extended_search), length(extended_search) == 1L,
            !is.na(extended_search))
  stopifnot(is.logical(resolve_partial), length(resolve_partial) == 1L,
            !is.na(resolve_partial))
  if (!is.numeric(D) || any(!is.finite(D))) {
    stop("the HD-sEMG signal must be a fully finite numeric matrix.",
         call. = FALSE)
  }
  if (!is.null(seed)) set.seed(as.integer(seed))

  N <- nrow(D); M <- ncol(D)
  R <- as.integer(extension_factor)
  if (R >= N) {
    stop("`extension_factor` must be smaller than the number of time samples.",
         call. = FALSE)
  }
  min_dist <- max(1L, as.integer(round(refractory_sec * sr)))

  X <- t(D)                     # channels x time
  Xe <- .hd_extend(X, R)
  wh <- .hd_whiten(Xe)
  Z <- wh$Z                     # P x N whitened
  P <- nrow(Z)
  power <- activity <- colSums(Z^2)

  B <- matrix(0, nrow = P, ncol = 0)     # filters of found units (deflation)
  units <- list()
  target <- as.integer(n_units)
  # attempt many more seeds than the target: seeds land on noise or re-find an
  # already-identified unit (a delayed copy), so a tight budget would leave real
  # units undiscovered
  max_attempts <- max(target * 4L, target + 16L)
  fails <- 0L                               # consecutive unproductive attempts
  max_fails <- max(10L, target)

  for (i in seq_len(max_attempts)) {
    if (length(units) >= target) break      # enough distinct units found
    if (fails >= max_fails) break           # real units appear drained
    # seed from the highest-activity instant not yet explained
    seed_t <- which.max(activity)
    if (activity[seed_t] <= 0) break        # nothing left to explain
    w <- .hd_fixed_point(Z, seed_t, B, max_iter, tol)
    if (is.null(w)) { activity[seed_t] <- 0; next }

    # convolution-kernel-compensation refinement: lock onto one discharge train
    ref <- .hd_refine(w, Z, min_dist, n_iter = 12L)
    w <- ref$w; spikes <- ref$spikes; s <- ref$s

    # advance the seed even when an attempt yields no clean train
    activity[max(1L, seed_t - min_dist):min(N, seed_t + min_dist)] <- 0
    if (length(spikes) < 3L) { fails <- fails + 1L; next }
    # reject a train that duplicates an already-found unit (a delayed copy of
    # the same motor unit re-surfacing at another lag)
    if (.hd_duplicate(spikes, units, min_dist)) { fails <- fails + 1L; next }
    fails <- 0L
    # a new distinct unit: deflate its filter and suppress its discharge
    # footprint so the next seed moves toward a different motor unit
    B <- cbind(B, w)
    for (sp in spikes) {
      activity[max(1L, sp - min_dist):min(N, sp + min_dist)] <- 0
    }
    q <- .hd_quality(s, spikes, min_dist)
    units[[length(units) + 1L]] <- list(
      w = w, spikes = spikes, source = s, pnr = q$pnr, sil = q$sil, h = 1)
  }

  passes <- function(u) {
    is.finite(u$pnr) && u$pnr >= pnr_threshold &&
      is.finite(u$sil) && u$sil >= sil_threshold
  }
  keep <- vapply(units, passes, logical(1))
  slots <- target - length(units)
  rejected <- units[!keep]
  units <- units[keep]
  # Never change an accepted train or feed a fitted filter back into deflation.
  if (temporal_refinement) {
    for (candidate in rejected) {
      u <- .hd_temporal_refine(candidate, sr, min_dist)
      if (!is.null(u) && passes(u) && !.hd_duplicate(u$spikes, units, min_dist)) {
        units[[length(units) + 1L]] <- u
      }
    }
  }
  if (residual_search && slots > 0L && length(units)) {
    units <- .hd_search_residual(Z, power, units, slots, min_dist, max_iter, tol, passes)
  }
  if (extended_search) {
    units <- .hd_extended_search(Z, power, units, target, min_dist, max_iter, tol, passes)
    # Parent links refer to search order. Resolve them once, before sorting
    # or building any of the parallel per-unit outputs.
    parents <- vapply(units, function(u) {
      if (is.null(u$parent)) NA_integer_ else u$parent
    }, integer(1))
    mixed <- unique(parents[!is.na(parents)])
    archived <- lapply(units[mixed], .hd_archive_train)
    if (length(mixed)) {
      units <- units[-mixed]
      parents <- parents[-mixed]
    }
  }

  ord <- seq_along(units)
  if (length(units)) {
    ord <- order(vapply(units, function(u) min(u$spikes), numeric(1)))
    units <- units[ord]
  }
  if (extended_search) {
    origin <- vapply(units, function(u) {
      if (is.null(u$origin)) "existing" else u$origin
    }, character(1))
    mixed_parent <- match(parents[ord], mixed)
  }
  if (resolve_partial) {
    selected <- .hd_partial_duplicates(units, D, sr, min_dist)
    keep <- selected$keep
    duplicates <- lapply(selected$removed, function(pair) {
      j <- pair$index
      pair$index <- NULL
      pair$retained_unit <- match(pair$retained_unit, keep)
      pair$origin <- if (extended_search) origin[j] else "existing"
      pair$mixed_parent <- if (extended_search) mixed_parent[j] else NA_integer_
      c(.hd_archive_train(units[[j]]), pair)
    })
    units <- units[keep]
    if (extended_search) {
      origin <- origin[keep]
      mixed_parent <- mixed_parent[keep]
    }
  }

  pulse_trains <- lapply(units, function(u) u$spikes)
  filters <- if (length(units)) {
    do.call(cbind, lapply(units, function(u) u$w))
  } else {
    matrix(numeric(0), nrow = P, ncol = 0)
  }
  quality <- data.frame(
    unit = seq_along(units),
    n_discharges = vapply(units, function(u) length(u$spikes), integer(1)),
    discharge_rate = vapply(units, function(u) length(u$spikes) / (N / sr),
                            numeric(1)),
    pnr_db = vapply(units, function(u) u$pnr, numeric(1)),
    sil = vapply(units, function(u) u$sil, numeric(1)),
    stringsAsFactors = FALSE
  )

  out <- list(
    pulse_trains = pulse_trains, quality = quality, filters = filters,
    signal = D, grid = grid, sampling_rate = sr, n_time = N,
    n_channels = M, extension_factor = R,
    temporal_filters = lapply(units, function(u) u$h))
  if (extended_search) {
    # Never expose an archive index as an active unit number.
    out$search <- data.frame(unit = quality$unit, origin = origin,
                             parent = rep.int(NA_integer_, length(units)),
                             mixed_parent = mixed_parent)
    out$mixed_parents <- archived
  }
  if (resolve_partial) out$partial_duplicates <- duplicates
  class(out) <- "hdemg_decomposition"
  out
}

.hd_archive_train <- function(u) {
  list(pulse_train = u$spikes, filter = u$w, temporal_filter = u$h,
       pnr_db = u$pnr, sil = u$sil)
}

#' Fixed-point source estimate orthogonal to the supplied directions
#' @keywords internal
#' @noRd
.hd_fixed_point <- function(Z, seed_t, B, max_iter, tol, skew = FALSE) {
  w <- Z[, seed_t]
  if (ncol(B)) w <- w - B %*% crossprod(B, w)
  nw <- sqrt(sum(w^2))
  if (!is.finite(nw) || nw == 0) return(NULL)
  w <- w / nw
  for (it in seq_len(max_iter)) {
    s <- as.vector(crossprod(w, Z))
    # Bounded log-cosh for the main search. Skewness gives a second
    # contrast for asymmetric peaks after the dominant units are removed.
    g <- if (skew) s^2 else tanh(s)
    dg <- if (skew) 2 * mean(s) else mean(1 - g^2)
    next_w <- Z %*% g / ncol(Z) - dg * w
    if (ncol(B)) next_w <- next_w - B %*% crossprod(B, next_w)
    norm <- sqrt(sum(next_w^2))
    if (!is.finite(norm) || norm == 0) return(NULL)
    next_w <- next_w / norm
    if (abs(abs(sum(next_w * w)) - 1) < tol) return(next_w)
    w <- next_w
  }
  w
}

#' CKC refinement: iterate w = mean whitened obs at discharges, keep min-CoV set
#' @keywords internal
#' @noRd
.hd_refine <- function(w, Z, min_dist, n_iter = 12L) {
  best <- list(cov = Inf, w = w, spikes = integer(0),
               s = as.vector(crossprod(w, Z)))
  previous <- NULL
  for (it in seq_len(n_iter)) {
    s <- as.vector(crossprod(w, Z))
    s2 <- s^2
    peaks <- .hd_peaks(s2, min_dist)
    if (length(peaks) < 3L) break
    cl <- .hd_kmeans2(s2[peaks])
    spikes <- peaks[cl$high]
    # The next separation vector depends only on the selected indices.
    # A repeated train has the same score and the next iterate is fixed.
    if (length(spikes) < 3L || identical(previous, spikes)) break
    previous <- spikes
    isi <- diff(spikes)
    cov_isi <- if (length(isi) > 1L && mean(isi) > 0) {
      stats::sd(isi) / mean(isi)
    } else {
      Inf
    }
    if (cov_isi < best$cov) {
      best <- list(cov = cov_isi, w = w, spikes = spikes, s = s)
    }
    # update the separation vector to the average whitened obs at discharges
    w <- rowMeans(Z[, spikes, drop = FALSE])
    nw <- sqrt(sum(w^2)); if (nw == 0) break
    w <- w / nw
  }
  best
}

#' Samples outside all discharge footprints
#' @keywords internal
#' @noRd
.hd_silent <- function(N, spikes, min_dist) {
  silent <- rep(TRUE, N)
  for (sp in spikes) {
    silent[max(1L, sp - min_dist):min(N, sp + min_dist)] <- FALSE
  }
  silent
}

#' Fit one noise-weighted temporal template and re-detect discharges
#' @keywords internal
#' @noRd
.hd_temporal_refine <- function(u, sr, min_dist) {
  if (!is.finite(u$pnr) || !is.finite(u$sil) || length(u$spikes) < 5L) return(NULL)
  k <- min(32L, min_dist %/% 2L, max(1L, round(0.006 * sr)))
  if (k < 1L) return(NULL)
  s <- u$source
  n <- length(s)
  # Only complete windows contribute to the fit. Zero padding preserves
  # the sample origin during detection, including near the two boundaries.
  at <- u$spikes[u$spikes > k & u$spikes <= n - k]
  if (length(at) < 5L) return(NULL)
  quiet <- .hd_silent(n, u$spikes, min_dist)
  quiet[c(seq_len(k), n + 1L - seq_len(k))] <- FALSE
  width <- 2L * k + 1L
  if (sum(quiet) < 5L * width) return(NULL)
  windows <- stats::embed(c(numeric(k), s, numeric(k)), width)
  template <- colMeans(windows[at, , drop = FALSE])
  bg <- windows[quiet, , drop = FALSE]
  cov_bg <- crossprod(bg) / nrow(bg)
  scale <- max(diag(cov_bg))
  if (!is.finite(scale) || scale <= 0) return(NULL)
  diag(cov_bg) <- diag(cov_bg) + 0.1 * scale
  h <- solve(cov_bg, template)
  norm <- sqrt(sum(h^2))
  if (!is.finite(norm) || norm <= 0) return(NULL)
  h <- h / norm
  filtered <- as.vector(windows %*% h)
  peaks <- .hd_peaks(filtered^2, min_dist)
  if (length(peaks) < 5L) return(NULL)
  spikes <- peaks[.hd_kmeans2(filtered[peaks]^2)$high]
  # A matching waveform has positive response regardless of the original
  # source sign. Reject alternating lobes and changes of discharge train.
  if (length(spikes) < 5L || any(filtered[spikes] <= 0)) return(NULL)
  tol <- min(k, max(1L, round(0.002 * sr)))
  if (.hd_roa(u$spikes, spikes, tol = tol)$roa < 0.9) return(NULL)
  q <- .hd_quality(filtered, spikes, min_dist)
  if (!is.finite(q$pnr) || q$pnr <= u$pnr) return(NULL)
  list(w = u$w, spikes = spikes, source = filtered, pnr = q$pnr, sil = q$sil, h = h)
}

#' Pulse-to-noise ratio (dB) and silhouette for a source + discharge set
#'
#' PNR compares the mean squared source at the discharge instants against the
#' silent baseline (all samples outside a refractory window around a discharge),
#' following Holobar et al. (2014). The silhouette measures the separation of the
#' spike vs noise peak-height clusters.
#' @keywords internal
#' @noRd
.hd_quality <- function(s, spikes, min_dist) {
  s2 <- s^2
  silent <- .hd_silent(length(s2), spikes, min_dist)
  peaks <- .hd_peaks(s2, min_dist)
  sil <- if (length(peaks) >= 2L) .hd_kmeans2(s2[peaks])$sil else 0
  # if the discharge footprints cover the whole record there is no silent
  # baseline to compare against -> treat as unquantifiable (reject), not Inf
  denom <- if (any(silent)) mean(s2[silent]) else NA_real_
  pnr <- if (is.finite(denom) && denom > 0) {
    10 * log10(mean(s2[spikes]) / denom)
  } else {
    -Inf
  }
  list(pnr = pnr, sil = sil)
}

#' Reject delayed copies of a previously retained train
#' @keywords internal
#' @noRd
.hd_duplicate <- function(spikes, units, min_dist) {
  for (u in units) {
    if (.hd_roa(u$spikes, spikes, tol = max(1L, min_dist %/% 2L),
                max_lag = min_dist)$roa > 0.3) return(TRUE)
  }
  FALSE
}

#' Coerce the various accepted inputs to a signal matrix + sampling rate + grid
#' @keywords internal
#' @noRd
.hd_input <- function(x, sampling_rate, assay_name) {
  grid <- NULL
  if (inherits(x, "hdemg_sim")) {
    return(list(signal = x$signal, sampling_rate = x$sampling_rate,
                grid = x$grid))
  }
  if (inherits(x, "PhysioExperiment")) {
    if (!requireNamespace("PhysioCore", quietly = TRUE) ||
        !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("Decomposing a PhysioExperiment requires the PhysioCore and ",
           "SummarizedExperiment packages.", call. = FALSE)
    }
    if (is.null(assay_name)) assay_name <- PhysioCore::defaultAssay(x)
    sig <- as.matrix(SummarizedExperiment::assay(x, assay_name))
    sr <- PhysioCore::samplingRate(x)
    g <- S4Vectors::metadata(x)$hdemg_grid
    if (!is.null(g)) grid <- as.integer(g)
    return(list(signal = sig, sampling_rate = sr, grid = grid))
  }
  if (is.matrix(x) || is.data.frame(x)) {
    sig <- as.matrix(x)
    if (!is.numeric(sig)) stop("`x` must be a numeric matrix.", call. = FALSE)
    if (is.null(sampling_rate) || !is.finite(sampling_rate) ||
        sampling_rate <= 0) {
      stop("`sampling_rate` (Hz) is required when `x` is a matrix.",
           call. = FALSE)
    }
    if (nrow(sig) < 3L || ncol(sig) < 2L) {
      stop("`x` must have >= 3 time samples and >= 2 channels.", call. = FALSE)
    }
    return(list(signal = sig, sampling_rate = sampling_rate, grid = grid))
  }
  stop("`x` must be a matrix, an hdemg_sim, or a PhysioExperiment.",
       call. = FALSE)
}

#' @export
print.hdemg_decomposition <- function(x, ...) {
  cat(sprintf("<hdemg_decomposition> %d motor unit(s) from %d channels @ %g Hz\n",
              length(x$pulse_trains), x$n_channels, x$sampling_rate))
  if (nrow(x$quality)) {
    for (i in seq_len(nrow(x$quality))) {
      q <- x$quality[i, ]
      cat(sprintf("  MU %d: %d discharges, %.1f Hz, PNR %.1f dB, SIL %.2f\n",
                  q$unit, q$n_discharges, q$discharge_rate, q$pnr_db, q$sil))
    }
  }
  invisible(x)
}
