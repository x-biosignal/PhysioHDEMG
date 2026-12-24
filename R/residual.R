# A unit can dominate many delayed directions. Estimate its waveform across
# delays, using the same set of complete events for every column.
.hd_triggered <- function(Z, spikes, k) {
  at <- spikes[spikes > k & spikes <= ncol(Z) - k]
  if (length(at) < 5L) return(NULL)
  vapply((-k):k, function(lag) rowMeans(Z[, at + lag, drop = FALSE]),
         numeric(nrow(Z)))
}

.hd_residual_basis <- function(Z, units, k) {
  blocks <- lapply(units, function(u) {
    A <- .hd_triggered(Z, u$spikes, k)
    if (is.null(A)) return(NULL)
    fit <- svd(A, nv = 0L)
    # In whitened coordinates background fluctuations in the average
    # scale as 1/sqrt(n). Use a conservative singular-value cutoff so
    # noisy lags do not suppress unrelated units.
    n <- sum(u$spikes > k & u$spikes <= ncol(Z) - k)
    keep <- fit$d >= 1.5 * (sqrt(nrow(A)) + sqrt(ncol(A))) / sqrt(n)
    if (!any(keep)) return(matrix(u$w, ncol = 1L))
    fit$u[, keep, drop = FALSE]
  })
  basis <- do.call(cbind, blocks)
  if (is.null(basis) || ncol(basis) >= nrow(Z)) return(NULL)
  q <- qr(basis)
  qr.Q(q)[, seq_len(q$rank), drop = FALSE]
}

.hd_residual_candidate <- function(Z, w, min_dist, k, passes) {
  reliable <- function(s, spikes) {
    if (length(spikes) < 5L || abs(mean(sign(s[spikes]))) < 0.8) return(FALSE)
    isi <- diff(spikes)
    stats::sd(isi) <= 0.5 * mean(isi)
  }
  initial <- .hd_refine(w, Z, min_dist)
  if (!reliable(initial$s, initial$spikes) ||
      !passes(.hd_quality(initial$s, initial$spikes, min_dist))) return(NULL)

  # The residual contrast can lock onto a weak lobe of a biphasic waveform.
  # Fit the strongest lag on the original observations, then detect anew.
  A <- .hd_triggered(Z, initial$spikes, k)
  if (is.null(A)) return(NULL)
  energy <- colSums(A^2)
  j <- which.max(energy)
  if (energy[j] <= 0) return(NULL)
  w <- A[, j] / sqrt(energy[j])
  s <- as.vector(crossprod(w, Z))
  peaks <- .hd_peaks(s^2, min_dist)
  if (length(peaks) < 5L) return(NULL)
  spikes <- peaks[.hd_kmeans2(s[peaks]^2)$high]
  if (!reliable(s, spikes)) return(NULL)
  lag <- j - k - 1L
  agreement <- .hd_roa(spikes, initial$spikes + lag, tol = max(1L, min_dist %/% 10L))
  if (agreement$roa < 0.9) return(NULL)
  q <- .hd_quality(s, spikes, min_dist)
  if (!passes(q)) return(NULL)
  list(w = w, spikes = spikes, source = s, pnr = q$pnr, sil = q$sil, h = 1)
}

.hd_search_residual <- function(Z, power, units, slots, min_dist, max_iter, tol, passes) {
  k <- min(32L, min_dist %/% 2L)
  if (k < 1L || nrow(Z) < 2L) return(units)
  added <- TRUE
  for (round in seq_len(2L)) {
    skew <- !added
    if (!skew) {
      B <- .hd_residual_basis(Z, units, k)
      if (is.null(B)) break
      activity <- power - colSums(crossprod(B, Z)^2)
    } else {
      # Revisit strong events even when they overlap an accepted train.
      # The projection in the fixed-point update still removes that train.
      activity <- power
    }
    peaks <- .hd_peaks(activity, min_dist)
    seeds <- peaks[order(activity[peaks], decreasing = TRUE)]
    added <- FALSE
    for (j in utils::head(seeds, 4L)) {
      limit <- min(max_iter, if (skew) 12L else 16L)
      w <- .hd_fixed_point(Z, j, B, limit, tol, skew)
      if (is.null(w)) next
      u <- .hd_residual_candidate(Z, w, min_dist, k, passes)
      if (is.null(u) || .hd_duplicate(u$spikes, units, min_dist)) next
      units[[length(units) + 1L]] <- u
      slots <- slots - 1L
      if (slots == 0L) return(units)
      added <- TRUE
    }
  }
  units
}
