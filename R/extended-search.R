# Group the event waveforms in the first two principal coordinates of
# their normalised, centred observations. Bound the Gram matrix even for
# long recordings. Farthest-point initialisation uses no random draws.
.hd_event_groups <- function(Z, spikes) {
  if (length(spikes) < 30L) return(list())
  if (length(spikes) > 512L) {
    spikes <- spikes[round(seq(1, length(spikes), length.out = 512L))]
  }
  A <- Z[, spikes, drop = FALSE]
  norms <- sqrt(colSums(A^2))
  if (any(!is.finite(norms) | norms == 0)) return(list())
  A <- sweep(A, 2L, norms, "/")
  pc <- eigen(crossprod(A - rowMeans(A)), symmetric = TRUE)
  if (pc$values[2L] <= max(1, pc$values[1L]) * 1e-10) return(list())
  V <- pc$vectors[, 1:2, drop = FALSE]
  centres <- which.max(rowSums(V^2))
  d <- rep(Inf, nrow(V))
  for (i in 1:2) {
    d <- pmin(d, rowSums(sweep(V, 2L, V[centres[i], ], "-")^2))
    if (max(d) == 0) return(list())
    centres <- c(centres, which.max(d))
  }
  fit <- stats::kmeans(V, V[centres, ], algorithm = "Lloyd", iter.max = 100L)
  unname(split(spikes, fit$cluster))
}

# Grow a waveform group on the whole recording. The relative threshold
# only seeds the subsequent two-class detection and stability checks.
.hd_group_candidate <- function(Z, anchors, min_dist, k, passes) {
  anchors <- anchors[anchors > k & anchors <= ncol(Z) - k]
  if (length(anchors) < 10L) return(NULL)
  A <- .hd_triggered(Z, anchors, k)
  j <- which.max(colSums(A^2))
  w <- A[, j]
  anchors <- anchors + j - k - 1L
  last <- anchors
  for (i in seq_len(8L)) {
    norm <- sqrt(sum(w^2))
    if (!is.finite(norm) || norm == 0) return(NULL)
    w <- w / norm
    s <- as.vector(crossprod(w, Z))
    threshold <- 0.6 * stats::median(s[anchors])
    if (threshold <= 0) return(NULL)
    peaks <- .hd_peaks(s, min_dist)
    at <- peaks[s[peaks] > threshold]
    if (length(at) < 10L) return(NULL)
    if (identical(last, at)) break
    last <- at
    w <- rowMeans(Z[, at, drop = FALSE])
  }
  norm <- sqrt(sum(w^2))
  if (!is.finite(norm) || norm == 0) return(NULL)
  .hd_residual_candidate(Z, w / norm, min_dist, k, passes)
}

# A broad coincidence window can merge an entire group with its mixed
# parent. Only for this pair, test precise overlap, requiring both support
# from the seed group and substantial evidence beyond the parent train.
.hd_distinct_group <- function(spikes, group, parent, min_dist) {
  agree <- function(a, b) {
    .hd_roa(a, b, tol = max(1L, min_dist %/% 10L), max_lag = min_dist)
  }
  common <- agree(spikes, parent)
  common$roa <= 0.3 &&
    common$matched < 0.75 * min(length(spikes), length(parent)) &&
    agree(group, spikes)$matched >= 0.75 * length(group)
}

.hd_extended_search <- function(Z, power, units, target, min_dist, max_iter, tol, passes) {
  k <- min(32L, min_dist %/% 2L)
  if (k < 1L || nrow(Z) < 2L || length(units) >= target) return(units)
  regular <- vapply(units, function(u) {
    isi <- diff(u$spikes)
    stats::sd(isi) <= 0.5 * mean(isi)
  }, logical(1))
  # Suppress regular units only. Removing a mixture can also remove the
  # individual sources needed for the new search.
  B <- .hd_residual_basis(Z, units[regular], k)
  if (is.null(B)) B <- matrix(0, nrow(Z), 0L)
  activity <- if (ncol(B)) power - colSums(crossprod(B, Z)^2) else power
  peaks <- .hd_peaks(activity, min_dist)
  peaks <- peaks[order(activity[peaks], decreasing = TRUE)]
  blocks <- (peaks - 1L) %/% ceiling(ncol(Z) / 16L)
  for (j in peaks[!duplicated(blocks)]) {
    w <- .hd_fixed_point(Z, j, B, min(10L, max_iter), tol, skew = TRUE)
    if (is.null(w)) next
    u <- .hd_residual_candidate(Z, w, min_dist, k, passes)
    if (is.null(u) || length(u$spikes) < 10L ||
        .hd_duplicate(u$spikes, units, min_dist)) next
    u$origin <- "interval"
    units[[length(units) + 1L]] <- u
    if (length(units) >= target) return(units)
  }
  # Short intervals alone never retire a train. Keep parent indices stable
  # until all candidates have been checked, including siblings. Only the
  # initial trains can be parents, so no group can also be a parent.
  short <- vapply(units[seq_along(regular)], function(u) {
    mean(diff(u$spikes) < 2L * min_dist)
  }, numeric(1))
  mixed <- which(!regular & short > 0)
  for (i in utils::head(mixed[order(short[mixed], decreasing = TRUE)], 3L)) {
    parent <- units[[i]]$spikes
    for (group in .hd_event_groups(Z, parent)) {
      u <- .hd_group_candidate(Z, group, min_dist, k, passes)
      if (is.null(u) || length(u$spikes) < 10L ||
          !.hd_distinct_group(u$spikes, group, parent, min_dist) ||
          .hd_duplicate(u$spikes, units[-i], min_dist)) next
      u$origin <- "group"
      u$parent <- i
      units[[length(units) + 1L]] <- u
      if (length(units) >= target) return(units)
    }
  }
  units
}
