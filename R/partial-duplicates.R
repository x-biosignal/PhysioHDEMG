# The usual rate of agreement can be small even when one train is mostly
# contained in another. Use precise timing to select pairs for a separate
# waveform check. Neither the gate nor the choice of train uses references.
.hd_partial_match <- function(long, short, signal, sr, min_dist) {
  # A one-electrode simulation has no spatial contrast to compare.
  if (ncol(signal) < 2L) return(NULL)
  a <- long$spikes
  b <- short$spikes
  w <- min(min_dist %/% 2L, as.integer(round(0.010 * sr)))
  tol <- min(w, as.integer(round(0.0005 * sr)))
  limit <- min(min_dist, as.integer(round(0.020 * sr)))
  if (w < 1L || length(b) < 20L || length(a) <= length(b)) return(NULL)

  # Spikes in each train are more than min_dist apart. Only the neighbours
  # on either side can contribute a lag within the search range.
  left <- findInterval(b, a)
  delta <- c(a[left[left > 0L]] - b[left > 0L],
             a[left[left < length(a)] + 1L] - b[left < length(a)])
  delta <- delta[abs(delta) <= limit]
  if (length(delta) < 0.7 * length(b)) return(NULL)
  counts <- tabulate(delta + limit + 1L, nbins = 2L * limit + 1L)
  mode <- which(counts == max(counts))
  if (length(mode) != 1L) return(NULL)
  lag <- mode - limit - 1L
  aligned <- b + lag
  distance <- function(x, y) {
    i <- findInterval(x, y)
    pmin(x - c(-Inf, y)[i + 1L], c(y, Inf)[i + 1L] - x)
  }
  da <- distance(a, aligned)
  # 2 * tol <= min_dist, so each coincidence is one-to-one.
  matched <- sum(da <= tol)
  fraction <- matched / length(b)
  if (matched < 20L || fraction < 0.7) return(NULL)

  # Compare independent event windows. Averages over the two complete
  # trains would reuse the shared signal, inflating their similarity.
  complete <- function(at) at[at > w & at <= nrow(signal) - w]
  template <- function(at) {
    at <- complete(at)
    if (length(at) < 10L) return(NULL)
    m <- vapply((-w):w, function(k) colMeans(signal[at + k, , drop = FALSE]),
                numeric(ncol(signal)))
    m <- m - rowMeans(m)
    m <- sweep(m, 2L, colMeans(m), "-")
    norm <- sqrt(sum(m^2))
    if (!is.finite(norm) || norm == 0) return(NULL)
    as.vector(m / norm)
  }
  shared <- template(a[da <= tol])
  only_a <- template(a[da > 2L * w])
  if (is.null(shared) || is.null(only_a)) return(NULL)
  isolated <- complete(aligned[distance(aligned, a) > 2L * w])
  background <- NA_real_
  similarity <- sum(only_a * shared)
  if (length(isolated) >= 10L) {
    only_b <- template(isolated)
    if (is.null(only_b)) return(NULL)
    similarity <- min(similarity, sum(only_a * only_b), sum(only_b * shared))
    if (similarity < 0.90) return(NULL)
  } else {
    # Near-containment leaves too few separate triggers for a third map.
    # Require agreement of the projections even away from all their peaks.
    if (fraction < 0.90 || similarity < 0.95) return(NULL)
    n <- nrow(signal)
    at <- which(.hd_silent(n, a, w))
    at <- at[at - lag >= 1L & at - lag <= n]
    at <- at[.hd_silent(n, b, w)[at - lag]]
    if (length(at) < max(100L, 10L * w)) return(NULL)
    x <- long$source[at]
    y <- short$source[at - lag]
    if (!length(x) || !length(y) || stats::sd(x) == 0 || stats::sd(y) == 0) return(NULL)
    background <- abs(stats::cor(x, y))
    if (!is.finite(background) || background < 0.90) return(NULL)
  }
  list(lag = lag, matched = matched, fraction_shorter = fraction,
       similarity = similarity, background_correlation = background)
}

# Process longer trains first. A removed train cannot suppress a third
# train through a chain of pairwise matches. Preserve onset order on output.
.hd_partial_duplicates <- function(units, signal, sr, min_dist) {
  n <- vapply(units, function(u) length(u$spikes), integer(1))
  keep <- rep(TRUE, length(n))
  removed <- list()
  for (i in order(n, decreasing = TRUE)) {
    if (!keep[i]) next
    for (j in which(keep & n >= 20L & n < n[i])) {
      evidence <- .hd_partial_match(units[[i]], units[[j]], signal, sr, min_dist)
      if (is.null(evidence)) next
      keep[j] <- FALSE
      removed[[length(removed) + 1L]] <- c(list(retained_unit = i, index = j), evidence)
    }
  }
  list(keep = which(keep), removed = removed)
}
