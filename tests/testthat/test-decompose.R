library(testthat)
library(PhysioHDEMG)

# self-contained rate of agreement (matched discharges within tol, best lag)
roa_lag <- function(a, b, tol, max_lag) {
  best <- 0
  as <- sort(a)
  for (lag in (-max_lag):max_lag) {
    bl <- sort(b + lag); j <- 1L; m <- 0L
    for (ai in as) {
      while (j <= length(bl) && bl[j] < ai - tol) j <- j + 1L
      if (j <= length(bl) && abs(bl[j] - ai) <= tol) { m <- m + 1L; j <- j + 1L }
    }
    r <- m / (length(a) + length(b) - m)
    if (r > best) best <- r
  }
  best
}
best_match <- function(sim, spikes, tol) {
  which.max(vapply(sim$spikes, function(s) roa_lag(s, spikes, tol, 40L),
                   numeric(1)))
}

# One high-SNR decomposition, reused across tests (decomposition is the slow
# part). noise_sd = 0.003 is the high-SNR case of the acceptance criteria.
sim <- make_hdemg_sim(n_units = 3, duration_sec = 10, grid = c(5, 5),
                      noise_sd = 0.003, seed = 1)
dec <- hdEMGDecompose(sim, n_units = 8, extension_factor = 16, seed = 1)
sr <- sim$sampling_rate
tol <- max(1L, round(0.0005 * sr))          # +/- 0.5 ms

test_that("decomposition recovers known motor units at high rate of agreement", {
  expect_s3_class(dec, "hdemg_decomposition")
  expect_gte(nrow(dec$quality), 2)          # recover most of the 3 units
  for (i in seq_along(dec$pulse_trains)) {
    r <- max(vapply(sim$spikes, function(s)
      roa_lag(s, dec$pulse_trains[[i]], tol, 40L), numeric(1)))
    expect_gt(r, 0.9)                        # > 90% rate of agreement
  }
  # recovered units are distinct (no two match the same ground-truth unit)
  matched <- vapply(dec$pulse_trains, function(p) best_match(sim, p, tol),
                    integer(1))
  expect_equal(length(unique(matched)), length(matched))
})

test_that("accepted motor units clear the PNR and silhouette gates", {
  expect_true(all(dec$quality$pnr_db > 26))
  expect_true(all(dec$quality$sil > 0.9))
})

test_that("a redundant grid yields four distinct trains without extra discharges", {
  s <- make_hdemg_sim(n_units = 4, duration_sec = 6, sampling_rate = 2048,
                      grid = c(5, 5), noise_sd = 0.003, seed = 3)
  # Pass only observations. Leave room for an extra (spurious) detection.
  d <- hdEMGDecompose(s$signal, sampling_rate = s$sampling_rate,
                      n_units = 5, extension_factor = 8, seed = 3)
  expect_length(d$pulse_trains, length(s$spikes))
  matches <- vapply(d$pulse_trains, function(p) best_match(s, p, 1L), integer(1))
  expect_setequal(matches, seq_along(s$spikes))
  for (i in seq_along(matches)) {
    expect_equal(roa_lag(s$spikes[[matches[i]]], d$pulse_trains[[i]], 1L, 40L), 1)
  }
})

test_that("discharge-rate estimates are within 5% of ground truth", {
  for (i in seq_along(dec$pulse_trains)) {
    j <- best_match(sim, dec$pulse_trains[[i]], tol)
    err <- abs(dec$quality$discharge_rate[i] - sim$discharge_rates[j]) /
      sim$discharge_rates[j]
    expect_lt(err, 0.05)
  }
})

test_that("muPulseTrains and muFiringStats are consistent", {
  pt <- muPulseTrains(dec)
  expect_s3_class(pt, "data.frame")
  expect_setequal(unique(pt$unit), seq_len(nrow(dec$quality)))
  expect_equal(nrow(pt), sum(dec$quality$n_discharges))
  expect_equal(pt$time_sec, (pt$discharge - 1) / sr)

  fs <- muFiringStats(dec)
  expect_equal(nrow(fs), nrow(dec$quality))
  expect_equal(fs$discharge_rate, dec$quality$discharge_rate)
  expect_true(all(fs$recruitment_sec <= fs$derecruitment_sec))
  expect_true(all(fs$cov_isi > 0 & fs$cov_isi < 0.5))     # regular firing
})

test_that("action-potential maps localise each unit on the grid", {
  maps <- muActionPotentialMaps(dec)
  expect_length(maps, nrow(dec$quality))
  m1 <- maps[[1]]
  expect_equal(dim(m1$map), sim$grid)
  expect_equal(ncol(m1$waveform), prod(sim$grid))
  expect_true(m1$peak_channel %in% seq_len(prod(sim$grid)))
  expect_equal(which.max(m1$amplitude), m1$peak_channel)
})

test_that("print methods report the objects", {
  expect_output(print(sim), "hdemg_sim")
  expect_output(print(dec), "motor unit")
})

# --- cheaper unit tests (small independent fixtures) --------------------------

test_that("make_hdemg_sim returns ground truth of the requested shape", {
  s <- make_hdemg_sim(n_units = 4, duration_sec = 2, grid = c(4, 5),
                      sampling_rate = 1000, seed = 3)
  expect_s3_class(s, "hdemg_sim")
  expect_equal(dim(s$signal), c(2000, 20))
  expect_length(s$spikes, 4)
  expect_length(s$muap, 4)
  expect_true(all(lengths(s$spikes) > 0))
  expect_true(all(s$discharge_rates > 3 & s$discharge_rates < 25))
  expect_true(all(vapply(s$muap, function(m) all(dim(m) == c(24, 20)),
                         logical(1))))
})

test_that("hdEMGDecompose validates its inputs", {
  expect_error(hdEMGDecompose(1:10), "matrix")
  expect_error(hdEMGDecompose("x", sampling_rate = 100), "matrix")
  expect_error(hdEMGDecompose(matrix(stats::rnorm(300), 100, 3)),
               "sampling_rate")
})

# --- regression tests for adversarial-review findings (WS5-10) ----------------

test_that("hdEMGDecompose rejects non-finite / non-scalar / non-positive knobs", {
  s <- make_hdemg_sim(n_units = 2, duration_sec = 2, grid = c(4, 4),
                      noise_sd = 0.005, seed = 1)
  # non-finite thresholds must fail fast, not corrupt the unit list
  expect_error(hdEMGDecompose(s, n_units = 2, extension_factor = 8,
                              pnr_threshold = NA), "pnr_threshold")
  expect_error(hdEMGDecompose(s, n_units = 2, extension_factor = 8,
                              sil_threshold = NaN), "sil_threshold")
  # non-finite / non-positive refractory_sec must not reach the index arithmetic
  expect_error(hdEMGDecompose(s, n_units = 2, extension_factor = 8,
                              refractory_sec = NA), "refractory_sec")
  expect_error(hdEMGDecompose(s, n_units = 2, extension_factor = 8,
                              refractory_sec = -0.02), "refractory_sec")
  # non-scalar knobs are rejected too
  expect_error(hdEMGDecompose(s, n_units = 2, extension_factor = 8,
                              pnr_threshold = c(20, 26)), "pnr_threshold")
  expect_error(hdEMGDecompose(s, n_units = 2, extension_factor = 8,
                              refractory_sec = c(0.02, 0.03)), "refractory_sec")
})

test_that("hdEMGDecompose rejects a non-finite signal and over-long extension", {
  s <- make_hdemg_sim(n_units = 2, duration_sec = 2, grid = c(4, 4), seed = 1)
  bad <- s$signal; bad[10, 3] <- NA
  expect_error(hdEMGDecompose(bad, sampling_rate = s$sampling_rate), "finite")
  expect_error(
    hdEMGDecompose(matrix(stats::rnorm(30), 10, 3), sampling_rate = 100,
                   extension_factor = 20),
    "extension_factor")
})

test_that("a bare matrix and an hdemg_sim decompose identically", {
  s <- make_hdemg_sim(n_units = 2, duration_sec = 3, grid = c(4, 4),
                      noise_sd = 0.004, seed = 5)
  d_mat <- hdEMGDecompose(s$signal, sampling_rate = s$sampling_rate,
                          n_units = 4, extension_factor = 10, seed = 1)
  d_sim <- hdEMGDecompose(s, n_units = 4, extension_factor = 10, seed = 1)
  expect_equal(nrow(d_mat$quality), nrow(d_sim$quality))
  if (length(d_mat$pulse_trains)) {
    expect_equal(d_mat$pulse_trains[[1]], d_sim$pulse_trains[[1]])
  }
})

test_that("a near-Gaussian recording yields no motor units", {
  set.seed(1)
  noise <- matrix(stats::rnorm(2000 * 9), 2000, 9)
  d <- hdEMGDecompose(noise, sampling_rate = 2048, n_units = 3,
                      extension_factor = 8)
  expect_s3_class(d, "hdemg_decomposition")
  expect_equal(nrow(muPulseTrains(d)), 0)
  expect_equal(nrow(muFiringStats(d)), 0)
  expect_length(muActionPotentialMaps(d), 0)
})

test_that("hdemgToPhysioExperiment round-trips through decomposition", {
  skip_if_not_installed("PhysioCore")
  skip_if_not_installed("S4Vectors")
  s <- make_hdemg_sim(n_units = 2, duration_sec = 3, grid = c(4, 4),
                      noise_sd = 0.004, seed = 1)
  pe <- hdemgToPhysioExperiment(s$signal, s$sampling_rate, grid = c(4, 4))
  expect_s4_class(pe, "PhysioExperiment")
  d <- hdEMGDecompose(pe, n_units = 4, extension_factor = 10, seed = 1)
  expect_equal(d$grid, c(4L, 4L))
  expect_error(
    hdemgToPhysioExperiment(s$signal, s$sampling_rate, grid = c(3, 3)),
    "rows")
})

test_that("peak suppression keeps the original order and distance boundary", {
  # Brute force reference, including a tied pair and a flat peak.
  brute <- function(v, gap) {
    peaks <- which(v[2:(length(v) - 1L)] > v[1:(length(v) - 2L)] &
                   v[2:(length(v) - 1L)] >= v[3:length(v)]) + 1L
    keep <- integer()
    for (i in peaks[order(-v[peaks], peaks)]) {
      if (all(abs(i - keep) > gap)) keep <- c(keep, i)
    }
    sort(keep)
  }
  set.seed(57)
  for (v in list(c(1, 4, 1, 4, 1, 5, 5, 0), rep(1, 15),
                 sample(0:7, 99, replace = TRUE), stats::rnorm(89))) {
    for (gap in c(1L, 2L, 5L, 18L)) {
      expect_identical(PhysioHDEMG:::.hd_peaks(v, gap), brute(v, gap))
    }
  }
})

test_that("whitening handles constant and rank-deficient signals", {
  flat <- matrix(1, 128, 2)
  empty <- hdEMGDecompose(flat, extension_factor = 1, sampling_rate = 100)
  expect_length(empty$pulse_trains, 0L)
  expect_identical(dim(empty$filters), c(0L, 0L))
  v <- rep(c(1, 2, 4, 6), 16)
  w <- PhysioHDEMG:::.hd_whiten(rbind(v, 2 * v, v - 1))
  expect_equal(dim(w$Z), c(1L, length(v)))
  expect_equal(mean(w$Z^2), 1)
  expect_equal(as.numeric(rowMeans(w$Z)), 0, tolerance = 1e-12)
})

test_that("whitening suppresses weak modes independently of the signal scale", {
  waves <- sin(2 * pi * outer(1:10, 0:255) / 256)
  x <- waves * c(1, 0.2, rep(0.001, 7), 0)
  for (scale in c(0.01, 1, 100)) {
    z <- PhysioHDEMG:::.hd_whiten(scale * x)$Z
    expect_equal(nrow(z), 2L)
    expect_equal(tcrossprod(z) / ncol(z), diag(2L), tolerance = 1e-12)
  }
  # No low-variance tail: the cap must preserve all ten directions.
  expect_equal(nrow(PhysioHDEMG:::.hd_whiten(waves)$Z), 10L)
})

test_that("a repeated discharge set gives the same refinement with more iterations", {
  z <- matrix(0, 2L, 500L)
  sp <- c(40L, 136L, 235L, 334L, 436L)
  z[1, sp] <- 5
  z[1, sp + 30L] <- 0.3
  z[2, sp] <- 0.25
  w <- c(1, 0)
  short <- PhysioHDEMG:::.hd_refine(w, z, 10L, n_iter = 2L)
  long <- PhysioHDEMG:::.hd_refine(w, z, 10L, n_iter = 12L)
  expect_identical(short$spikes, sp)
  expect_identical(short, long)
})

test_that("temporal refinement recovers a noisy train and preserves the other", {
  s <- make_hdemg_sim(n_units = 2, duration_sec = 2, grid = c(3, 3),
                      sampling_rate = 2048, noise_sd = 0.10, seed = 1)
  # Supply observations alone, with room for a false third unit.
  decompose <- function(...) {
    hdEMGDecompose(s$signal, sampling_rate = 2048, n_units = 3,
                   extension_factor = 8, seed = 1, ...)
  }
  raw <- decompose(temporal_refinement = FALSE)
  out <- decompose()
  expect_length(raw$pulse_trains, 1L)
  expect_length(out$pulse_trains, 2L)
  keep <- lengths(out$temporal_filters) == 1L
  expect_identical(out$temporal_filters[keep], list(1))
  expect_identical(out$pulse_trains[keep], raw$pulse_trains)
  expect_identical(out$filters[, keep, drop = FALSE], raw$filters)
  expect_identical(out$quality$pnr_db[keep], raw$quality$pnr_db)
  expect_identical(out$quality$sil[keep], raw$quality$sil)
  matches <- vapply(out$pulse_trains, function(p) best_match(s, p, 1L), integer(1))
  expect_setequal(matches, 1:2)
  expect_true(all(out$quality$pnr_db >= 26 & out$quality$sil >= 0.9))

  # Replay each spatial projection with an independent convolution, including
  # the zero-padded boundaries. Check the actual peak locations and power ratio.
  z <- PhysioHDEMG:::.hd_whiten(PhysioHDEMG:::.hd_extend(t(s$signal), 8L))$Z
  for (i in seq_along(matches)) {
    sp <- out$pulse_trains[[i]]
    expect_equal(roa_lag(s$spikes[[matches[i]]], sp, 1L, 40L), 1)
    y <- as.vector(crossprod(out$filters[, i], z))
    h <- out$temporal_filters[[i]]
    expect_equal(sum(h^2), 1)
    k <- (length(h) - 1L) %/% 2L
    padded <- c(numeric(k), y, numeric(k))
    f <- as.vector(stats::filter(padded, h, sides = 2))[k + seq_along(y)]
    expect_true(all(f[sp]^2 > f[sp - 1L]^2 & f[sp]^2 >= f[sp + 1L]^2))
    quiet <- rowSums(abs(outer(seq_along(f), sp, "-")) <= 41L) == 0
    expect_equal(10 * log10(mean(f[sp]^2) / mean(f[quiet]^2)), out$quality$pnr_db[i])
    expect_equal(PhysioHDEMG:::.hd_quality(f, sp, 41L)$sil, out$quality$sil[i])
  }
  expect_length(decompose(pnr_threshold = 100)$pulse_trains, 0L)
  expect_length(decompose(sil_threshold = 1.01)$pulse_trains, 0L)
})

test_that("temporal refinement rejects insufficient evidence and unstable trains", {
  refine <- PhysioHDEMG:::.hd_temporal_refine
  at <- seq.int(100L, 900L, 100L)
  set.seed(58)
  x <- stats::rnorm(1000, sd = 0.02)
  x[at] <- 1
  u <- list(source = x, spikes = at, pnr = 15, sil = 0.8, w = 1)
  expect_identical(refine(u, 1000, 20L)$spikes, at)
  expect_null(refine(u, 1000, 1L))
  expect_null(refine(u, 1000, 62L))  # 63 complete background windows, need 65
  few <- u
  few$spikes <- c(2L, at[1:3], 999L)
  expect_null(refine(few, 1000, 20L))
  flat <- u
  flat$source[] <- 0
  expect_null(refine(flat, 1000, 20L))
  # A low PNR alone is insufficient evidence for fitting a different train.
  changed <- u
  changed$source[at + 45L] <- 1
  expect_null(refine(changed, 1000, 20L))
  mixed <- u
  mixed$source[at[1]] <- -1
  expect_null(refine(mixed, 1000, 20L))
  expect_true(PhysioHDEMG:::.hd_duplicate(at + 12L, list(u), 20L))
  expect_false(PhysioHDEMG:::.hd_duplicate(at + 45L, list(u), 20L))
})

test_that("temporal refinement requires a scalar flag", {
  for (flag in list(NA, c(TRUE, FALSE), 1, "yes", NULL)) {
    expect_error(hdEMGDecompose(matrix(0, 64, 2), sampling_rate = 512,
                                temporal_refinement = flag), "temporal_refinement")
  }
})

test_that("a band-pass search finds another distinct unit without changing prior trains", {
  sim <- make_hdemg_sim(n_units = 3, duration_sec = 3, grid = c(4, 4),
                        sampling_rate = 2048, noise_sd = 0.10, seed = 4)
  fit <- function(x, ...) {
    hdEMGDecompose(x, n_units = 5, sampling_rate = 2048, extension_factor = 16,
                   pnr_threshold = 18, sil_threshold = .78, seed = 1, ...)
  }
  before <- fit(sim$signal, bandpass = c(20, 500), residual_search = FALSE)
  after <- fit(sim$signal, bandpass = c(20, 500))
  expect_length(before$pulse_trains, 2L)
  expect_length(after$pulse_trains, 3L)
  expect_identical(before$signal, after$signal)
  ids <- vapply(after$pulse_trains, function(p) best_match(sim, p, 1L), integer(1))
  expect_setequal(ids, 1:3)
  for (i in seq_along(ids)) {
    expect_equal(roa_lag(sim$spikes[[ids[i]]], after$pulse_trains[[i]], 1L, 40L), 1)
  }
  # Unit numbers can change when the new train starts earlier.
  old <- match(before$pulse_trains, after$pulse_trains)
  expect_false(anyNA(old))
  expect_identical(after$filters[, old, drop = FALSE], before$filters)
  for (field in c("pnr_db", "sil", "n_discharges")) {
    expect_identical(after$quality[[field]][old], before$quality[[field]])
  }
  j <- setdiff(seq_along(ids), old)
  expect_identical(after$temporal_filters[[j]], 1)
  z <- PhysioHDEMG:::.hd_whiten(PhysioHDEMG:::.hd_extend(t(after$signal), 16L))$Z
  s <- as.vector(crossprod(after$filters[, j], z))
  pk <- PhysioHDEMG:::.hd_peaks(s^2, 41L)
  spikes <- pk[PhysioHDEMG:::.hd_kmeans2(s[pk]^2)$high]
  expect_identical(spikes, after$pulse_trains[[j]])
  q <- PhysioHDEMG:::.hd_quality(s, spikes, 41L)
  expect_equal(q$pnr, after$quality$pnr_db[j])
  expect_equal(q$sil, after$quality$sil[j])
  expect_gte(q$pnr, 18)
  expect_gte(q$sil, .78)
  # Pre-filtered data use the original search unless explicitly enabled.
  expect_identical(fit(before$signal)$pulse_trains, before$pulse_trains)
  expect_identical(fit(before$signal, residual_search = TRUE)$pulse_trains,
                   after$pulse_trains)
})

test_that("residual projection uses complete windows and handles singular directions", {
  z <- matrix(0, 8, 200)
  at <- seq.int(20L, 180L, 20L)
  z[1, at] <- 5
  z[2, at + 1L] <- -4
  u <- list(spikes = c(1L, at, 200L), w = c(1, rep(0, 7)))
  A <- PhysioHDEMG:::.hd_triggered(z, u$spikes, 2L)
  expect_identical(A, z[, 18:22])
  expect_null(PhysioHDEMG:::.hd_triggered(z, c(1L, at[1:4], 200L), 2L))
  B <- PhysioHDEMG:::.hd_residual_basis(z, list(u, u), 2L)
  expect_equal(crossprod(B), diag(2))
  expect_equal(B %*% crossprod(B, z), z, tolerance = 1e-12)
  expect_null(PhysioHDEMG:::.hd_residual_basis(z[1:2, ], list(u), 2L))
  expect_null(PhysioHDEMG:::.hd_fixed_point(z, 1L, B, 16L, 1e-4))
  # The two opposite projections give a zero skewness update.
  expect_null(PhysioHDEMG:::.hd_fixed_point(matrix(c(1, -1), 1L),
                                            1L, matrix(0, 1L, 0L), 2L, 1e-4,
                                            skew = TRUE))
})

test_that("residual search flags are scalar and finite, and empty grids stay empty", {
  x <- matrix(0, 256, 2)
  for (flag in list(NA, logical(0), c(FALSE, TRUE), 1, "yes", NULL)) {
    expect_error(hdEMGDecompose(x, sampling_rate = 512, residual_search = flag),
                 "residual_search")
  }
  empty <- hdEMGDecompose(x, sampling_rate = 512, bandpass = c(20, 200))
  expect_length(empty$pulse_trains, 0L)
})
