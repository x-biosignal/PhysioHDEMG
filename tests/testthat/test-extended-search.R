test_that("interval search adds a unit without moving the existing trains", {
  sim <- make_hdemg_sim(n_units = 4, duration_sec = 3, grid = c(4, 4),
                        sampling_rate = 2048, noise_sd = 0.06, seed = 6)
  fit <- function(...) {
    hdEMGDecompose(sim$signal, sampling_rate = 2048, extension_factor = 12L,
                   n_units = 5L, bandpass = c(20, 500), pnr_threshold = 18,
                   sil_threshold = 0.78, seed = 1, ...)
  }
  a <- fit()
  b <- fit(extended_search = TRUE)
  expect_null(a$search)
  expect_identical(a, fit(extended_search = FALSE))
  expect_length(a$pulse_trains, 3L)
  expect_length(b$pulse_trains, 4L)
  expect_identical(b$search$unit, b$quality$unit)
  expect_true(all(is.na(b$search$parent)))
  old <- match(a$pulse_trains, b$pulse_trains)
  expect_false(anyNA(old))
  expect_equal(b$search$origin[old], rep("existing", 3L))
  expect_identical(b$filters[, old, drop = FALSE], a$filters)
  expect_identical(b$temporal_filters[old], a$temporal_filters)
  j <- setdiff(b$quality$unit, old)
  expect_equal(b$search$origin[j], "interval")
  expect_gte(b$quality$pnr_db[j], 18)
  expect_gte(b$quality$sil[j], 0.78)
  matched <- matchMotorUnits(b, sim$spikes, tol = 1L, max_lag = 40L)
  expect_setequal(matched$matched_unit, 1:4)
  expect_equal(matched$roa_lag_aware, rep(1, 4L))
})

test_that("a waveform group recovers discharges outside its mixed parent", {
  set.seed(13)
  z <- matrix(rnorm(12L * 3800L, sd = 0.2), 12L)
  parent <- seq.int(75L, 3725L, 60L)
  pulses <- split(parent, (seq_along(parent) - 1L) %% 3L)
  for (i in 1:3) z[i, pulses[[i]]] <- 8
  extra <- seq.int(179L, 3500L, 180L)
  z[1L, extra] <- 8
  rng <- .Random.seed
  groups <- PhysioHDEMG:::.hd_event_groups(z, parent)
  expect_identical(.Random.seed, rng)
  expect_length(groups, 3L)
  anchors <- groups[[which(vapply(groups, function(g) parent[1L] %in% g, logical(1)))]]
  expect_equal(anchors, pulses[[1L]])
  passes <- function(q) q$pnr >= 18 && q$sil >= 0.78
  u <- PhysioHDEMG:::.hd_group_candidate(z, anchors, 10L, 5L, passes)
  expect_equal(u$spikes, sort(c(anchors, extra)))
  expect_true(passes(u))
  expect_equal(u$source, as.vector(crossprod(u$w, z)))
  expect_equal(sum(u$w^2), 1)
  expect_null(PhysioHDEMG:::.hd_group_candidate(z, anchors, 10L, 5L, function(q) FALSE))
  distinct <- PhysioHDEMG:::.hd_distinct_group
  expect_true(distinct(u$spikes, anchors, parent, 10L))
  expect_false(distinct(parent + 3L, anchors, parent, 10L))
  expect_false(distinct(anchors[1:10], anchors[1:10], parent, 10L))
  expect_false(distinct(u$spikes, pulses[[2L]], parent, 10L))
})

test_that("extended search respects the unit budget and handles degenerate inputs", {
  x <- matrix(0, 256, 2)
  for (flag in list(NA, numeric(0), c(FALSE, TRUE), 1, "yes", NULL)) {
    expect_error(hdEMGDecompose(x, sampling_rate = 512, extended_search = flag),
                 "extended_search")
  }
  zero <- hdEMGDecompose(x, sampling_rate = 512, extended_search = TRUE)
  expect_length(zero$pulse_trains, 0L)
  expect_equal(nrow(zero$search), 0L)
  expect_identical(zero$search$parent, integer())
  groups <- PhysioHDEMG:::.hd_event_groups
  expect_length(groups(t(x), 1:50), 0L)
  expect_length(groups(t(x) + 1, 1:50), 0L)
  expect_length(groups(t(x), 1:4), 0L)
  sim <- make_hdemg_sim(n_units = 2, duration_sec = 3, grid = c(4, 4),
                        noise_sd = 0.002, seed = 1)
  one <- hdEMGDecompose(sim, n_units = 1L, extended_search = TRUE)
  expect_length(one$pulse_trains, 1L)
  expect_identical(one$search$origin, "existing")
})
