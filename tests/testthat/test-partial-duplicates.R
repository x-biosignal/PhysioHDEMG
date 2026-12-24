# Keep the timing identical between same-source and synchronised-source
# fixtures. Only the spatial action-potential waveform changes.
partial_fixture <- function(distinct = FALSE, lag = 6L) {
  a <- seq.int(150L, 12050L, 100L)
  shared <- a[seq.int(2L, 107L, 3L)]
  extra <- a[1:14] - 50L
  b <- sort(c(shared, extra) - lag)
  x <- matrix(0, 12200L, 4L)
  first <- c(1, -1, .25, -.25)
  second <- c(.25, -.25, -1, 1)
  pulse <- c(-1, 0, 2, 0, -1)
  for (i in a) x[i + (-2:2), ] <- outer(pulse, first)
  for (i in if (distinct) c(shared, extra) else extra) {
    x[i + (-2:2), ] <- x[i + (-2:2), ] + outer(pulse, if (distinct) second else first)
  }
  list(a = a, b = b, x = x, shared = shared)
}

test_that("a time shift alone cannot suppress a synchronised unit", {
  check <- PhysioHDEMG:::.hd_partial_match
  for (lag in c(-6L, 0L, 6L)) {
    e <- partial_fixture(lag = lag)
    a <- list(spikes = e$a)
    b <- list(spikes = e$b)
    d <- check(a, b, e$x, 1000, 20L)
    expect_identical(d$matched, 36L)
    expect_equal(d$lag, lag)
    expect_equal(d$fraction_shorter, 36/50)
    expect_equal(d$similarity, 1)
    sync <- partial_fixture(distinct = TRUE, lag = lag)
    expect_null(check(a, b, sync$x, 1000, 20L))
    expect_null(check(a, b, matrix(0, nrow(e$x), 4L), 1000, 20L))
    expect_null(check(a, b, e$x, 1000, 1L))
  }
  # Too few shared spikes, too many unrelated ones, or no unique offset.
  expect_null(check(a, b, e$x[, 1L, drop = FALSE], 1000, 20L))
  expect_null(check(a, list(spikes = b$spikes[1:19]), e$x, 1000, 20L))
  expect_null(check(a, list(spikes = sort(c(e$b, e$a[20:30] + 50L))), e$x, 1000, 20L))
  expect_null(check(a, list(spikes = e$shared + rep(c(2L, 3L), 18)), e$x, 1000, 20L))
})

test_that("a nested train needs independent evidence outside discharge windows", {
  e <- partial_fixture()
  check <- PhysioHDEMG:::.hd_partial_match
  set.seed(451)
  source <- rnorm(nrow(e$x))
  a <- list(spikes = e$a, source = source)
  b <- list(spikes = e$shared - 6L, source = c(-source[-(1:6)], rep(0, 6)))
  d <- check(a, b, e$x, 1000, 20L)
  expect_equal(d$fraction_shorter, 1)
  expect_equal(d$background_correlation, 1)
  b$source <- rnorm(length(source))
  expect_null(check(a, b, e$x, 1000, 20L))
  b$source[] <- 0
  expect_null(check(a, b, e$x, 1000, 20L))
})

test_that("a removed candidate cannot retire another by transitivity", {
  e <- partial_fixture()
  # The second train is the only link from the first to the third.
  u <- lapply(c(90L, 60L, 30L), function(n) list(spikes = seq_len(n)))
  testthat::local_mocked_bindings(
    .hd_partial_match = function(long, short, ...) {
      if (length(long$spikes) - length(short$spikes) == 30L) list(lag = 0L)
    }
  )
  r <- PhysioHDEMG:::.hd_partial_duplicates(u, e$x, 1000, 20L)
  expect_identical(r$keep, c(1L, 3L))
  expect_length(r$removed, 1L)
  expect_identical(r$removed[[1L]]$index, 2L)
})

test_that("archived train cannot leak into summaries or displace surviving indices", {
  e <- partial_fixture()
  testthat::local_mocked_bindings(
    .hd_extended_search = function(Z, ...) {
      make <- function(i, sp) {
        list(w = rep(i, nrow(Z)), h = c(i, -i, i), spikes = sp,
             pnr = 20 + i, sil = .8 + i / 100)
      }
      list(make(1L, e$a), make(2L, e$a[1:5] + 15L),
           c(make(3L, e$b), list(origin = "group", parent = 2L)),
           c(make(4L, e$a[1:8] + 30L), list(origin = "interval")))
    }
  )
  fit <- function(...) hdEMGDecompose(e$x, sampling_rate = 1000, extension_factor = 1,
                                    n_units = 4L, extended_search = TRUE, ...)
  raw <- fit(resolve_partial = FALSE)
  d <- fit()
  expect_length(raw$pulse_trains, 3L)
  expect_length(d$partial_duplicates, 1L)
  archived <- d$partial_duplicates[[1L]]
  expect_identical(archived$pulse_train, raw$pulse_trains[[1L]])
  expect_identical(archived$filter, raw$filters[, 1L])
  expect_identical(archived$temporal_filter, raw$temporal_filters[[1L]])
  expect_equal(archived$pnr_db, raw$quality$pnr_db[1L])
  expect_equal(archived$sil, raw$quality$sil[1L])
  expect_identical(archived$origin, "group")
  expect_identical(archived$mixed_parent, 1L)
  expect_identical(d$mixed_parents, raw$mixed_parents)
  expect_identical(archived$retained_unit, 1L)
  expect_identical(d$pulse_trains[[archived$retained_unit]], e$a)
  expect_identical(d$quality$unit, 1:2)
  expect_identical(d$search$unit, 1:2)
  expect_identical(d$search$origin, c("existing", "interval"))
  expect_identical(d$filters, raw$filters[, 2:3, drop = FALSE])
  expect_identical(d$temporal_filters, raw$temporal_filters[2:3])
  expect_identical(muPulseTrains(d)$discharge, unlist(raw$pulse_trains[2:3]))
  expect_identical(muFiringStats(d)$n_discharges, c(length(e$a), 8L))
  expect_length(muActionPotentialMaps(d), 2L)
  expect_identical(matchMotorUnits(d, d$pulse_trains)$matched_unit, 1:2)
  for (bad in list(1, NA, NULL, "yes", logical(), c(TRUE, FALSE))) {
    expect_error(fit(resolve_partial = bad), "resolve_partial")
  }
})
