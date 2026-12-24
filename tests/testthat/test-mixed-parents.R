test_that("accepted groups replace only their own mixtures before unit indexing", {
  # Two mixtures, two siblings, a separate irregular train and an interval
  # candidate. Deliberately interleave their onsets and search order.
  starts <- c(130L, 100L, 70L, 110L, 50L, 90L, 150L)
  parent <- c(NA_integer_, NA_integer_, NA_integer_, NA_integer_, 3L, 1L, 3L)
  trains <- lapply(starts, function(t) t + c(0L, 100L, 250L, 300L, 700L))
  testthat::local_mocked_bindings(
    .hd_extended_search = function(Z, power, units, ...) {
      lapply(seq_along(starts), function(i) {
        u <- list(spikes = trains[[i]], w = rep(i, nrow(Z)), h = c(i, -i, i),
                  pnr = 20 + i, sil = .8 + i / 100)
        if (i == 4L) u$origin <- "interval"
        if (!is.na(parent[i])) {
          u$origin <- "group"
          u$parent <- parent[i]
        }
        u
      })
    }
  )
  x <- cbind(sin(1:1000), cos(1:1000))
  d <- hdEMGDecompose(x, sampling_rate = 1000, extension_factor = 2L,
                      n_units = 7L, pnr_threshold = 1e5, extended_search = TRUE)
  kept <- c(5L, 6L, 2L, 4L, 7L)
  expect_identical(d$pulse_trains, trains[kept])
  expect_identical(d$quality$unit, 1:5)
  expect_identical(d$search$unit, d$quality$unit)
  expect_identical(d$search$origin, c("group", "group", "existing", "interval", "group"))
  expect_true(all(is.na(d$search$parent)))
  expect_length(d$mixed_parents, 2L)
  links <- d$search$mixed_parent
  expect_identical(is.na(links), is.na(parent[kept]))
  expect_identical(links[1L], links[5L])
  expect_setequal(links[!is.na(links)], 1:2)
  for (i in which(!is.na(links))) {
    old <- parent[kept[i]]
    p <- d$mixed_parents[[links[i]]]
    expect_identical(p$pulse_train, trains[[old]])
    expect_equal(p$filter, rep(old, nrow(d$filters)))
    expect_identical(p$temporal_filter, c(old, -old, old))
    expect_equal(p$pnr_db, 20 + old)
    expect_equal(p$sil, .8 + old / 100)
  }
  expect_equal(d$filters[1L, ], kept)
  expect_equal(d$temporal_filters, lapply(kept, function(i) c(i, -i, i)))
  expect_equal(d$quality$pnr_db, 20 + kept)
  expect_equal(d$quality$sil, .8 + kept / 100)
  expect_identical(muPulseTrains(d)$discharge, unlist(trains[kept]))
  expect_identical(muFiringStats(d)$n_discharges, lengths(trains[kept]))
  expect_length(muActionPotentialMaps(d), 5L)
  expect_identical(matchMotorUnits(d, trains[kept])$matched_unit, 1:5)
  expect_true(all(matchMotorUnits(d, trains[c(1, 3)])$roa_lag_aware < 1))
  expect_equal(nrow(muTrainOverlap(d)), choose(length(kept), 2))
})

test_that("overlap separates containment from agreement and respects lag and tolerance", {
  a <- c(100L, 200L, 350L, 460L, 510L, 610L, 760L, 880L, 950L, 1050L)
  b <- a[c(1L, 4L, 6L)] + 7L
  d <- structure(list(pulse_trains = list(a, b, c(300L, 700L, 1000L)),
                      sampling_rate = 1000), class = "hdemg_decomposition")
  before <- d
  exact <- muTrainOverlap(d, tol = 0, max_lag = 0)
  expect_identical(exact$matched, integer(3L))
  expect_true(all(is.na(exact$lag)))
  aligned <- muTrainOverlap(d, tol = 0, max_lag = 7L)
  expect_identical(aligned$unit_a, c(1L, 1L, 2L))
  expect_identical(aligned$unit_b, c(2L, 3L, 3L))
  expect_identical(aligned$lag[1], -7L)
  expect_equal(aligned$roa[1], .3)
  expect_equal(aligned$fraction_shorter[1], 1)
  expect_identical(muTrainOverlap(d), muTrainOverlap(d, tol = 2, max_lag = 20))
  expect_identical(d, before)
  # Even a wide tolerance cannot reuse the same event twice.
  d$pulse_trains <- list(c(100L, 102L), c(101L, 300L))
  expect_identical(muTrainOverlap(d, 1, 0)$matched, 1L)
  for (bad in list(NA, -1, Inf, 1.5, "1", numeric(0), c(1, 2))) {
    expect_error(muTrainOverlap(d, tol = bad), "tol")
    expect_error(muTrainOverlap(d, max_lag = bad), "max_lag")
  }
  for (p in list(list(), list(a))) {
    d$pulse_trains <- p
    expect_identical(muTrainOverlap(d), exact[0, ])
  }
})
