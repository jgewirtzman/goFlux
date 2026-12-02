t0 <- as.POSIXct("2024-06-01 10:00:00", tz = "UTC")

# A continuous record with chambers closed at `closes` (s) for `dur` s each
make_day <- function(closes = c(100, 650), dur = 300, n = 1200, seed = 3) {
  set.seed(seed)
  tt <- 0:(n - 1)
  co2 <- 420 + rnorm(n, 0, 0.5); ch4 <- 2000 + rnorm(n, 0, 1)
  for (s in closes) {
    on <- tt >= s & tt < s + dur
    co2[on] <- co2[on] + 0.4 * (tt[on] - s); ch4[on] <- ch4[on] + 0.1 * (tt[on] - s)
  }
  data.frame(POSIX.time = t0 + tt, CO2dry_ppm = co2, CH4dry_ppb = ch4)
}

test_that("find.closures() finds each closure and its onset", {
  d <- make_day()
  cl <- find.closures(d$POSIX.time, d$CO2dry_ppm)
  expect_equal(nrow(cl), 2)
  # onset = lowest smoothed value near the start of the rise: on a flat, noisy
  # baseline it can fall a few seconds early
  expect_true(all(abs(as.numeric(cl$onset - (t0 + c(100, 650)), units = "secs")) <= 15))
  expect_true(all(abs(as.numeric(cl$seg.end - (t0 + c(400, 950)), units = "secs")) <= 15))
  expect_equal(nrow(find.closures(d$POSIX.time, rep(420, nrow(d)))), 0)
})

test_that("find.closures() does not bridge gaps in the record", {
  d <- make_day(closes = 100)
  d <- d[!(d$POSIX.time >= t0 + 180 & d$POSIX.time < t0 + 300), ]   # 120 s gap
  cl <- find.closures(d$POSIX.time, d$CO2dry_ppm)
  expect_true(all(cl$seg.end <= t0 + 180 | cl$onset >= t0 + 300))
})

test_that("match.closures() pairs written starts first, then search windows", {
  cl <- data.frame(onset = t0 + c(60, 700, 1300), seg.end = t0 + c(400, 1000, 1600), rise = 50)
  aux <- data.frame(UniqueID = c("A", "B", "C", "D"), start.time = t0 + c(0, 720, 1200, 5000),
                    search.from = t0 + c(NA, NA, 600, NA), search.to = t0 + c(NA, NA, 1500, NA))
  m <- match.closures(cl, aux)
  expect_equal(m$closure, c(1L, 2L, 3L, NA))               # C cannot take B's closure
  expect_equal(m$method, c("written start", "written start", "search window", NA))
  expect_equal(m$n.candidates[3], 1L)
  # each closure used once: two notebook starts near one closure
  m2 <- match.closures(cl[1, ], data.frame(UniqueID = c("A", "B"), start.time = t0 + c(50, 90)))
  expect_equal(m2$closure, c(1L, NA))
})

test_that("trim.spikes() keeps the window without spikes and avoids one", {
  set.seed(2)
  d <- data.frame(POSIX.time = t0 + 0:400,
                  CO2dry_ppm = 420 + 0.5 * (0:400) + rnorm(401, 0, 0.5),
                  CH4dry_ppb = 2000 + 0.2 * (0:400) + rnorm(401, 0, 1))
  w <- trim.spikes(d, t0, t0 + 400)
  expect_equal(w$adjusted, 0); expect_equal(w$start, t0); expect_equal(w$end, t0 + 180)
  d$CH4dry_ppb[61:64] <- d$CH4dry_ppb[61:64] + 300
  w <- trim.spikes(d, t0, t0 + 400)
  expect_equal(w$adjusted, 1)
  expect_true(w$start > t0 + 64)                           # starts after the spike
  expect_equal(as.numeric(w$end - w$start, units = "secs"), 180)
  # curvature is not a spike
  d2 <- d; d2$CH4dry_ppb <- 2000 + 400 * (1 - exp(-0.01 * (0:400))) + rnorm(401, 0, 1)
  expect_equal(trim.spikes(d2, t0, t0 + 400)$adjusted, 0)
})

test_that("auto.id.closures() returns click.peak2-format windows and a log", {
  d <- make_day()
  aux <- data.frame(UniqueID = c("tree1", "tree2", "leaf"), start.time = t0 + c(60, 700, 1000),
                    obs.length = 300, Vtot = 1, Area = 100, Pcham = 101.325, Tcham = 25,
                    fixed = c(FALSE, FALSE, TRUE))
  m <- auto.id.closures(d, aux)
  lg <- attr(m, "log")
  expect_equal(lg$method, c("written start", "written start", "fixed"))
  expect_true(all(lg$used))
  expect_true(all(c("flag", "Etime", "start.time_corr", "end.time_corr", "obs.length_corr", "Vtot") %in% names(m)))
  expect_equal(as.numeric(tapply(m$flag, m$UniqueID, sum)[c("tree1", "tree2", "leaf")]), c(181, 181, 181))
  expect_equal(unique(m$start.time_corr[m$UniqueID == "leaf"]), t0 + 1000)
  expect_equal(sum(!is.na(attr(m, "closures")$UniqueID)), 2)
  # the windows run through goFlux()
  m$CO2_prec <- 0.5; m$H2O_ppm <- 10000
  f <- suppressWarnings(suppressMessages(goFlux(m, "CO2dry_ppm")))
  expect_equal(nrow(f), 3)
})
