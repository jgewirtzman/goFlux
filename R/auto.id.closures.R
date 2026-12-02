#' Chamber closures in a continuous trace, from the running CO2 slope
#'
#' Finds every chamber closure in a continuous analyzer record (for example a
#' whole field day) without notebook times. The concentration is smoothed
#' with a running median over \code{smooth.secs}, and a running linear slope
#' is taken over \code{slope.secs}. A closure is a run of slopes above
#' \code{rise.rate} that lasts at least \code{min.dur} seconds and rises by at
#' least \code{min.rise}. Its onset is the lowest smoothed concentration from
#' \code{onset.back} seconds before the run starts to \code{onset.fwd} seconds
#' after; it ends where the run ends (when the chamber is lifted the
#' concentration falls). Runs never bridge a gap in the record longer than
#' \code{gap.secs}. Used by \code{\link[goFlux]{auto.id.closures}}.
#'
#' The defaults of \code{rise.rate}, \code{min.rise} and \code{conc.range} are
#' for CO2 in ppm on a respiring surface (stems, soils); set them for any
#' other gas or unit.
#'
#' @param time POSIXct time stamps.
#' @param conc numerical; concentrations (ppm for CO2).
#' @param rise.rate numerical; running slope (units of \code{conc} per second)
#'                  above which the chamber counts as closed. Default 0.08.
#' @param slope.secs numerical; length (s) of the running slope. Default 20.
#' @param smooth.secs numerical; length (s) of the running median applied
#'                    before the slope. Default 5.
#' @param min.dur numerical; minimum duration (s) of a closure. Default 75.
#' @param min.rise numerical; minimum rise from onset to end, units of
#'                 \code{conc}. Default 15.
#' @param onset.back,onset.fwd numerical; seconds before and after the start
#'                             of the run searched for the onset. Defaults
#'                             30 and 10.
#' @param gap.secs numerical; a gap longer than this (s) splits the record.
#'                 Default 10.
#' @param conc.range numerical vector of length 2; values outside it are
#'                   dropped first (analyzer error values). Default
#'                   \code{c(250, 50000)} (ppm CO2).
#'
#' @details The window lengths are converted to numbers of observations with
#'          the median logging interval (rounded up to an odd number). On a
#'          flat, noisy baseline the onset (the lowest point before the rise)
#'          can fall a few seconds before the true closure; the window then
#'          starts on the baseline, which \code{\link[goFlux]{goFlux}}
#'          tolerates but a deadband can remove.
#'
#' @returns A data.frame with one row per closure: \code{onset},
#'          \code{seg.end} (POSIXct, in the time zone of \code{time}) and
#'          \code{rise} (units of \code{conc}). Zero rows if none is found.
#'
#' @include goFlux-package.R
#'
#' @seealso \code{\link[goFlux]{auto.id.closures}},
#'          \code{\link[goFlux]{match.closures}},
#'          \code{\link[goFlux]{trim.spikes}}, \code{\link[goFlux]{find.rise}}
#'
#' @examples
#' set.seed(1)
#' t0 <- as.POSIXct("2024-06-01 10:00:00", tz = "UTC")
#' co2 <- c(rep(420, 120), 420 + 0.5 * (0:299), rep(420, 200),
#'          420 + 0.4 * (0:239), rep(420, 100)) + rnorm(960, 0, 0.5)
#' find.closures(t0 + 0:959, co2)
#' @export
find.closures <- function(time, conc, rise.rate = 0.08, slope.secs = 20,
                          smooth.secs = 5, min.dur = 75, min.rise = 15,
                          onset.back = 30, onset.fwd = 10, gap.secs = 10,
                          conc.range = c(250, 50000)) {
  if(length(time) != length(conc)) stop("'time' and 'conc' must have the same length")
  if(!inherits(time, "POSIXct")) stop("'time' must be POSIXct")
  tz <- attr(time, "tzone"); if(is.null(tz)) tz <- ""
  empty <- data.frame(onset = as.POSIXct(character(0), tz = tz),
                      seg.end = as.POSIXct(character(0), tz = tz), rise = numeric(0))
  ok <- !is.na(time) & is.finite(conc) & conc > conc.range[1] & conc < conc.range[2]
  o <- order(time[ok]); t <- as.numeric(time[ok])[o]; y <- conc[ok][o]
  if(length(t) < 3) return(empty)
  dt <- stats::median(diff(t)[diff(t) > 0])
  k.med <- n.odd(smooth.secs, dt); k.slope <- n.odd(slope.secs, dt)
  blk <- cumsum(c(1, diff(t) > gap.secs))
  out <- list()
  for(b in unique(blk)){
    ii <- which(blk == b); if(length(ii) < min.dur / dt) next
    tt <- t[ii]; ys <- run.med(y[ii], k.med)
    up <- run.slope(tt - tt[1], ys, k.slope) > rise.rate
    r <- rle(up); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
    for(j in which(r$values)){
      a <- starts[j]; z <- ends[j]
      if(tt[z] - tt[a] < min.dur) next
      w0 <- which(tt >= tt[a] - onset.back & tt <= tt[a] + onset.fwd)
      on <- w0[which.min(ys[w0])]
      if(ys[z] - ys[on] < min.rise) next
      out[[length(out) + 1]] <- data.frame(onset = tt[on], seg.end = tt[z], rise = ys[z] - ys[on])
    }
  }
  if(!length(out)) return(empty)
  s <- do.call(rbind, out)
  s$onset <- as.POSIXct(s$onset, origin = "1970-01-01", tz = tz)
  s$seg.end <- as.POSIXct(s$seg.end, origin = "1970-01-01", tz = tz)
  s
}

#' Match detected closures to notebook start times
#'
#' Pairs the closures found by \code{\link[goFlux]{find.closures}} with the
#' measurements of an auxiliary file, each closure used at most once.
#' \enumerate{
#'   \item Measurements with a written start time: the closest pairs of
#'         notebook start and closure onset are taken first (greedy), as long
#'         as they are within \code{tol.secs} of each other.
#'   \item Measurements with a search window (\code{search.from} and
#'         \code{search.to} in \code{auxfile}, for example when the start time
#'         was not written down): the closure not yet taken whose onset lies
#'         in the window and is closest to \code{start.time}.
#' }
#' Run it separately for each analyzer.
#'
#' @param closures data.frame from \code{\link[goFlux]{find.closures}}.
#' @param auxfile data.frame with the columns \code{UniqueID} and
#'                \code{start.time} (POSIXct, on the analyzer's clock), and
#'                optionally \code{search.from} and \code{search.to} (POSIXct).
#'                Rows with both set are matched in step 2.
#' @param tol.secs numerical; largest distance (s) between a written start and
#'                 a closure onset in step 1. Default 420.
#'
#' @returns A data.frame with one row per row of \code{auxfile}:
#'          \code{UniqueID}, \code{closure} (row of \code{closures}, \code{NA}
#'          if unmatched), \code{onset}, \code{seg.end}, \code{method}
#'          (\code{"written start"}, \code{"search window"} or \code{NA}) and
#'          \code{n.candidates} (free closures in the search window).
#'
#' @include goFlux-package.R
#'
#' @seealso \code{\link[goFlux]{find.closures}},
#'          \code{\link[goFlux]{auto.id.closures}},
#'          \code{\link[goFlux]{find.clock.offset}} (to put notebook times on
#'          the analyzer clock first)
#'
#' @examples
#' t0 <- as.POSIXct("2024-06-01 10:00:00", tz = "UTC")
#' cl <- data.frame(onset = t0 + c(60, 700, 1300), seg.end = t0 + c(400, 1000, 1600), rise = 50)
#' aux <- data.frame(UniqueID = c("A", "B", "C"), start.time = t0 + c(0, 720, 1200),
#'                   search.from = t0 + c(NA, NA, 1100), search.to = t0 + c(NA, NA, 1500))
#' match.closures(cl, aux)
#' @export
match.closures <- function(closures, auxfile, tol.secs = 420) {
  if(!all(c("onset", "seg.end") %in% names(closures))) stop("'closures' must come from find.closures()")
  if(!all(c("UniqueID", "start.time") %in% names(auxfile))) stop("'auxfile' must contain 'UniqueID' and 'start.time'")
  n <- nrow(auxfile)
  wide <- if(all(c("search.from", "search.to") %in% names(auxfile)))
            !is.na(auxfile$search.from) & !is.na(auxfile$search.to) else rep(FALSE, n)
  seg <- rep(NA_integer_, n); method <- rep(NA_character_, n); ncand <- rep(NA_integer_, n)
  taken <- rep(FALSE, nrow(closures))
  on <- as.numeric(closures$onset); st <- as.numeric(auxfile$start.time)
  # 1. written starts: greedy nearest pairs within tol.secs
  ii <- which(!wide & !is.na(st))
  if(length(ii) && nrow(closures)){
    pr <- expand.grid(i = ii, s = seq_len(nrow(closures)))
    pr$dist <- abs(on[pr$s] - st[pr$i])
    pr <- pr[pr$dist <= tol.secs, ]; pr <- pr[order(pr$dist), ]
    for(r in seq_len(nrow(pr))){
      if(!is.na(seg[pr$i[r]]) || taken[pr$s[r]]) next
      seg[pr$i[r]] <- pr$s[r]; taken[pr$s[r]] <- TRUE; method[pr$i[r]] <- "written start"
    }
  }
  # 2. search windows: closest free closure inside the window
  for(i in which(wide)){
    free <- which(!taken & on >= as.numeric(auxfile$search.from[i]) & on <= as.numeric(auxfile$search.to[i]))
    ncand[i] <- length(free)
    if(!length(free)) next
    s <- free[which.min(abs(on[free] - st[i]))]
    seg[i] <- s; taken[s] <- TRUE; method[i] <- "search window"
  }
  data.frame(UniqueID = auxfile$UniqueID, closure = seg,
             onset = closures$onset[seg], seg.end = closures$seg.end[seg],
             method = method, n.candidates = ncand, stringsAsFactors = FALSE)
}

#' Window of a fixed length that avoids spikes and dips
#'
#' Starting at the onset of a closure, takes a window of \code{target.secs}
#' seconds, stopping \code{end.buffer} seconds before the closure ends. If a
#' spike or dip falls inside that window in any of the \code{spike.min} gases,
#' the stretch from the onset to \code{2 * target.secs} (or the closure end)
#' is split at every spike or dip, and the longest clean stretch, up to
#' \code{target.secs}, is kept (the earliest of equal ones).
#'
#' A spike or dip is a departure from a running median over
#' \code{median.secs} that exceeds both \code{spike.k} times the noise and
#' \code{spike.min} for that gas. The noise is the robust standard deviation
#' of the one-step differences divided by \eqn{\sqrt{2}}. Curvature is not a
#' spike: it moves the running median with it. Observations within
#' \code{pad.secs} of a spike or dip are left out as well.
#'
#' @param dataframe data.frame with \code{POSIX.time} and the gas columns
#'                  named in \code{spike.min}.
#' @param onset,seg.end POSIXct; onset and end of the closure (from
#'                      \code{\link[goFlux]{find.closures}}).
#' @param target.secs numerical; window length (s). Default 180.
#' @param end.buffer numerical; seconds kept clear before \code{seg.end}.
#'                   Default 5.
#' @param spike.min named numerical vector; for each gas column, the smallest
#'                  departure (units of that column) counted as a spike or
#'                  dip. Default \code{c(CO2dry_ppm = 20, CH4dry_ppb = 15)};
#'                  gases missing from \code{dataframe} are skipped.
#' @param spike.k numerical; spike threshold in multiples of the noise.
#'                Default 8.
#' @param median.secs numerical; length (s) of the running median. Default 15.
#' @param pad.secs numerical; seconds left out around each spike or dip.
#'                 Default 3.
#' @param min.valid numerical; a gas with fewer valid observations in the
#'                  stretch is not checked. Default 30.
#' @param min.secs numerical; a stretch shorter than this (s) is not checked.
#'                 Default 60.
#'
#' @returns A list: \code{start}, \code{end} (POSIXct) and \code{adjusted}:
#'          0 if the window was not changed, 1 if it was moved or shortened
#'          to avoid a spike or dip, 2 if no clean stretch was found (the
#'          unchanged window is returned), \code{NA} if there were too few
#'          observations to check.
#'
#' @include goFlux-package.R
#'
#' @seealso \code{\link[goFlux]{auto.id.closures}},
#'          \code{\link[goFlux]{find.closures}}
#'
#' @examples
#' set.seed(2)
#' t0 <- as.POSIXct("2024-06-01 10:00:00", tz = "UTC")
#' d <- data.frame(POSIX.time = t0 + 0:400,
#'                 CO2dry_ppm = 420 + 0.5 * (0:400) + rnorm(401, 0, 0.5),
#'                 CH4dry_ppb = 2000 + 0.2 * (0:400) + rnorm(401, 0, 1))
#' d$CH4dry_ppb[61:64] <- d$CH4dry_ppb[61:64] + 300   # a CH4 spike at 60 s
#' trim.spikes(d, onset = t0, seg.end = t0 + 400)
#' @export
trim.spikes <- function(dataframe, onset, seg.end, target.secs = 180, end.buffer = 5,
                        spike.min = c(CO2dry_ppm = 20, CH4dry_ppb = 15), spike.k = 8,
                        median.secs = 15, pad.secs = 3, min.valid = 30, min.secs = 60) {
  if(is.null(names(spike.min)) || any(!nzchar(names(spike.min)))) stop("'spike.min' must be named by gas column")
  d <- dataframe
  hi <- min(onset + target.secs, seg.end - end.buffer)
  lim <- min(seg.end - end.buffer, onset + 2 * target.secs)
  w <- d[d$POSIX.time >= onset & d$POSIX.time <= lim, ]
  w <- w[order(w$POSIX.time), ]
  tw <- as.numeric(w$POSIX.time)
  dt <- if(nrow(w) > 1) stats::median(diff(tw)[diff(tw) > 0]) else 1
  if(nrow(w) * dt < min.secs || nrow(w) < min.valid) return(list(start = onset, end = hi, adjusted = NA))
  te <- tw - as.numeric(onset)
  k.med <- n.odd(median.secs, dt)
  bad <- rep(FALSE, nrow(w))
  for(g in intersect(names(spike.min), names(w))){
    y <- w[[g]]; ok <- is.finite(y)
    if(sum(ok) < min.valid) next
    res <- rep(0, length(y)); res[ok] <- y[ok] - run.med(y[ok], k.med)
    sdr <- 1.4826 * stats::median(abs(diff(y[ok]))) / sqrt(2)
    bad <- bad | (ok & abs(res) > max(spike.k * sdr, spike.min[[g]])) | !ok
  }
  if(!any(bad[te <= target.secs])) return(list(start = onset, end = hi, adjusted = 0))
  np <- max(1, round(pad.secs / dt)); pad <- bad; nb <- length(bad)
  for(s in seq_len(min(np, nb - 1)))
    pad <- pad | c(bad[-(1:s)], rep(FALSE, s)) | c(rep(FALSE, s), bad[1:(nb - s)])
  r <- rle(!pad); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  cand <- which(r$values)
  if(!length(cand)) return(list(start = onset, end = hi, adjusted = 2))
  len <- te[ends[cand]] - te[starts[cand]]
  k <- cand[which.max(pmin(len, target.secs))]
  st <- w$POSIX.time[starts[k]]
  list(start = st, end = min(w$POSIX.time[ends[k]], st + target.secs), adjusted = 1)
}

#' Automatic observation windows from closures detected in a continuous trace
#'
#' A non-interactive alternative to \code{\link[goFlux]{click.peak2}} for
#' chambers placed by hand one after another (stems, soils) and recorded by
#' one analyzer, when the notebook start times are approximate or missing.
#' \enumerate{
#'   \item \code{\link[goFlux]{find.closures}} finds every closure in the
#'         record from the running slope of \code{gastype};
#'   \item \code{\link[goFlux]{match.closures}} pairs them with the
#'         measurements of \code{auxfile};
#'   \item \code{\link[goFlux]{trim.spikes}} takes a window of
#'         \code{target.secs} from each onset, moved or shortened to avoid
#'         spikes and dips.
#' }
#' Measurements with \code{fixed = TRUE} in \code{auxfile} (for example a
#' chamber with no CO2 rise to detect) get the window from \code{start.time}
#' to \code{start.time + target.secs}. Windows shorter than \code{min.secs}
#' are not returned. Review every window (\code{plot.dir}) and click the ones
#' to redo with \code{\link[goFlux]{click.peak2}}.
#'
#' Run it separately for each analyzer: closures from different analyzers
#' overlap in time.
#'
#' @param dataframe data.frame; the analyzer record (from an import
#'                  function), with \code{POSIX.time} and the gas columns.
#'                  It should cover every measurement in \code{auxfile}, with
#'                  enough data around them to see each closure start and end.
#' @param auxfile data.frame; one row per measurement, with \code{UniqueID},
#'                \code{start.time} (POSIXct, on the analyzer's clock; see
#'                \code{\link[goFlux]{find.clock.offset}}) and the chamber
#'                columns needed by \code{\link[goFlux]{goFlux}} (\code{Vtot},
#'                \code{Area}, ...). Optional: \code{search.from} and
#'                \code{search.to} (POSIXct) to search a time window instead
#'                of matching \code{start.time}; \code{fixed} (logical).
#' @param gastype character string; the column used to find closures.
#'                Default \code{"CO2dry_ppm"}.
#' @param tol.secs numerical; see \code{\link[goFlux]{match.closures}}.
#'                 Default 420.
#' @param target.secs numerical; window length (s). Default 180.
#' @param min.secs numerical; shortest window kept (s). Default 60.
#' @param shoulder numerical; seconds of data kept on each side of the window
#'                 (with \code{flag = 0}). Default 30.
#' @param spike.min,spike.k further arguments to
#'                          \code{\link[goFlux]{trim.spikes}}.
#' @param plot.dir character string; folder for one diagnostic PNG per
#'                 measurement (a panel per \code{spike.min} gas; window in
#'                 red, notebook start in blue). Default \code{NULL}: no plots.
#' @param ... further arguments to \code{\link[goFlux]{find.closures}}; set
#'            \code{rise.rate}, \code{min.rise} and \code{conc.range} when
#'            \code{gastype} is not CO2 in ppm.
#'
#' @returns A data.frame in the format of \code{\link[goFlux]{click.peak2}}
#'          (all windows bound together, with the \code{auxfile} columns,
#'          \code{flag}, \code{Etime}, \code{start.time_corr},
#'          \code{end.time_corr} and \code{obs.length_corr}), ready for
#'          \code{\link[goFlux]{goFlux}}. Attributes: \code{"log"}, a
#'          data.frame with one row per measurement (\code{UniqueID},
#'          \code{method}, \code{start.time}, \code{onset}, \code{offset.secs}
#'          (onset minus notebook start), \code{start}, \code{end},
#'          \code{window.secs}, \code{adjusted}, \code{n.candidates},
#'          \code{used}); and \code{"closures"}, the output of
#'          \code{\link[goFlux]{find.closures}} with the \code{UniqueID}
#'          each closure was matched to.
#'
#' @include goFlux-package.R
#'
#' @seealso \code{\link[goFlux]{auto.id.rise}} (when each record holds one
#'          measurement), \code{\link[goFlux]{windows.from.table}},
#'          \code{\link[goFlux]{click.peak2}}
#'
#' @examples
#' set.seed(3)
#' t0 <- as.POSIXct("2024-06-01 10:00:00", tz = "UTC")
#' tt <- 0:1199
#' co2 <- 420 + rnorm(1200, 0, 0.5); ch4 <- 2000 + rnorm(1200, 0, 1)
#' for(s in c(100, 650)) {
#'   on <- tt >= s & tt < s + 300
#'   co2[on] <- co2[on] + 0.4 * (tt[on] - s); ch4[on] <- ch4[on] + 0.1 * (tt[on] - s)
#' }
#' dat <- data.frame(POSIX.time = t0 + tt, CO2dry_ppm = co2, CH4dry_ppb = ch4)
#' aux <- data.frame(UniqueID = c("tree1", "tree2"), start.time = t0 + c(60, 700),
#'                   obs.length = 300, Vtot = 1, Area = 100, Pcham = 101.325, Tcham = 25)
#' manID <- auto.id.closures(dat, aux)
#' attr(manID, "log")
#' @export
auto.id.closures <- function(dataframe, auxfile, gastype = "CO2dry_ppm", tol.secs = 420,
                             target.secs = 180, min.secs = 60, shoulder = 30,
                             spike.min = c(CO2dry_ppm = 20, CH4dry_ppb = 15), spike.k = 8,
                             plot.dir = NULL, ...) {
  if(!"POSIX.time" %in% names(dataframe)) stop("'dataframe' must contain 'POSIX.time'")
  if(!gastype %in% names(dataframe)) stop("column '", gastype, "' not found in 'dataframe'")
  if(!all(c("UniqueID", "start.time") %in% names(auxfile))) stop("'auxfile' must contain 'UniqueID' and 'start.time'")
  if(anyDuplicated(auxfile$UniqueID)) stop("'UniqueID' must be unique in 'auxfile'")
  if(!grepl("^CO2.*_ppm$", gastype) && !all(c("rise.rate", "min.rise", "conc.range") %in% names(list(...)))){
    warning("the defaults of 'rise.rate', 'min.rise' and 'conc.range' are for CO2 in ppm; ",
            "set them for '", gastype, "'", call. = FALSE)}
  d <- as.data.frame(dataframe); d <- d[order(d$POSIX.time), ]
  aux <- as.data.frame(auxfile)
  fixed <- if("fixed" %in% names(aux)) !is.na(aux$fixed) & as.logical(aux$fixed) else rep(FALSE, nrow(aux))

  cl <- find.closures(d$POSIX.time, d[[gastype]], ...)
  m <- match.closures(cl, aux[!fixed, , drop = FALSE], tol.secs = tol.secs)
  m <- m[match(aux$UniqueID, m$UniqueID), ]; m$UniqueID <- aux$UniqueID
  m$method[fixed] <- "fixed"
  cl$UniqueID <- NA_character_; cl$UniqueID[m$closure[!is.na(m$closure)]] <- m$UniqueID[!is.na(m$closure)]

  keep <- setdiff(names(aux), c("search.from", "search.to", "fixed"))
  if(!is.null(plot.dir)) dir.create(plot.dir, recursive = TRUE, showWarnings = FALSE)
  out <- list(); log <- vector("list", nrow(aux))
  for(i in seq_len(nrow(aux))){
    uid <- aux$UniqueID[i]; s0 <- e0 <- on <- as.POSIXct(NA); adj <- NA; used <- FALSE
    if(fixed[i]){
      on <- aux$start.time[i]; s0 <- on; e0 <- on + target.secs; adj <- 0
    } else if(!is.na(m$closure[i])){
      on <- m$onset[i]
      w <- trim.spikes(d, on, m$seg.end[i], target.secs = target.secs,
                       spike.min = spike.min, spike.k = spike.k)
      s0 <- w$start; e0 <- w$end; adj <- w$adjusted
    }
    ws <- if(is.na(s0)) NA_real_ else as.numeric(e0 - s0, units = "secs")
    if(!is.na(ws) && ws >= min.secs){
      sub <- d[d$POSIX.time >= s0 - shoulder & d$POSIX.time <= e0 + shoulder, ]
      sub <- cbind(aux[rep(i, nrow(sub)), keep, drop = FALSE],
                   sub[, setdiff(names(sub), keep), drop = FALSE])
      out[[uid]] <- flag.window(sub, s0, e0); used <- TRUE
    }
    log[[i]] <- data.frame(UniqueID = uid, method = m$method[i], start.time = aux$start.time[i],
                           onset = on, offset.secs = as.numeric(on - aux$start.time[i], units = "secs"),
                           start = s0, end = e0, window.secs = ws, adjusted = adj,
                           n.candidates = m$n.candidates[i], used = used, stringsAsFactors = FALSE)
    if(!is.null(plot.dir)) draw.closure.window(d, aux$start.time[i], s0, e0, uid, m$method[i],
                                               intersect(names(spike.min), names(d)), plot.dir, i)
  }
  log <- do.call(rbind, log)
  nu <- sum(!log$used)
  if(nu) message(nu, " of ", nrow(log), " measurements have no window: ",
                 paste(log$UniqueID[!log$used], collapse = ", "))
  res <- if(length(out)) do.call(rbind, out) else NULL
  if(!is.null(res)) rownames(res) <- NULL
  attr(res, "log") <- log
  attr(res, "closures") <- cl
  res
}

# Number of observations in about `secs` seconds at interval `dt`, made odd.
n.odd <- function(secs, dt) { k <- max(1, round(secs / dt)); if(k %% 2 == 0) k + 1 else k }

run.med <- function(y, k) {
  if(k < 3 || length(y) < k) return(y)
  as.numeric(stats::runmed(y, k, endrule = "median"))
}

# Running least-squares slope over k observations centred on each point.
run.slope <- function(t, y, k) {
  n <- length(y); h <- k %/% 2
  cs <- function(v) c(0, cumsum(v))
  St <- cs(t); Sy <- cs(y); Stt <- cs(t * t); Sty <- cs(t * y)
  i <- seq_len(n); lo <- pmax(1, i - h); hi <- pmin(n, i + h); m <- hi - lo + 1
  st <- St[hi + 1] - St[lo]; sy <- Sy[hi + 1] - Sy[lo]
  stt <- Stt[hi + 1] - Stt[lo]; sty <- Sty[hi + 1] - Sty[lo]
  (m * sty - st * sy) / (m * stt - st^2)
}

draw.closure.window <- function(d, st, s0, e0, uid, method, gases, plot.dir, k) {
  ctr <- if(is.na(s0)) st else s0
  lo <- min(ctr, st, na.rm = TRUE) - 240
  hi <- max(c(ctr + 300, if(!is.na(e0)) e0 + 120), na.rm = TRUE)
  w <- d[d$POSIX.time >= lo & d$POSIX.time <= hi, ]
  grDevices::png(file.path(plot.dir, paste0(sprintf("%03d", k), "_", uid, ".png")),
                 900, 300 * max(1, length(gases)))
  op <- graphics::par(mfrow = c(max(1, length(gases)), 1), mar = c(3, 4.5, 2.5, 1))
  on.exit({ graphics::par(op); grDevices::dev.off() })
  for(i in seq_along(gases)){
    fl <- !is.na(s0) & w$POSIX.time >= s0 & w$POSIX.time <= e0
    graphics::plot(w$POSIX.time, w[[gases[i]]], col = ifelse(fl, "red", "grey40"), pch = 16,
                   cex = 0.5, ylab = gases[i], xlab = "",
                   main = if(i == 1) paste(uid, "-", if(is.na(method)) "no closure matched" else method) else "")
    if(!is.na(st)) graphics::abline(v = st, col = "blue")
  }
}
