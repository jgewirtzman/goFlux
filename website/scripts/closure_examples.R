# Example figure for website/manualID.qmd: auto.id.closures() on a synthetic
# continuous record (one analyzer, three chambers placed one after another).
# No field data.
#
# Run from the root of the goFlux source tree:
#   Rscript website/scripts/closure_examples.R
# Writes website/images/auto_id_closures.png

suppressMessages(pkgload::load_all(".", quiet = TRUE))

set.seed(7)
t0 <- as.POSIXct("2024-06-01 10:00:00", tz = "UTC")
tt <- 0:1499
co2 <- 420 + rnorm(length(tt), 0, 0.5)
ch4 <- 2000 + rnorm(length(tt), 0, 1.5)
# closures: start (s), duration (s), CO2 and CH4 rates (per s)
cls <- data.frame(s = c(90, 560, 1050), dur = c(330, 360, 330),
                  rco2 = c(0.35, 0.5, 0.3), rch4 = c(0.15, 0.4, 0.1))
for (i in seq_len(nrow(cls))) {
  on <- tt >= cls$s[i] & tt < cls$s[i] + cls$dur[i]
  co2[on] <- co2[on] + cls$rco2[i] * (tt[on] - cls$s[i])
  ch4[on] <- ch4[on] + cls$rch4[i] * (tt[on] - cls$s[i])
}
# a CH4 spike (a disturbance or bubble) 40 s into the second closure
sp <- tt >= 600 & tt < 606; ch4[sp] <- ch4[sp] + c(80, 160, 140, 90, 50, 20)
dat <- data.frame(POSIX.time = t0 + tt, CO2dry_ppm = co2, CH4dry_ppb = ch4)

# notebook times: written 2 min late, 1 min early, and one not written down
aux <- data.frame(UniqueID = c("stem A", "stem B", "stem C"),
                  start.time = t0 + c(210, 500, 1000),
                  search.from = t0 + c(NA, NA, 900), search.to = t0 + c(NA, NA, 1400),
                  obs.length = 300, Vtot = 1, Area = 100, Pcham = 101.325, Tcham = 25)
m <- auto.id.closures(dat, aux)
lg <- attr(m, "log")
print(lg[, c("UniqueID", "method", "offset.secs", "start", "end", "window.secs", "adjusted")])

sec <- function(x) as.numeric(difftime(x, t0, units = "secs"))
png("website/images/auto_id_closures.png", width = 1500, height = 900, res = 150)
op <- par(mfrow = c(2, 1), mar = c(1.5, 5, 1, 1), oma = c(2.5, 0, 0, 0), mgp = c(2.6, 0.7, 0), las = 1)
for (g in c("CO2dry_ppm", "CH4dry_ppb")) {
  plot(tt, dat[[g]], type = "n", xlab = "", ylab = if (g == "CO2dry_ppm") "CO2 (ppm)" else "CH4 (ppb)")
  for (i in seq_len(nrow(lg))) {
    rect(sec(lg$start[i]), par("usr")[3], sec(lg$end[i]), par("usr")[4],
         col = adjustcolor("#E69F00", 0.3), border = NA)
  }
  points(tt, dat[[g]], pch = 16, cex = 0.25, col = "grey25")
  abline(v = sec(aux$start.time), col = "#0072B2", lwd = 1.5)
  abline(v = sec(lg$onset), col = "#D55E00", lty = 2)
  if (g == "CO2dry_ppm") {
    text(sec(aux$start.time), par("usr")[4], aux$UniqueID, pos = 1, cex = 0.8, col = "#0072B2")
    legend("topright", bty = "n", cex = 0.8, lty = c(1, 2, NA), pch = c(NA, NA, 15), pt.cex = 2,
           col = c("#0072B2", "#D55E00", adjustcolor("#E69F00", 0.5)),
           legend = c("notebook start", "detected onset", "window used"))
  }
}
mtext("Time (s)", side = 1, outer = TRUE, line = 1)
par(op); dev.off()
