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

# ---- Step-by-step figure: website/images/auto_id_steps.png ------------------
# Same record. (1) running slope and the closures it finds; (2) pairing with
# the notebook times; (3) the spike check in stem B.
cl <- attr(m, "closures")
ys <- run.med(dat$CO2dry_ppm, 5); sl <- run.slope(tt, ys, 21)
col.nb <- "#0072B2"; col.on <- "#D55E00"; col.win <- adjustcolor("#E69F00", 0.3)

png("website/images/auto_id_steps.png", width = 1500, height = 1900, res = 150)
layout(matrix(1:5, ncol = 1), heights = c(1, 0.8, 0.75, 1, 0.9))
op <- par(mar = c(2, 5, 2.2, 1), mgp = c(2.6, 0.7, 0), las = 1, cex.main = 1, font.main = 1, adj = 0)

# A: CO2, smoothed, with the detected closures
plot(tt, dat$CO2dry_ppm, pch = 16, cex = 0.25, col = "grey55", xlab = "", ylab = "CO2 (ppm)",
     main = "A")
lines(tt, ys, col = "black", lwd = 0.8)
for (i in seq_len(nrow(cl))) rect(sec(cl$onset[i]), par("usr")[3], sec(cl$seg.end[i]), par("usr")[4],
                                  col = adjustcolor("grey50", 0.15), border = NA)
abline(v = sec(cl$onset), col = col.on, lty = 2)
legend("topright", bty = "n", cex = 0.85, lty = c(1, 2, NA), pch = c(NA, NA, 15), pt.cex = 2,
       col = c("black", col.on, adjustcolor("grey50", 0.3)),
       legend = c("smoothed CO2", "onset: lowest point just before the run", "closure: onset to end of run"))

# B: running slope against the threshold
plot(tt, sl, type = "l", xlab = "", ylab = "slope (ppm/s)", ylim = c(-0.3, 0.7),
     main = "B")
up <- sl > 0.08
polygon(c(tt, rev(tt)), c(ifelse(up, sl, 0.08), rep(0.08, length(tt))), col = adjustcolor(col.on, 0.35), border = NA)
abline(h = 0.08, col = col.on); abline(h = 0, col = "grey70")

# C: matching to the notebook
plot(NA, xlim = range(tt), ylim = c(0, 3), yaxt = "n", xlab = "", ylab = "",
     main = "C")
axis(2, at = c(0.8, 2.2), labels = c("onsets", "notebook"), tick = FALSE)
rect(sec(aux$search.from[3]), 1.9, sec(aux$search.to[3]), 2.5, col = adjustcolor(col.nb, 0.15), border = NA)
text(sec(aux$search.to[3]), 1.9, "search window", pos = 2, cex = 0.8, col = col.nb)
points(sec(aux$start.time), rep(2.2, 3), pch = 21, bg = col.nb, col = "white", cex = 2)
text(sec(aux$start.time), 2.55, aux$UniqueID, cex = 0.85, col = col.nb)
points(sec(cl$onset), rep(0.8, nrow(cl)), pch = 21, bg = col.on, col = "white", cex = 2)
mi <- match(lg$UniqueID, aux$UniqueID)
arrows(sec(aux$start.time[mi]), 2.05, sec(lg$onset), 0.95, length = 0.08, col = "grey30")
text(sec(lg$onset), 0.35, paste0(ifelse(lg$offset.secs > 0, "+", ""), round(lg$offset.secs), " s"), cex = 0.8)

# D: stem B, CH4 departures from a 15 s running median
b <- lg[lg$UniqueID == "stem B", ]; cb <- cl[cl$UniqueID %in% "stem B", ]
w <- dat[dat$POSIX.time >= b$onset & dat$POSIX.time <= min(cb$seg.end - 5, b$onset + 360), ]
y <- w$CH4dry_ppb; res <- y - run.med(y, 15); sd.r <- 1.4826 * median(abs(diff(y))) / sqrt(2)
thr <- max(8 * sd.r, 15); bad <- abs(res) > thr; tw <- sec(w$POSIX.time)
plot(tw, res, pch = 16, cex = 0.5, col = ifelse(bad, col.on, "grey30"), xlab = "", ylim = c(-2 * thr, max(res) * 1.05), ylab = "CH4 − running median (ppb)",
     main = "D")
abline(h = c(-thr, thr), col = col.on, lty = 2); abline(h = 0, col = "grey70")
text(max(tw), thr * 1.6, paste0("threshold ±", round(thr), " ppb"), pos = 2, offset = 0, cex = 0.8, col = col.on)

# E: stem B window, before and after
v <- dat[dat$POSIX.time >= b$onset - 30 & dat$POSIX.time <= b$onset + 420, ]
plot(sec(v$POSIX.time), v$CH4dry_ppb, type = "n", xlab = "Time (s)", ylab = "CH4 (ppb)",
     main = "E")
rect(sec(b$start), par("usr")[3], sec(b$end), par("usr")[4], col = col.win, border = NA)
rect(sec(b$onset), par("usr")[3], sec(b$onset) + 180, par("usr")[4], border = "grey30", lty = 2)
points(sec(v$POSIX.time), v$CH4dry_ppb, pch = 16, cex = 0.35, col = "grey25")
abline(v = sec(b$onset), col = col.on, lty = 2)
legend(sec(b$end) + 5, par("usr")[3] + 0.35 * diff(par("usr")[3:4]), bty = "n", cex = 0.85, pch = c(0, 15), pt.cex = 2, col = c("grey30", adjustcolor("#E69F00", 0.5)),
       legend = c("default window: onset + 180 s", "window used"))
mtext("Time (s)", side = 1, line = 2.2, cex = 0.8, adj = 0.5)
par(op); dev.off()
