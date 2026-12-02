# Example figures for website/goAquaFlux.qmd: synthetic floating-chamber traces
# with a known diffusive slope and known bubbles, run through goAquaFlux() and
# drawn with flux.plot.aqua(). No field data.
#
# Run from the root of the goFlux source tree:
#   Rscript website/scripts/aqua_examples.R
# Writes website/images/aqua_example_*.png

suppressMessages(pkgload::load_all(".", quiet = TRUE))
library(ggplot2)
OUT <- "website/images"

# Chamber: 10 L over 0.1 m2, 20 C, 1 atm (as in inst/validation/)
VTOT <- 10; AREA <- 1000; PCH <- 101.325; TCH <- 20; H2O <- 10000

# One trace: 2000 ppb start, linear diffusive rise `slope` (ppb/s), Gaussian
# noise `sigma`, and bubbles as steps (tb = start, s; step = size, ppb) that
# rise over `ramp` s and overshoot by `over`, relaxing with time constant `tau`.
trace <- function(id, slope, bub, L = 300, sigma = 2, ramp = 4, over = 0.3, tau = 12, seed = 1) {
  set.seed(seed)
  t <- seq(0, L, by = 1)
  conc <- 2000 + slope * t + rnorm(length(t), 0, sigma)
  for (j in seq_len(nrow(bub))) {
    b <- bub[j, ]; rise <- t >= b$tb & t < b$tb + ramp; after <- t >= b$tb + ramp
    conc[rise] <- conc[rise] + b$step * (1 + over) * (t[rise] - b$tb) / ramp
    conc[after] <- conc[after] + b$step * (1 + over * exp(-(t[after] - b$tb - ramp) / tau))
  }
  t0 <- as.POSIXct("2024-06-01 12:00:00", tz = "UTC")
  data.frame(UniqueID = id, POSIX.time = t0 + t, start.time = t0, obs.length = L,
             Etime = t, flag = 1, CH4dry_ppb = conc, CH4_prec = 1, H2O_ppm = H2O,
             Vtot = VTOT, Area = AREA, Pcham = PCH, Tcham = TCH)
}

run <- function(d, window) suppressWarnings(suppressMessages(goAquaFlux(
  d, "CH4dry_ppb", Vtot = VTOT, Area = AREA, Pcham = PCH, Tcham = TCH,
  diffusion.window = window)))
plot1 <- function(res, d) suppressMessages(flux.plot.aqua(res, d, "CH4dry_ppb"))[[1]]
save <- function(p, name, w = 8, h = 4.6) ggsave(file.path(OUT, name), p, width = w, height = h, dpi = 150, bg = "white")

FT <- goFlux:::flux.term(VTOT, PCH, AREA, TCH, H2O / 1e6)   # nmol m-2 s-1 per ppb/s
truth <- function(slope, bub, L = 300) c(diffusive = slope * FT, ebullitive = sum(bub$step) / L * FT)

# 1. One bubble half-way through: the diffusive flux is fitted before it
b1 <- data.frame(tb = 150, step = 800)
d1 <- trace("one bubble", slope = 1.5, bub = b1, seed = 11)
r1 <- run(d1, "pre_bubble")
save(plot1(r1, d1), "aqua_example_one_bubble.png")

# 2. A bubble after 20 s: too little bubble-free data before it
b2 <- data.frame(tb = 20, step = 600)
d2 <- trace("early bubble", slope = 1.5, bub = b2, seed = 12)
r2a <- run(d2, "pre_bubble"); r2b <- run(d2, "deebulliated")
save(plot1(r2a, d2), "aqua_example_early_pre_bubble.png")
save(plot1(r2b, d2), "aqua_example_early_deebulliated.png")

# 3. Three bubbles of different sizes, de-ebulliated over the whole trace
b3 <- data.frame(tb = c(60, 140, 230), step = c(300, 1200, 150))
d3 <- trace("three bubbles", slope = 1.5, bub = b3, seed = 13)
r3 <- run(d3, "deebulliated")
save(plot1(r3, d3), "aqua_example_three_bubbles.png")

# 4. No bubbles: nothing detected, one diffusive fit over the whole trace
d4 <- trace("no bubbles", slope = 1.5, bub = data.frame(tb = numeric(0), step = numeric(0)), seed = 14)
r4 <- run(d4, "pre_bubble")
save(plot1(r4, d4), "aqua_example_no_bubbles.png")

# Known vs estimated fluxes (nmol m-2 s-1), printed for the page text
tab <- rbind(
  c(case = "one bubble",                truth(1.5, b1), unlist(r1$flux_summary[1, c("flux_diffusive", "flux_ebullition")])),
  c(case = "early bubble, pre_bubble",  truth(1.5, b2), unlist(r2a$flux_summary[1, c("flux_diffusive", "flux_ebullition")])),
  c(case = "early bubble, deebulliated", truth(1.5, b2), unlist(r2b$flux_summary[1, c("flux_diffusive", "flux_ebullition")])),
  c(case = "three bubbles, deebulliated", truth(1.5, b3), unlist(r3$flux_summary[1, c("flux_diffusive", "flux_ebullition")])),
  c(case = "no bubbles",                truth(1.5, b1[0, ]), unlist(r4$flux_summary[1, c("flux_diffusive", "flux_ebullition")])))
print(tab)
