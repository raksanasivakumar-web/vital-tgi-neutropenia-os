# 07_figure2_diagnostics.R
# Figure 2: (a) individual tumour-size fits for 9 patients, (b) neutrophil VPC,
# (c) Kaplan-Meier VPC, all from the Monolix ChartsData export of run09_full.
# Base R only (no extra packages). Runs locally; patient-level data stay on your machine.
#
# Usage:
#   Sys.setenv(CHARTS_DIR = "C:/.../run09_full/ChartsData")
#   source("R/07_figure2_diagnostics.R")

cd  <- Sys.getenv("CHARTS_DIR", "path/to/run09_full/ChartsData")
out <- file.path(dirname(dirname(cd)), "fig2_model_diagnostics.png")   # saved next to the run folders, outside the repo
rd  <- function(f) read.csv(file.path(cd, f), stringsAsFactors = FALSE)

# patients shown in panel a (dataset IDs), relabelled A-I in the figure
sel <- c(13, 16, 19, 39, 88, 99, 114, 120, 11)

fits <- rd("IndividualFits/y1_fits.txt")
obs  <- rd("IndividualFits/y1_observations.txt")
pct  <- rd("VisualPredictiveCheck/y2_percentiles.txt")
ancO <- rd("VisualPredictiveCheck/y2_observations.txt")
kmE  <- rd("VisualPredictiveCheck/Death_empiricalCurves.txt")
kmT  <- rd("VisualPredictiveCheck/Death_theoreticalCurves.txt")
kmC  <- rd("VisualPredictiveCheck/Death_censored.txt")

blue <- "#2B6CB0"; orng <- "#B7791F"; grey <- "#6B6B6B"
band <- function(x, lo, hi, col) polygon(c(x, rev(x)), c(lo, rev(hi)), col = col, border = NA)
letter <- function(l, adj = -0.12) mtext(l, side = 3, adj = adj, line = 0.6, font = 2, cex = 1.1)

png(out, width = 7.2, height = 7.6, units = "in", res = 400, pointsize = 9)
layout(rbind(matrix(c(1:9), 3, 3, byrow = TRUE), c(10, 10, 11)),
       heights = c(1, 1, 1, 1.55), widths = c(1, 1, 1))
par(family = "sans", las = 1, tcl = -0.3, mgp = c(2.1, 0.5, 0), bty = "l")

# ---- (a) individual fits ---------------------------------------------------
for (k in seq_along(sel)) {
  id <- sel[k]
  f  <- fits[fits$ID == id, ]; o <- obs[obs$ID == id, ]
  par(mar = c(2.6, 3.4, 1.6, 0.6))
  yl <- range(c(f$indivPredMode, o$y1), na.rm = TRUE); yl <- yl + c(-1, 1) * 0.06 * diff(yl)
  plot(f$time, f$indivPredMode, type = "n", ylim = yl, xlab = "", ylab = "", cex.axis = 0.85)
  lines(f$time, f$indivPredMode, col = blue, lwd = 1.6)
  points(o$time, o$y1, pch = 21, bg = "white", col = "black", cex = 0.9)
  mtext(paste("Patient", LETTERS[k]), side = 3, line = 0.2, adj = 0, cex = 0.85)
  if (k == 1) letter("a")
  if (k %in% c(1, 4, 7)) mtext("SLD (mm)", side = 2, line = 2.3, las = 0, cex = 0.8)
  if (k %in% 7:9) mtext("Time (days)", side = 1, line = 1.7, cex = 0.8)
  if (k == 3) legend("topright", c("Observed", "Individual fit"),
                     pch = c(21, NA), lty = c(NA, 1), col = c("black", blue),
                     pt.bg = "white", lwd = c(NA, 1.6), bty = "n", cex = 0.75)
}

# ---- (b) neutrophil VPC ------------------------------------------------------
par(mar = c(3.6, 4.0, 2.2, 1))
p <- pct[order(pct$bins_middles), ]
yl <- c(0.1, 30)
plot(p$bins_middles, p$empirical_median, type = "n", log = "y", ylim = yl,
     xlab = "Time since first docetaxel dose (days)", ylab = expression("ANC ("*10^9*"/L)"))
points(ancO$time, pmin(pmax(ancO$y2, yl[1]), yl[2]), pch = 16, cex = 0.25, col = "#00000022")
band(p$bins_middles, p$theoretical_lower_piLower,  p$theoretical_lower_piUpper,  "#B7791F40")
band(p$bins_middles, p$theoretical_median_piLower, p$theoretical_median_piUpper, "#2B6CB040")
band(p$bins_middles, p$theoretical_upper_piLower,  p$theoretical_upper_piUpper,  "#B7791F40")
lines(p$bins_middles, p$empirical_median, lwd = 1.6, col = blue)
lines(p$bins_middles, p$empirical_lower,  lwd = 1.2, col = orng, lty = 1)
lines(p$bins_middles, p$empirical_upper,  lwd = 1.2, col = orng, lty = 1)
legend("bottomright", c("Observed median", "Observed 10th / 90th percentiles",
                        "90% PI of simulated median", "90% PI of simulated 10th / 90th"),
       lty = c(1, 1, NA, NA), lwd = c(1.6, 1.2, NA, NA), col = c(blue, orng, NA, NA),
       fill = c(NA, NA, "#2B6CB040", "#B7791F40"), border = NA, bty = "n", cex = 0.75)
mtext("Neutrophils: median captured; deepest nadirs and late decline under-predicted", side = 3, line = 0.4, adj = 0, cex = 0.85)
letter("b", adj = -0.07)

# ---- (c) Kaplan-Meier VPC ------------------------------------------------------
par(mar = c(3.6, 4.0, 2.2, 0.8))
t <- kmT[order(kmT$time), ]; e <- kmE[order(kmE$time), ]
plot(t$time, t$survivalFunction_median, type = "n", ylim = c(0, 1),
     xlab = "Time since first docetaxel dose (days)", ylab = "Survival probability")
band(t$time, t$survivalFunction_p5, t$survivalFunction_p95, "#2B6CB040")
lines(t$time, t$survivalFunction_median, col = blue, lty = 2)
lines(e$time, e$survivalFunction, type = "s", lwd = 1.6, col = "black")
if (nrow(kmC)) segments(kmC$time, kmC$values - 0.012, kmC$time, kmC$values + 0.012, col = grey, lwd = 0.5)
legend("topright", c("Kaplan-Meier (observed)", "Censored", "Model median", "90% PI"),
       lty = c(1, 1, 2, NA), lwd = c(1.6, 0.5, 1, NA), col = c("black", grey, blue, NA),
       fill = c(NA, NA, NA, "#2B6CB040"), border = NA, bty = "n", cex = 0.75)
mtext("Overall survival", side = 3, line = 0.4, adj = 0, cex = 0.85)
letter("c")

dev.off()
cat("Saved:", out, "\n")
