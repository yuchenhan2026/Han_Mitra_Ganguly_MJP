# Draw Figure 8 using the age curves from the same fits as the case-study table.
# Project root: all R code and all generated results live under this directory.
#ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/R code"
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1L) args[1L] else file.path(ROOT, "results", "clinical", "clinical_log_rates.csv")
output_dir <- if (length(args) >= 2L) args[2L] else file.path(ROOT, "results", "figures")
stopifnot(length(args) <= 2L)
curves <- read.csv(input, stringsAsFactors = FALSE)
stopifnot(all(c("age", "arm", "method", "log_rate") %in% names(curves)),
          setequal(curves$arm, c("12", "13")), setequal(curves$method, c("GF", "MF", "MS")),
          !anyDuplicated(curves[c("age", "arm", "method")]),
          all(is.finite(curves$age)), all(is.finite(curves$log_rate)))
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
methods <- c("GF", "MF", "MS")
colors <- c(GF = "#175BA2", MF = "#8F5B2B", MS = "#347550")
line_types <- c(GF = "solid", MF = "dotdash", MS = "longdash")
labels <- c(GF = "Gaussian RKHS", MF = "Matérn RKHS", MS = "Cox")
y_range <- range(curves$log_rate)
y_range <- y_range + c(-1, 1) * .05 * diff(y_range)
filename <- file.path(output_dir, "figure8.pdf")
if (capabilities("cairo")) {
    grDevices::cairo_pdf(filename, width = 7.05, height = 3.08, family = "sans")
} else {
    grDevices::pdf(filename, width = 7.05, height = 3.08, useDingbats = FALSE)
}
layout(matrix(c(1, 2, 3, 3), 2L, byrow = TRUE), heights = c(2.65, .43))
par(mar = c(2.6, 3.1, 1.85, .7), mgp = c(1.8, .45, 0), tcl = -.2,
    las = 1, cex.axis = .79, cex.lab = .85, bty = "l", xaxs = "i")
for (arm in c("12", "13")) {
    plot(NA_real_, xlim = range(curves$age), ylim = y_range, axes = FALSE,
         xlab = "Age (years)", ylab = "Log rate (per year)")
    abline(h = pretty(y_range, 5L), col = "#ECECEC", lwd = .6)
    for (m in methods) {
        d <- curves[curves$arm == arm & curves$method == m, ]
        d <- d[order(d$age), ]
        lines(d$age, d$log_rate, col = colors[m], lty = line_types[m], lwd = 1.8)
    }
    axis(1)
    axis(2)
    box(bty = "l")
    mtext(if (arm == "12") "(a)  Relapse" else "(b)  Death without relapse",
          side = 3, line = .45, adj = 0, cex = .92, font = 2)
}
par(mar = rep(0, 4))
plot.new()
legend("center", legend = labels, lty = line_types, col = colors, lwd = 1.8,
       bty = "n", horiz = TRUE, text.width = NA, x.intersp = .85, cex = .84)
invisible(dev.off())
