# Draw Figures 2-7 from the CSV files produced by summarize_figure_study.R.
# Project root: all R code and all generated results live under this directory.
#ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/R code"
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1L) args[1L] else file.path(ROOT, "results", "figure_summaries")
output_dir <- if (length(args) >= 2L) args[2L] else file.path(ROOT, "results", "figures")
stopifnot(length(args) <= 2L)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
curves <- read.csv(file.path(input_dir, "curve_summary.csv"), stringsAsFactors = FALSE)
mse <- read.csv(file.path(input_dir, "mse_summary.csv"), stringsAsFactors = FALSE)
polynomials <- c("quadratic", "cubic", "quartic")
sizes <- c(100L, 500L, 1000L)
colors <- c(Truth = "#171717", GF = "#C03535", GB = "#175BA2",
            MF = "#79519A", MB = "#8F5B2B", Cox = "#347550")
styles <- c(Truth = "dotted", GF = "dashed", GB = "solid",
            MF = "dotdash", MB = "twodash", Cox = "longdash")
shade <- "#FAD9A2"
case_title <- function(polynomial) {
    paste0(toupper(substr(polynomial, 1, 1)), substring(polynomial, 2))
}
arm_title <- function(arm) paste(substr(arm, 1, 1), "to", substr(arm, 2, 2))

open_figure <- function(number, rows, cols, panel_height, legend_height = 0.34) {
    width <- if (cols == 1L) 5.8 else 7.05
    filename <- file.path(output_dir, paste0("figure", number, ".pdf"))
    height <- rows * panel_height + legend_height
    if (capabilities("cairo")) {
        grDevices::cairo_pdf(filename, width = width, height = height, family = "sans")
    } else {
        grDevices::pdf(filename, width = width, height = height, useDingbats = FALSE)
    }
    slots <- matrix(seq_len(rows * cols), rows, cols, byrow = TRUE)
    layout(rbind(slots, rep(rows * cols + 1L, cols)),
           heights = c(rep(panel_height, rows), legend_height))
    par(mar = c(2.4, 2.95, 1.75, .6), mgp = c(1.7, .4, 0), tcl = -.2,
        las = 1, cex.axis = .79, cex.lab = .85, bty = "l", xaxs = "i")
}

curve_range <- function(d, methods, band) {
    z <- range(d$mean[d$method %in% methods], d$q10[d$method == band],
               d$q90[d$method == band])
    z + c(-1, 1) * max(diff(z) * .045, .02)
}
curve_panel <- function(d, methods, band, title, ylims, ylab = "Log rate") {
    if (!all(c(methods, band) %in% d$method)) stop("Missing curve in panel ", title)
    plot(NA_real_, xlim = range(d$z), ylim = ylims, xlab = "z", ylab = ylab,
         axes = FALSE)
    abline(h = pretty(ylims, n = 4L), col = "#ECECEC", lwd = .6)
    bg <- d[d$method == band, ]
    bg <- bg[order(bg$z), ]
    polygon(c(bg$z, rev(bg$z)), c(bg$q10, rev(bg$q90)), col = shade, border = NA)
    for (m in c(setdiff(methods, "Truth"), intersect(methods, "Truth"))) {
        s <- d[d$method == m, ]
        s <- s[order(s$z), ]
        lines(s$z, s$mean, col = colors[m], lty = styles[m], lwd = if (m == "Truth") 1.7 else 1.5)
    }
    axis(1, at = -2:2)
    axis(2, at = pretty(ylims, 4L))
    box(bty = "l")
    mtext(title, side = 3, line = .4, adj = 0, cex = .89, font = 2)
}

legend_panel <- function(methods, band_label = NULL) {
    par(mar = c(0, 0, 0, 0))
    plot.new()
    labels <- c(if ("Truth" %in% methods) "Truth", setdiff(methods, "Truth"), band_label)
    if (!identical(labels[1L], if (methods[1L] == "Truth") "Truth" else methods[1L])) {
        stop("Unexpected legend order")
    }
    cols <- unname(colors[methods])
    lt <- unname(styles[methods])
    if (!is.null(band_label)) {
        cols <- c(cols, shade)
        lt <- c(lt, "blank")
    }
    legend("center", legend = labels, col = cols, lty = lt, lwd = 1.8,
           pch = c(rep(NA_integer_, length(methods)), if (!is.null(band_label)) 15L),
           pt.cex = 1.45, bty = "n", horiz = TRUE, text.width = NA,
           x.intersp = .8, seg.len = 2, cex = .83)
}

methods_all <- c("Truth", "GF", "GB", "MF", "MB", "Cox")
methods_gaussian <- c("Truth", "GF", "GB", "Cox")
open_figure(2L, 1L, 2L, 2.72, .42)
for (arm in c("12", "13")) {
    d <- subset(curves, design == "one_unknown" & polynomial == "quadratic" & n == 500L)
    d <- d[d$arm == arm, ]
    if (arm == "12") {
        curve_panel(d, methods_all, "GB", "(a)  1 to 2: quadratic log rate",
                    curve_range(d, methods_all, "GB"))
    } else {
        curve_panel(d, c("Truth", "Cox"), "Cox", "(b)  1 to 3: known linear log rate",
                    curve_range(d, c("Truth", "Cox"), "Cox"))
    }
}
legend_panel(methods_all, "10th-90th percentiles")
invisible(dev.off())

open_figure(3L, 3L, 3L, 1.92)
for (case in polynomials) {
    row <- curves[curves$design == "one_unknown" & curves$arm == "12" & curves$polynomial == case, ]
    lim <- curve_range(row, methods_gaussian, "GB")
    for (n in sizes) {
        curve_panel(row[row$n == n, ], methods_gaussian, "GB",
                    paste0(case_title(case), ", N = ", n), lim)
    }
}
legend_panel(methods_gaussian, "GB 10th-90th percentiles")
invisible(dev.off())

mse_panel <- function(d, title, ylim) {
    plot(NA_real_, xlim = c(55, 1050), ylim = ylim, xlab = "N", ylab = "Mean MSE", axes = FALSE)
    abline(h = pretty(ylim, 4L), col = "#ECECEC", lwd = .6)
    for (m in c("GF", "GB")) {
        s <- d[d$method == m, ]
        s <- s[order(s$n), ]
        stopifnot(identical(as.integer(s$n), sizes))
        lower <- s$mean - s$mcse
        upper <- s$mean + s$mcse
        segments(s$n, lower, s$n, upper, col = colors[m])
        segments(s$n - 9, lower, s$n + 9, lower, col = colors[m])
        segments(s$n - 9, upper, s$n + 9, upper, col = colors[m])
        lines(s$n, s$mean, col = colors[m], lty = styles[m], lwd = 1.6)
        points(s$n, s$mean, pch = if (m == "GF") 1L else 16L, cex = .8, col = colors[m])
    }
    axis(1, at = sizes)
    axis(2, at = pretty(ylim, 4L))
    box(bty = "l")
    mtext(title, side = 3, line = .4, adj = 0, cex = .89, font = 2)
}
draw_mse <- function(number, design_name, arms) {
    open_figure(number, 3L, length(arms), if (length(arms) == 1L) 1.85 else 2.02)
    for (case in polynomials) {
        d <- mse[mse$design == design_name & mse$polynomial == case & mse$arm %in% arms &
                 mse$method %in% c("GF", "GB"), ]
        ylims <- c(0, max(d$mean + d$mcse) * 1.07)
        for (arm in arms) {
            mse_panel(d[d$arm == arm, ], paste0(case_title(case), ", ", arm_title(arm)), ylims)
        }
    }
    legend_panel(c("GF", "GB"))
    invisible(dev.off())
}
draw_mse(4L, "one_unknown", "12")

open_figure(5L, 3L, 2L, 2.0)
for (case in polynomials) {
    row <- curves[curves$design == "two_unknown" & curves$n == 500L & curves$polynomial == case, ]
    lim <- curve_range(row, methods_gaussian, "GB")
    for (arm in c("12", "13")) {
        curve_panel(row[row$arm == arm, ], methods_gaussian, "GB",
                    paste0(case_title(case), ", ", arm_title(arm)), lim)
    }
}
legend_panel(methods_gaussian, "GB 10th-90th percentiles")
invisible(dev.off())

draw_mse(6L, "two_unknown", c("12", "13"))
open_figure(7L, 3L, 3L, 1.95)
for (case in polynomials) {
    row <- curves[curves$design == "four_state" & curves$n == 100L & curves$polynomial == case, ]
    methods <- c("Truth", "GF", "GB")
    lim <- curve_range(row, methods, "GB")
    for (arm in c("12", "13", "24")) {
        curve_panel(row[row$arm == arm, ], methods, "GB",
                    paste0(case_title(case), ", ", arm_title(arm)), lim)
    }
}
legend_panel(c("Truth", "GF", "GB"), "GB 10th-90th percentiles")
invisible(dev.off())
