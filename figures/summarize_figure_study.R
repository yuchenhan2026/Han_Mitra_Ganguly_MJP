# Summarize independently simulated datasets on a common covariate grid.
# Project root: all R code and all generated results live under this directory.
#ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/R code"
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1L) args[1L] else file.path(ROOT, "results", "figure_study")
output_dir <- if (length(args) >= 2L) args[2L] else file.path(ROOT, "results", "figure_summaries")
n_rep <- if (length(args) >= 3L) as.integer(args[3L]) else 20L
stopifnot(length(args) <= 3L, is.finite(n_rep), n_rep >= 2L)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
curves <- list()
error_samples <- list()
samples <- list()
diagnostics <- list()
case_labels <- c("quadratic", "cubic", "quartic")
for (design in c("one_unknown", "two_unknown", "four_state")) {
    sizes <- if (design == "four_state") 100L else c(100L, 500L, 1000L)
    for (n in sizes) for (polynomial in case_labels) {
        ids <- seq_len(n_rep)
        label <- sprintf("%s_%s_n%d_r%03d.rds", design, polynomial, n, ids)
        paths <- file.path(input_dir, label)
        if (!all(file.exists(paths))) stop("Missing figure results: ", paste(label[!file.exists(paths)], collapse = ", "))
        fits <- lapply(paths, readRDS)
        check <- function(f, i) {
            identical(f$replicate_id, i) && f$design == design && f$n == n &&
                f$polynomial == polynomial && f$horizon == 3 &&
                identical(f$grid, seq(-2, 2, length.out = 101L)) &&
                identical(f$curves$Truth, fits[[1]]$curves$Truth) &&
                identical(names(f$curves), names(fits[[1]]$curves)) &&
                all(is.finite(unlist(f$curves)))
        }
        if (!all(mapply(check, fits, ids))) stop("Inconsistent figure replicates.")
        seeds <- vapply(fits, "[[", integer(1), "seed")
        samples[[length(samples) + 1L]] <- data.frame(design, polynomial, n,
                                                       replicate_id = ids, seed = seeds)
        diagnostics[[length(diagnostics) + 1L]] <- do.call(rbind, lapply(fits, function(f) {
            data.frame(design, polynomial, n, replicate_id = f$replicate_id, seed = f$seed,
                       f$diagnostics, row.names = NULL)
        }))
        for (arm in colnames(fits[[1]]$curves$Truth)) for (method in names(fits[[1]]$curves)) {
            x <- fits[[1]]$grid
            estimates <- vapply(fits, function(f) f$curves[[method]][, arm], numeric(length(x)))
            bands <- apply(estimates, 1L, stats::quantile, probs = c(.1, .9), names = FALSE)
            curves[[length(curves) + 1L]] <- data.frame(design, polynomial, n, n_rep, arm, method,
                                                         z = x, mean = rowMeans(estimates),
                                                         q10 = bands[1L, ], q90 = bands[2L, ])
            if (method != "Truth") {
                truth <- fits[[1]]$curves$Truth[, arm]
                error_samples[[length(error_samples) + 1L]] <- data.frame(
                    design, polynomial, n, arm, method, replicate_id = ids, seed = seeds,
                    mse = colMeans((estimates - truth)^2))
            }
        }
    }
}
samples <- do.call(rbind, samples)
if (anyDuplicated(samples$seed)) stop("Repeated simulation seed.")
curves <- do.call(rbind, curves)
error_samples <- do.call(rbind, error_samples)
groups <- split(error_samples, error_samples[c("design", "polynomial", "n", "arm", "method")],
                drop = TRUE)
mse <- do.call(rbind, lapply(groups, function(g) {
    stopifnot(nrow(g) == n_rep)
    data.frame(g[1L, c("design", "polynomial", "n", "arm", "method")],
               n_rep, mean = mean(g$mse), mcse = sd(g$mse) / sqrt(n_rep))
}))
write.csv(curves, file.path(output_dir, "curve_summary.csv"), row.names = FALSE)
write.csv(mse, file.path(output_dir, "mse_summary.csv"), row.names = FALSE)
write.csv(error_samples, file.path(output_dir, "replicate_mse.csv"), row.names = FALSE)
write.csv(samples, file.path(output_dir, "simulation_seeds.csv"), row.names = FALSE)
diagnostics <- do.call(rbind, diagnostics)
write.csv(diagnostics, file.path(output_dir, "fit_diagnostics.csv"), row.names = FALSE)
runtime <- subset(diagnostics, design == "two_unknown" & n %in% c(100L, 500L) & kernel == "Gaussian")
timings <- lapply(split(runtime, runtime[c("n", "polynomial")], drop = TRUE), function(g) {
    stopifnot(nrow(g) == n_rep)
    additional <- g$bayes_additional_seconds
    total <- g$freq_seconds + additional
    data.frame(n = g$n[1L], polynomial = g$polynomial[1L], n_rep,
               mean_freq_seconds = mean(g$freq_seconds),
               mean_bayes_additional_seconds = mean(additional),
               mean_total_bayes_seconds = mean(total))
})
timings <- do.call(rbind, timings)
write.csv(timings, file.path(output_dir, "runtime_summary.csv"), row.names = FALSE)
runtime_rows <- vapply(case_labels, function(case) {
    x <- timings[timings$polynomial == case, ]
    x <- x[match(c(100L, 500L), x$n), ]
    stopifnot(nrow(x) == 2L, all(is.finite(x$mean_total_bayes_seconds)))
    label <- paste0(toupper(substr(case, 1L, 1L)), substring(case, 2L))
    sprintf("%s & %.3f & %.3f & %.3f & %.3f \\\\", label,
            x$mean_freq_seconds[1], x$mean_total_bayes_seconds[1],
            x$mean_freq_seconds[2], x$mean_total_bayes_seconds[2])
}, character(1))
runtime_table <- c(
    "\\begin{table}[htbp]", "\\centering",
    sprintf(paste0("\\caption{Mean fitting time in seconds for the Gaussian frequentist (GF) ",
                   "and Bayesian (GB) methods in Model~1, scenario~(b), ",
                   "over $R=%d$ independent simulated datasets per setting.}"), n_rep),
    "\\label{tab:comp-cost}",
    "\\begin{tabular}{lrrrr}", "\\toprule",
    "& \\multicolumn{2}{c}{$N=100$} & \\multicolumn{2}{c}{$N=500$} \\\\",
    "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
    "Case & GF & GB & GF & GB \\\\", "\\midrule",
    runtime_rows, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(runtime_table, file.path(output_dir, "runtime.tex"))
