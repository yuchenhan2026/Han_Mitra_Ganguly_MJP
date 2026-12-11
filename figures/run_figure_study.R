# Run from any directory using Rscript figures/run_figure_study.R.
# Optional arguments are the output directory, the number of workers, and
# the number of replicates per design. The manuscript uses 20 replicates.
# Project root: all R code and all generated results live under this directory.
#ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/R code"
args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args) >= 1L) args[1L] else file.path(ROOT, "results", "figure_study")
workers <- if (length(args) >= 2L) as.integer(args[2L]) else 1L
n_rep <- if (length(args) >= 3L) as.integer(args[3L]) else 20L
stopifnot(length(args) <= 3L, is.finite(workers), workers >= 1L,
          is.finite(n_rep), n_rep >= 1L, n_rep <= 999L)
source(Sys.getenv("MJP_FIT_SOURCE", file.path(ROOT, "R", "kernel_fits.R")))
if (!requireNamespace("survival", quietly = TRUE)) stop("The survival package is required.")

grid <- seq(-2, 2, length.out = 101L)
horizon <- 3
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

true_log_rate <- function(z, polynomial) {
    switch(polynomial,
           quadratic = 1.5 + 0.01 * z - 2 * z^2,
           cubic = -2 + 0.1 * z - 0.05 * z^2 + z^3,
           quartic = 2 + 0.02 * z - 4 * z^2 + 0.5 * z^4,
           stop("Unknown polynomial"))
}

simulate_tree <- function(n, design, polynomial) {
    z <- round(rnorm(n), 3)
    rho12 <- true_log_rate(z, polynomial)
    rho13 <- if (design == "one_unknown") 0.07 + 0.6 * z else rho12
    top <- pmax(rho12, rho13)
    log_total <- top + log(exp(rho12 - top) + exp(rho13 - top))
    first_wait <- rexp(n) * exp(-log_total)
    first_type <- ifelse(runif(n) <= plogis(rho12 - rho13), 2L, 3L)
    first_observed <- first_wait <= horizon
    time1 <- pmin(first_wait, horizon)
    event12 <- as.integer(first_observed & first_type == 2L)
    event13 <- as.integer(first_observed & first_type == 3L)
    exposure <- cbind("12" = time1, "13" = time1)
    event <- cbind("12" = event12, "13" = event13)
    if (design == "four_state") {
        time_at_2 <- ifelse(event12 == 1L, horizon - time1, 0)
        second_wait <- rexp(n) * exp(-rho12)
        exposure <- cbind(exposure, "24" = pmin(time_at_2, second_wait))
        event <- cbind(event, "24" = as.integer(event12 == 1L & second_wait <= time_at_2))
    }
    list(z = z, exposure = exposure, event = event)
}

# Report the average cause-specific hazard over [0,C] from the Cox fit.
# Its log is comparable to the time-homogeneous log rate in the simulation.
cox_log_rate <- function(z, time, event) {
    if (sum(event) == 0) stop("A cause-specific Cox baseline has no observed events.")
    model <- survival::coxph(survival::Surv(time, event) ~ z, ties = "breslow",
                             control = survival::coxph.control(timefix = FALSE))
    cumulative <- survival::basehaz(model, centered = FALSE)
    level <- tail(cumulative$hazard[cumulative$time <= horizon], 1L)
    if (length(level) != 1L || !is.finite(level) || level <= 0) {
        stop("The estimated cumulative baseline hazard is not positive.")
    }
    as.numeric(log(level / horizon) + coef(model)[["z"]] * grid)
}

figure_replicate <- function(n, design, polynomial, replicate_id) {
    design_number <- match(design, c("one_unknown", "two_unknown", "four_state"))
    polynomial_number <- match(polynomial, c("quadratic", "cubic", "quartic"))
    sample_number <- match(n, c(100L, 500L, 1000L))
    seed <- 6000000L + 100000L * design_number + 10000L * polynomial_number +
            1000L * sample_number + replicate_id
    set.seed(seed)
    d <- simulate_tree(n, design, polynomial)
    fit_arms <- if (design == "one_unknown") "12" else colnames(d$event)
    grid_truth <- true_log_rate(grid, polynomial)
    truth <- matrix(grid_truth, nrow = length(grid), ncol = ncol(d$event),
                    dimnames = list(NULL, colnames(d$event)))
    if (design == "one_unknown") truth[, "13"] <- 0.07 + 0.6 * grid
    predictions <- list(Truth = truth)
    diagnostic_rows <- list()
    kernel_names <- if (design == "one_unknown" && polynomial == "quadratic" && n == 500L) {
        c("Gaussian", "Matern")
    } else "Gaussian"
    for (kernel in kernel_names) {
        fit_seed <- seed + if (kernel == "Gaussian") 10000000L else 20000000L
        at_start <- proc.time()[["elapsed"]]
        kd <- make_kernel_design(d$z, kernel)
        arms_time <- d$exposure[, fit_arms, drop = FALSE]
        arms_events <- d$event[, fit_arms, drop = FALSE]
        frequentist <- fit_frequentist_arms(kd, arms_time, arms_events)
        after_freq <- proc.time()[["elapsed"]]
        fitted <- fit_kernel_arms(kd, arms_time, arms_events, seed = fit_seed,
                                  frequentist = frequentist)
        after_bayes <- proc.time()[["elapsed"]]
        diagnostic_rows[[kernel]] <- data.frame(
            kernel, fit_seed, freq_seconds = after_freq - at_start,
            bayes_additional_seconds = after_bayes - after_freq,
            freq_score = max(fitted$diagnostics$frequentist_relative_score),
            bayes_score = max(fitted$diagnostics$bayes_relative_score))
        for (method in c("freq", "bayes")) {
            value <- matrix(NA_real_, nrow = length(grid), ncol = ncol(truth),
                            dimnames = dimnames(truth))
            value[, fit_arms] <- kernel_prediction(kd, grid, fitted[[method]])
            if (design == "one_unknown") value[, "13"] <- truth[, "13"]
            label <- paste0(if (kernel == "Gaussian") "G" else "M",
                            if (method == "freq") "F" else "B")
            predictions[[label]] <- value
        }
    }
    if (design != "four_state") {
        predictions$Cox <- vapply(colnames(d$event), function(arm) {
            cox_log_rate(d$z, d$exposure[, arm], d$event[, arm])
        }, numeric(length(grid)))
    }
    if (!all(is.finite(unlist(predictions)))) stop("Non-finite figure prediction.")
    list(seed = seed, replicate_id = replicate_id, n = n, design = design,
         polynomial = polynomial, horizon = horizon, grid = grid, curves = predictions,
         diagnostics = do.call(rbind, diagnostic_rows))
}

designs <- expand.grid(design = c("one_unknown", "two_unknown", "four_state"),
                       polynomial = c("quadratic", "cubic", "quartic"),
                       n = c(100L, 500L, 1000L), stringsAsFactors = FALSE)
designs <- designs[designs$design != "four_state" | designs$n == 100L, , drop = FALSE]
jobs <- merge(designs, data.frame(replicate_id = seq_len(n_rep)), by = NULL)
run_job <- function(i) {
    job <- jobs[i, ]
    label <- sprintf("%s_%s_n%d_r%03d", job$design, job$polynomial, job$n, job$replicate_id)
    path <- file.path(output_dir, paste0(label, ".rds"))
    if (!file.exists(path)) {
        fit <- figure_replicate(job$n, job$design, job$polynomial, job$replicate_id)
        temp <- tempfile(tmpdir = output_dir)
        saveRDS(fit, temp)
        if (!file.rename(temp, path)) stop("Cannot save ", path)
    }
    label
}
if (workers > 1L && .Platform$OS.type != "windows") {
    results <- parallel::mclapply(seq_len(nrow(jobs)), run_job, mc.cores = workers,
                                  mc.preschedule = FALSE, mc.set.seed = FALSE)
    failures <- vapply(results, function(x) !is.character(x) || inherits(x, "try-error"), logical(1))
    if (any(failures)) stop("Figure replicate failures: ", paste(results[failures], collapse = "\n"))
} else {
    results <- lapply(seq_len(nrow(jobs)), run_job)
}
message(length(results), " figure replicates in ", output_dir)
