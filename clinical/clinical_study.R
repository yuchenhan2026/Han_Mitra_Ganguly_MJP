# Run from any directory with Rscript clinical/clinical_study.R [output_dir] [follic.RData].
# Project root: all R code and all generated results live under this directory.
#ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/R code"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Supply an optional output directory and optional cohort file.")
out <- if (length(args)) args[1L] else file.path(ROOT, "results", "clinical")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source(file.path(ROOT, "R", "kernel_fits.R"))
source(file.path(ROOT, "R", "probability_helpers.R"))

load_cohort <- function(path = NULL) {
  env <- new.env(parent = emptyenv())
  if (!is.null(path)) {
    if (grepl("\\.csv$", path, ignore.case = TRUE)) return(read.csv(path))
    load(path, envir = env)
  } else if (requireNamespace("cmprskcoxmsm", quietly = TRUE)) {
    utils::data("follic", package = "cmprskcoxmsm", envir = env)
  } else {
    # Fetch the cited CRAN cohort without installing the modeling dependencies
    # of cmprskcoxmsm. Pin the release and check the archive before extraction.
    urls <- paste0("https://cloud.r-project.org/src/contrib/",
                   c("", "Archive/cmprskcoxmsm/"), "cmprskcoxmsm_0.2.1.tar.gz")
    tmp <- tempfile("follic-")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    archive <- file.path(tmp, "package.tar.gz")
    for (url in urls) {
      rc <- try(utils::download.file(url, archive, mode = "wb", quiet = TRUE), silent = TRUE)
      if (identical(rc, 0L) && unname(tools::md5sum(archive)) ==
          "9bd10a7b9061e763376a4b46863dbb84") break
    }
    if (!file.exists(archive) || unname(tools::md5sum(archive)) !=
        "9bd10a7b9061e763376a4b46863dbb84") {
      stop("Could not verify the CRAN archive. Supply the follic.RData or CSV as the second argument.")
    }
    entry <- "cmprskcoxmsm/data/follic.RData"
    utils::untar(archive, files = entry, exdir = tmp)
    load(file.path(tmp, entry), envir = env)
  }
  get("follic", envir = env, inherits = FALSE)
}

cohort <- load_cohort(if (length(args) == 2L) args[2L] else NULL)
stopifnot(nrow(cohort) == 541L, !anyNA(cohort[c("age", "time", "status")]),
          all(cohort$time > 0), all(cohort$status %in% 0:2),
          all(tabulate(cohort$status + 1L, 3L) == c(193L, 272L, 76L)))
age_mean <- mean(cohort$age)
age_sd <- sd(cohort$age)
standardize <- function(age) (age - age_mean) / age_sd
dm <- data.frame(Zs = standardize(cohort$age), tt = cohort$time, s2 = cohort$status + 1L)
subgroup <- cohort$age > 55 & cohort$age < 70
stopifnot(sum(subgroup) == 219L,
          all(tabulate(cohort$status[subgroup] + 1L, 3L) == c(67L, 117L, 35L)))
grid <- data.frame(z = dm$Zs[subgroup], weight = rep(1 / sum(subgroup), sum(subgroup)))
ages <- seq(min(cohort$age), max(cohort$age), length.out = 201L)
plot_z <- standardize(ages)

# Reverse Kaplan--Meier estimates the subgroup's censoring-time distribution.
# A failure occurring at the censoring time is observed, so remove failures
# tied at t before calculating the censoring hazard at t. At the last time
# in the study subgroup the remaining patient was censored. Thus the observed
# censoring times account for all estimated mass without extrapolating a tail.
censoring_distribution <- function(time, status) {
  times <- sort(unique(time))
  index <- match(time, times)
  exits <- tabulate(index, length(times))
  failures <- tabulate(index[status != 0L], length(times))
  censored <- exits - failures
  risk_after_failures <- rev(cumsum(rev(exits))) - failures
  use <- censored > 0L
  if (!any(use)) stop("No censoring times observed in the age subgroup.")
  hazard <- censored[use] / risk_after_failures[use]
  prior_survival <- c(1, head(cumprod(1 - hazard), -1L))
  mass <- prior_survival * hazard
  if (abs(sum(mass) - 1) > 1e-10) {
    stop("The estimated censoring distribution leaves mass beyond observed follow-up.")
  }
  data.frame(time = times[use], mass = mass)
}

# Average the fitted state vector at C over the same follow-up distribution
# for each method. Its first entry is the probability of censoring before
# either event. The other two entries correspond to observed causes of failure.
average_over_followup <- function(censoring, predict_at_time) {
  probabilities <- vapply(censoring$time, predict_at_time, numeric(3L))
  drop(probabilities %*% censoring$mass)
}

sub <- cohort[subgroup, ]
observed <- tabulate(sub$status + 1L, 3L) / nrow(sub)
censoring <- censoring_distribution(sub$time, sub$status)

exposure <- cbind("12" = dm$tt, "13" = dm$tt)
events <- cbind("12" = as.integer(dm$s2 == 2L), "13" = as.integer(dm$s2 == 3L))
state <- c("Censored", "Relapse", "Death without relapse")
predictions <- data.frame(state, p_emp = observed)
curves <- list()
as_curve <- function(eta, method) {
  stopifnot(nrow(eta) == length(ages), ncol(eta) == 2L, all(is.finite(eta)))
  data.frame(age = rep(ages, 2L), arm = rep(c("12", "13"), each = length(ages)),
             method = method, log_rate = as.vector(eta))
}
for (method in c("GF", "MF")) {
  kernel <- if (method == "GF") "Gaussian" else "Matern"
  design <- make_kernel_design(dm$Zs, kernel, bandwidths = 1)
  beta <- fit_frequentist_arms(design, exposure, events, lambda = 0.1)
  eta <- kernel_prediction(design, grid$z, beta)
  predictions[[method]] <- average_over_followup(censoring, function(t) {
    colMeans(state_prob3(eta[, 1L], eta[, 2L], t))
  })
  curves[[method]] <- as_curve(kernel_prediction(design, plot_z, beta), method)
}

set.seed(701005L)
trees <- fit_imputed_trees(dm)
predictions$MR <- average_over_followup(censoring, function(t) mr_marginal(trees, grid, t))
causes <- fit_cox_causes(dm, horizon = Inf)
predictions$MS <- average_over_followup(censoring, function(t) {
  # The Cox regressions are fitted once. Give the fixed-time predictor only
  # the jumps that have occurred up to and including this censoring time.
  fits_at_time <- lapply(causes, function(fit) {
    h <- fit$hazard
    keep <- h$time <= t
    fit$hazard <- list(time = h$time[keep], jump = h$jump[keep])
    fit
  })
  cox_marginal(dm, grid, t, fits = fits_at_time)
})

# Figure 8 shows a Cox cumulative hazard per year over the first five years.
figure_horizon <- 5
average_rate <- vapply(causes, function(x) {
  by_figure_horizon <- x$hazard$time <= figure_horizon
  log(sum(x$hazard$jump[by_figure_horizon]) / figure_horizon) + x$slope * plot_z
}, numeric(length(plot_z)))
curves$MS <- as_curve(average_rate, "MS")
methods <- c("GF", "MR", "MF", "MS")
predictions <- predictions[c("state", "p_emp", methods)]
check_prob3(t(as.matrix(predictions[-1L])), "clinical table")
write.csv(predictions, file.path(out, "clinical_probabilities.csv"), row.names = FALSE)
absolute_difference <- abs(sweep(as.matrix(predictions[methods]), 1L, observed, "-"))
agreement <- data.frame(method = methods, censored = absolute_difference[1L, ],
                        relapse = absolute_difference[2L, ], death = absolute_difference[3L, ],
                        mean_absolute_discrepancy = colMeans(absolute_difference))
write.csv(agreement, file.path(out, "clinical_agreement.csv"), row.names = FALSE)
write.csv(censoring, file.path(out, "clinical_censoring.csv"), row.names = FALSE)
write.csv(do.call(rbind, curves), file.path(out, "clinical_log_rates.csv"), row.names = FALSE)
write.csv(data.frame(n = nrow(dm), subgroup_n = sum(subgroup), age_mean, age_sd,
                     censoring_time_count = nrow(censoring), last_censoring_years = max(censoring$time),
                     cox_figure_horizon_years = figure_horizon,
                     age_lower_exclusive = 55, age_upper_exclusive = 70,
                     tree_seed = 701005L),
          file.path(out, "clinical_design.csv"), row.names = FALSE)
rows <- vapply(seq_len(nrow(predictions)), function(i) {
  paste0(predictions$state[i], " & ",
         paste(sprintf("%.3f", unlist(predictions[i, -1L])), collapse = " & "), " \\\\")
}, character(1L))
writeLines(c("\\begin{table}[htbp]", "\\centering",
   "\\caption{Distribution of recorded outcomes at last follow-up for the 219 patients aged strictly between 55 and 70 years in the follicular lymphoma study. The column $p_{\\mathrm{emp}}$ gives the observed proportions. The fitted columns give the Gaussian RKHS, MSRIST, Mat\\'ern RKHS, and cause-specific Cox estimates, respectively.}",
   "\\label{folli_tab}", "\\begin{tabular}{lrrrrr}", "\\toprule",
   "Outcome & $p_{\\mathrm{emp}}$ & $p_{\\hat{\\beta}_G}$ & $p_{\\hat{\\beta}_{MR}}$ & $p_{\\hat{\\beta}_M}$ & $p_{\\hat{\\beta}_{MS}}$ \\\\", "\\midrule", rows,
   "\\bottomrule", "\\end{tabular}", "\\end{table}"),
   file.path(out, "clinical_table.tex"))
