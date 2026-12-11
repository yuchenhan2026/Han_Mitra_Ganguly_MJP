# Rscript fit_probability.R [OUT [WORKERS [N [REPLICATES]]]]
# The optional final argument is a comma-separated subset of replicate
# numbers (1..44) for checkpointed or distributed execution.
# Project root: all R code and all generated results live under this directory.
#ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/R code"
source(file.path(ROOT, "R", "kernel_fits.R"))
source(file.path(ROOT, "R", "simulation_data.R"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 4L)
  stop("Usage: Rscript fit_probability.R [OUT [WORKERS [N [REPLICATES]]]]")
output_dir <- if (length(args) >= 1L) args[1L] else file.path(ROOT, "results", "fits")
workers <- if (length(args) >= 2L) as.integer(args[2L]) else 1L
sizes <- if (length(args) >= 3L) as.integer(args[3L]) else c(100L, 500L)
replicates <- if (length(args) == 4L)
  as.integer(strsplit(args[4L], ",", fixed = TRUE)[[1L]]) else seq_len(44L)
stopifnot(all(sizes %in% c(100L, 500L)), all(replicates %in% 1:44),
          !anyDuplicated(replicates), workers >= 1L)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
protocol_version <- "cubic-hybrid-v1"
method_names <- c("GF", "GB", "MF", "MB")
write_rds_atomic <- function(object, path) {
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(object, tmp)
  if (!file.rename(tmp, path)) stop("Could not commit file ", path)
}
for (n in sizes) {
  sample_dir <- file.path(output_dir, paste0("N", n))
  rep_dir <- file.path(sample_dir, "replicates")
  data_dir <- file.path(sample_dir, "data")
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
  run_one <- function(r) {
    seed <- 1000L*n + r
    filename <- sprintf("%03d.rds", r)
    path <- file.path(rep_dir, filename)
    data_path <- file.path(data_dir, filename)
    dm <- simulate_probability_data(n, seed)
    keyed_data <- list(id = as.character(seed), data = dm)
    if (file.exists(data_path)) {
      stopifnot(identical(readRDS(data_path), keyed_data))
    } else write_rds_atomic(keyed_data, data_path)
    if (file.exists(path)) {
      existing <- readRDS(path)
      stopifnot(identical(existing$protocol, protocol_version),
                identical(existing$id, as.character(seed)), existing$N == n,
                identical(existing$data, dm))
      return(TRUE)
    }
    exposure <- cbind(arm12 = dm$tt, arm13 = dm$tt)
    events <- cbind(arm12 = as.integer(dm$s2 == 2L), arm13 = as.integer(dm$s2 == 3L))
    timings <- matrix(NA_real_, nrow = 2L, ncol = 2L,
                      dimnames = list(c("Gaussian", "Matern"), c("frequentist", "hybrid")))
    diagnostics <- list()
    beta <- matrix(NA_real_, 4L, 2L*n, dimnames = list(method_names, NULL))
    curves <- array(NA_real_, c(n, 2L, 4L), dimnames = list(NULL, c("12","13"), method_names))
    for (k in seq_along(c("Gaussian", "Matern"))) {
      kernel <- c("Gaussian", "Matern")[k]
      elapsed <- proc.time()[["elapsed"]]
      design <- make_kernel_design(dm$Zs, kernel)
      frequentist <- fit_frequentist_arms(design, exposure, events)
      timings[k, "frequentist"] <- proc.time()[["elapsed"]] - elapsed
      elapsed <- proc.time()[["elapsed"]]
      fit <- fit_kernel_arms(design, exposure, events, seed = seed + k*1000000L,
                             frequentist = frequentist)
      timings[k, "hybrid"] <- proc.time()[["elapsed"]] - elapsed
      rows <- 2L*(k-1L) + 1:2
      beta[rows, ] <- rbind(as.vector(fit$freq), as.vector(fit$bayes))
      curves[, , rows[1L]] <- kernel_prediction(design, dm$Zs, fit$freq)
      curves[, , rows[2L]] <- kernel_prediction(design, dm$Zs, fit$bayes)
      diagnostics[[kernel]] <- fit$diagnostics
    }
    item <- list(protocol = protocol_version, id = as.character(seed), seed = seed,
                 N = n, scenario = "cubic", data = dm, beta = beta, curves = curves,
                 prior = hybrid_prior(), lambda = .1, timings = timings, diagnostics = diagnostics)
    write_rds_atomic(item, path)
    cat("Completed dataset", seed, "in", round(sum(timings), 2), "s\n")
    TRUE
  }
  if (workers > 1L && .Platform$OS.type != "windows") {
    outcomes <- parallel::mclapply(replicates, run_one, mc.cores = min(workers, length(replicates)),
                                   mc.preschedule = FALSE, mc.set.seed = FALSE)
  } else outcomes <- lapply(replicates, run_one)
  failed <- !vapply(outcomes, identical, logical(1), TRUE)
  if (any(failed)) stop("Failed replicate numbers: ", paste(replicates[failed], collapse=", "))
  paths <- file.path(rep_dir, sprintf("%03d.rds", seq_len(44L)))
  if (!all(file.exists(paths))) next
  results <- lapply(paths, readRDS)
  ids <- vapply(results, "[[", character(1), "id")
  stopifnot(identical(ids, as.character(n*1000L + seq_len(44L))))
  write_rds_atomic(lapply(results, "[[", "data"), file.path(sample_dir, "dat0_list_up.rds"))
  write_rds_atomic(lapply(results, "[[", "beta"), file.path(sample_dir, "beta_list.rds"))
  write.csv(data.frame(rep_id = ids), file.path(sample_dir, "myidx.csv"), row.names = FALSE)
  for (a in 1:2) {
    curve_list <- lapply(results, function(item) {
      dm <- item$data
      select <- which(dm$s2 == a + 1L)
      select <- select[order(dm$Zs[select])]
      z <- dm$Zs[select]
      predictions <- matrix(item$curves[select, a, , drop=FALSE], ncol=4L,
                            dimnames=list(NULL,method_names))
      cbind(Z = z, truth = -2 + .1*z - .05*z^2 + z^3, predictions)
    })
    write_rds_atomic(curve_list, file.path(sample_dir, paste0("data_list", a, ".rds")))
  }
}
