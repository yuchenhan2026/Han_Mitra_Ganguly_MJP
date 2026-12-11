# Reproduce the simulation tables, figures and clinical analysis.
# All R code and all generated results live under ROOT; no directory argument is required.
# Rscript reproduce.R [output_directory] [parallel_workers] [clinical_data_file]
# Project root on the local machine (forward slashes; the path contains a space).
ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/updated_R_code"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) stop("Usage: Rscript reproduce.R [output_directory] [workers] [follic.RData or CSV]")
out <- if (length(args)) args[1L] else file.path(ROOT, "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, mustWork = TRUE)
workers <- if (length(args) >= 2L) as.integer(args[2L]) else 1L
if (is.na(workers) || workers < 1L) stop("workers must be a positive integer")
cohort <- if (length(args) == 3L) normalizePath(args[3L], mustWork = TRUE) else character()
setwd(ROOT)
packages <- c("Matrix", "survival", "rpart")
missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing)) stop("Install these R packages first: ", paste(missing, collapse = ", "))
Sys.setenv(OPENBLAS_NUM_THREADS = 1L, OMP_NUM_THREADS = 1L, MKL_NUM_THREADS = 1L,
           VECLIB_MAXIMUM_THREADS = 1L)
rscript <- Sys.which("Rscript")
if (!nzchar(rscript)) rscript <- file.path(R.home("bin"), "Rscript")
run <- function(file, ...) {
  argv <- c("--vanilla", file.path(ROOT, file), as.character(c(...)))
  message("Running ", file)
  status <- system2(rscript, shQuote(argv))
  if (status != 0L) stop(file, " exited with status ", status)
}

fits <- file.path(out, "fits")
evaluated <- file.path(out, "probability")
tables <- file.path(out, "tables")
raw_curves <- file.path(out, "figure_study")
curves <- file.path(out, "figure_summaries")
plots <- file.path(out, "figures")
clinical <- file.path(out, "clinical")

source("./R/validate_fitting.R")
#run("R/fit_probability.R", fits, workers)
source("R/fit_probability.R")


size="N100";source("./R/evaluate_probabilities.R")
source("./R/check_probabilities.R")

size="N500";source("./R/evaluate_probabilities.R")
source("./R/check_probabilities.R")



source("./R/probability_tables.R")

source("./figures/run_figure_study.R")
source("./figures/summarize_figure_study.R")
source("./figures/draw_simulation_figures.R")

source("./clinical/clinical_study.R")
source("./figures/draw_clinical_figure.R")


stopifnot(file.copy(file.path(curves, "runtime.tex"), tables, overwrite = TRUE),
          file.copy(file.path(clinical, "clinical_table.tex"), tables, overwrite = TRUE))
packages_used <- data.frame(package = packages,
                            version = vapply(packages, function(p) as.character(packageVersion(p)), character(1L)))
write.csv(packages_used, file.path(out, "package_versions.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
message("Completed analyses in ", out)















