# Rscript evaluate_probabilities.R [FIT_DIR [EVAL_DIR [comparators|complete]]]
# FIT_DIR has N-specific data/ and replicates/ folders from the fitting script.
# Project root: all R code and all generated results live under this directory.
#ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/R code"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) {
  stop("Usage: Rscript evaluate_probabilities.R [FIT_DIR [EVAL_DIR [comparators|complete]]]")
}
script <- file.path(ROOT, "R", "evaluate_probabilities.R")
helpers <- file.path(ROOT, "R", "probability_helpers.R")
source(helpers)
#fit_dir <- if (length(args) >= 1L) args[1L] else file.path(ROOT, "results", "fits", "N100")
#out <- if (length(args) >= 2L) args[2L] else file.path(ROOT, "results", "probability", "N100")
fit_dir <- if (length(args) >= 1L) args[1L] else file.path(ROOT, "results", "fits", "N500")
out <- if (length(args) >= 2L) args[2L] else file.path(ROOT, "results", "probability", "N500")
mode <- if (length(args) == 3L) match.arg(args[3L], c("comparators", "complete")) else "complete"
cache_dir <- file.path(out, "comparator_cache")
records_dir <- file.path(out, "predictions")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(records_dir, recursive = TRUE, showWarnings = FALSE)
grid <- rounded_normal_grid()
p_true <- cubic_reference(grid)
code_id <- unname(tools::md5sum(c(helpers, script)))
pkg_id <- vapply(c("survival", "rpart"), function(x) as.character(packageVersion(x)), character(1L))
if (anyNA(code_id)) stop("Could not identify the evaluation code")
write_rds <- function(value, path) {
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(value, tmp)
  if (!file.rename(tmp, path)) stop("Could not write ", path)
}
data_paths <- sort(list.files(file.path(fit_dir, "data"), "^[0-9]+\\.rds$", full.names = TRUE))
if (!length(data_paths)) stop("No simulation datasets in ", file.path(fit_dir, "data"))
ordinal <- as.integer(sub("\\.rds$", "", basename(data_paths)))
if (anyNA(ordinal) || anyDuplicated(ordinal)) stop("Ambiguous replicate filenames")
data_paths <- data_paths[order(ordinal)]
ordinal <- sort(ordinal)
for (j in seq_along(data_paths)) {
  path <- data_paths[j]
  name <- basename(path)
  raw <- readRDS(path)
  id <- raw$id
  dm <- raw$data
  n <- nrow(dm)
  i <- ordinal[j]
  stopifnot(is.character(id), length(id) == 1L, !is.na(id),
            n %in% c(100L, 500L),
            identical(as.integer(id), as.integer(n*1000L + i)),
            identical(as.integer(dm$id), seq_len(n)), all(dm$s1 == 1L),
            all(dm$s2 %in% 1:3), all(is.finite(dm$tt)), all(dm$tt >= 0 & dm$tt <= 3),
            all(dm$tt[dm$s2 == 1L] == 3), all(is.finite(dm$Zs)),
            all(abs(dm$Zs - round(dm$Zs, 3L)) < 1e-12))
  provenance <- list(data = unname(tools::md5sum(path)), code = code_id,
                     packages = pkg_id, R = as.character(getRversion()))
  cfile <- file.path(cache_dir, name)
  cache <- if (file.exists(cfile)) readRDS(cfile) else NULL
  if (!identical(cache$provenance, provenance)) {
    set.seed(1700000L + as.integer(id))
    trees <- fit_imputed_trees(dm)
    pp <- check_prob3(rbind(MR = mr_marginal(trees, grid),
                            MS = cox_marginal(dm, grid)), id)
    cache <- list(id = id, N = n, ordinal = i, p = pp, provenance = provenance)
    write_rds(cache, cfile)
  }
  if (mode == "comparators") next
  fit_path <- file.path(fit_dir, "replicates", name)
  if (!file.exists(fit_path)) stop("Missing fitted replicate ", fit_path)
  target <- file.path(records_dir, name)
  fit_id <- unname(tools::md5sum(fit_path))
  if (file.exists(target)) {
    saved <- readRDS(target)
    if (identical(saved$provenance, provenance) && identical(saved$fit_md5, fit_id)) next
  }
  fit <- readRDS(fit_path)
  stopifnot(identical(fit$id, id), identical(fit$data, dm))
  if (!is.null(fit$scenario) && !identical(as.character(fit$scenario), "cubic")) {
    stop("Expected the cubic model in ", fit_path)
  }
  pk <- rkhs_marginal(fit$beta, dm$Zs, grid)
  p <- check_prob3(rbind(pk, cache$p)[method_levels, , drop = FALSE], id)
  record <- list(id = id, ordinal = i, N = n, scenario = "cubic", C = 3,
                 true = p_true, p = p, provenance = provenance, fit_md5 = fit_id)
  write_rds(record, target)
}
cat(sprintf("Evaluated %d datasets (%s) in %s\n", length(data_paths), mode, out))
