# Rscript probability_tables.R [EVAL_N100 [EVAL_N500 [OUT_DIR]]]
# Produce the six manuscript tables, all unrounded summaries, and the
# replicate-level probabilities used to compute them.
# Project root: all R code and all generated results live under this directory.
#ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/R code"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) stop("Usage: Rscript probability_tables.R [EVAL_N100 [EVAL_N500 [OUT_DIR]]]")
source(file.path(ROOT, "R", "probability_helpers.R"))
eval_n100 <- if (length(args) >= 1L) args[1L] else file.path(ROOT, "results", "probability", "N100")
eval_n500 <- if (length(args) >= 2L) args[2L] else file.path(ROOT, "results", "probability", "N500")
out <- if (length(args) >= 3L) args[3L] else file.path(ROOT, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
truth <- cubic_reference(rounded_normal_grid())
R_values <- c(23L, 44L)
mcse <- function(x) sd(x) / sqrt(length(x))
number <- function(x) sprintf("%.4f", x)
tex_row <- function(...) paste0(paste(c(...), collapse = " & "), " \\\\")
state_heads <- function(k, with_reference = FALSE) {
  heads <- vapply(1:3, function(a) {
    x <- if (with_reference) sprintf("$a=%d$ ($p_%d=%.6f$)", a, a, truth[a]) else sprintf("$a=%d$", a)
    sprintf("\\multicolumn{%d}{c}{%s}", k, x)
  }, character(1L))
  starts <- 2L + k*(0:2)
  list(heads = heads,
       rule = paste(sprintf("\\cmidrule(lr){%d-%d}", starts, starts + k - 1L), collapse = ""))
}
table_info <- function(type, n) {
  setting <- sprintf("Model~1(b), Case~2, with $N=%d$ and $C=3$.", n)
  if (type == "probability") {
    return(list(label = if (n == 100) "tab:sim-arb" else "tab:sim-prob",
      caption = paste("Mean estimated probability $\\bar p_{m,a}$ of occupying state $a$ at censoring, its Monte Carlo standard error (MCSE), and absolute relative bias (ARB) for", setting),
      cols = 10L, format = "@{}l*{9}{c}@{}", size = "\\footnotesize"))
  }
  if (type == "absolute-error") {
    return(list(label = if (n == 100) "tab:sim-d_abs" else "tab:sim-abs",
      caption = paste("Mean absolute probability error $\\bar d_{\\mathrm{absorption},m}(a)$ and its Monte Carlo standard error by state for", setting, "The last column averages the mean absolute errors over the three states."),
      cols = 8L, format = "@{}l*{7}{c}@{}", size = "\\footnotesize"))
  }
  list(label = paste0("tab:sim-paired-n", n),
       caption = paste("Paired mean differences in absolute probability error (GB minus the indicated method) with pointwise approximate 95\\% Monte Carlo intervals for", setting, "Negative differences favor GB."),
       cols = 4L, format = "@{}lccc@{}", size = "\\footnotesize")
}
draw_table <- function(type, n, summary, paired) {
  info <- table_info(type, n)
  rows <- c("\\begin{table}[!htbp]", "\\centering", info$size,
            "\\setlength{\\tabcolsep}{3pt}",
            sprintf("\\caption{%s}", info$caption), sprintf("\\label{%s}", info$label),
            sprintf("\\begin{tabular}{%s}", info$format), "\\toprule")
  if (type == "probability") {
    h <- state_heads(3L, TRUE)
    rows <- c(rows, tex_row("", h$heads), h$rule,
              tex_row("Method", rep(c("Mean", "MCSE", "ARB"), 3)))
  } else if (type == "absolute-error") {
    h <- state_heads(2L)
    rows <- c(rows, tex_row("", h$heads, ""), h$rule,
              tex_row("Method", rep(c("$\\bar d$", "MCSE"), 3L), "Mean $\\bar d$"))
  } else {
    rows <- c(rows, tex_row("Comparison", "$a=1$", "$a=2$", "$a=3$"))
  }
  for (R in R_values) {
    rows <- c(rows, "\\midrule", tex_row(sprintf("\\multicolumn{%d}{c}{$R=%d$}", info$cols, R)),
              "\\midrule")
    if (type == "paired") {
      for (m in setdiff(method_levels, "GB")) {
        d <- paired[paired$N == n & paired$R == R & paired$alternative == m, ]
        stopifnot(identical(as.integer(d$state), 1:3))
        cells <- sprintf("\\shortstack{$%s$\\\\$[%s,%s]$}",
                         number(d$delta), number(d$lower), number(d$upper))
        rows <- c(rows, tex_row(paste("GB", "--", m), cells))
      }
    } else {
      for (m in method_levels) {
        d <- summary[summary$N == n & summary$R == R & summary$method == m, ]
        stopifnot(identical(as.integer(d$state), 1:3))
        if (type == "probability") {
          vals <- as.vector(rbind(d$mean_probability, d$mcse_probability, d$arb))
        } else {
          vals <- c(as.vector(rbind(d$mean_absolute_error, d$mcse_absolute_error)),
                    mean(d$mean_absolute_error))
        }
        rows <- c(rows, tex_row(m, number(vals)))
      }
    }
  }
  c(rows, "\\bottomrule", "\\end{tabular}", "\\end{table}")
}
read_cohort <- function(path, n) {
  files <- sort(list.files(file.path(path, "predictions"), "^[0-9]+\\.rds$", full.names = TRUE))
  expected <- sprintf("%03d.rds", seq_len(max(R_values)))
  if (!identical(basename(files), expected)) stop("Incomplete or unexpected cohort in ", path)
  records <- lapply(files, readRDS)
  data <- lapply(seq_along(records), function(i) {
    x <- records[[i]]
    stopifnot(identical(x$id, as.character(n*1000 + i)), x$N == n, x$ordinal == i,
              x$C == 3, identical(x$scenario, "cubic"),
              max(abs(x$true - truth)) < 1e-14,
              identical(rownames(x$p), method_levels),
              identical(colnames(x$p), as.character(1:3)))
    p <- check_prob3(x$p, x$id)
    data.frame(N = n, ordinal = i, id = x$id, method = rep(method_levels, each = 3L),
               state = rep(1:3, length(method_levels)), probability = as.numeric(t(p)),
               reference = rep(as.numeric(truth), length(method_levels)))
  })
  do.call(rbind, data)
}
raw <- rbind(read_cohort(eval_n100, 100L), read_cohort(eval_n500, 500L))
raw$absolute_error <- abs(raw$probability - raw$reference)
summary_rows <- list()
paired_rows <- list()
for (n in c(100L, 500L)) for (R in R_values) {
  d <- raw[raw$N == n & raw$ordinal <= R, ]
  stopifnot(nrow(d) == length(method_levels) * 3 * R)
  for (m in method_levels) for (a in 1:3) {
    x <- d[d$method == m & d$state == a, ]
    ref <- d[d$method == "GB" & d$state == a, ]
    stopifnot(identical(x$id, ref$id), identical(as.integer(x$ordinal), seq_len(R)))
    pbar <- mean(x$probability)
    err <- mean(x$absolute_error)
    se_p <- mcse(x$probability)
    se_d <- mcse(x$absolute_error)
    mse1 <- (R - 1)*se_p^2 + (pbar - truth[a])^2
    mse2 <- (R - 1)*se_d^2 + err^2
    stopifnot(se_d <= se_p + 1e-12, err >= abs(pbar - truth[a]) - 1e-12,
              abs(mse1 - mse2) < 1e-12)
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        N = n, R = R, method = m, state = a, true = unname(truth[a]),
        mean_probability = pbar, mcse_probability = se_p,
        arb = abs(pbar - truth[a]) / truth[a], mean_absolute_error = err,
        mcse_absolute_error = se_d, mse_from_probability = mse1, mse_from_error = mse2)
    if (m != "GB") {
      dd <- ref$absolute_error - x$absolute_error
      delta <- mean(dd)
      se <- mcse(dd)
      half <- qt(0.975, df = R - 1L)*se
      stopifnot(abs(delta - (mean(ref$absolute_error) - err)) < 1e-12)
      paired_rows[[length(paired_rows) + 1L]] <- data.frame(
        N = n, R = R, alternative = m, state = a, delta = delta, mcse = se,
        lower = delta - half, upper = delta + half)
    }
  }
}
summary <- do.call(rbind, summary_rows)
paired <- do.call(rbind, paired_rows)
write.csv(raw, file.path(out, "replicate_probabilities.csv"), row.names = FALSE)
write.csv(summary, file.path(out, "probability_summary.csv"), row.names = FALSE)
write.csv(paired, file.path(out, "paired_differences.csv"), row.names = FALSE)
for (n in c(100L, 500L)) for (type in c("probability", "absolute-error", "paired")) {
  writeLines(draw_table(type, n, summary, paired),
             file.path(out, sprintf("%s-n%d.tex", type, n)))
}
cat("All six tables, full-precision summaries and replicate-level probabilities written to",
    out, "\n")
