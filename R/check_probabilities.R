# Numerical regression checks for the probability analysis.
# Project root: all R code and all generated results live under this directory.
#ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/R code"
source(file.path(ROOT, "R", "probability_helpers.R"))
eq <- function(x, y, tol = 1e-11) stopifnot(max(abs(x-y)) < tol)
grid <- rounded_normal_grid()
eq(cubic_reference(grid), c(0.453856570492, 0.273071714754, 0.273071714754))
eq(state_prob3(rep(0, 2), c(0, log(2)), 0), rbind(c(1,0,0), c(1,0,0)))
q <- state_prob3(log(2), log(0.5), 0.5)
eq(q, c(exp(-1.25), 0.8*(-expm1(-1.25)), 0.2*(-expm1(-1.25))))
haz <- function(t, x) list(time = t, jump = x)
eq(hazard_prob3(empty_hazard(), empty_hazard()), c(1,0,0))
# Coincident and alternating cause-specific jumps.
eq(hazard_prob3(haz(1,1), haz(1,0.25)), q)
v <- hazard_prob3(haz(1,1), haz(2,0.25))
eq(v, c(exp(-1.25), -expm1(-1), exp(-1)*(-expm1(-0.25))))
z <- c(-0.7, 0.1, 0.1, 0.8)
b <- matrix(seq(-0.25, 0.4, length.out=32), 4,
            dimnames = list(method_levels[1:4], NULL))
g <- data.frame(z=c(-0.25,0.62), weight=c(0.3,0.7))
p <- rkhs_marginal(b, z, g, block_size = 1L)
for (m in rownames(b)) {
  eta <- function(x, arm) {
    d <- abs(x - z)
    k <- if (m %in% c("GF","GB")) {
      rowMeans(vapply(c(0.3,0.5,0.7,1), function(h) exp(-d^2/(2*h*h)), numeric(length(z))))
    } else exp(-d)
    sum(k * b[m, seq_along(z) + (arm-1L)*length(z)])
  }
  v <- vapply(g$z, function(x) drop(state_prob3(eta(x, 1L), eta(x, 2L))), numeric(3L))
  eq(p[m, ], drop(v %*% g$weight))
}
# Equal-risk, tied events have known Breslow hazards: at t = 1 the risk
# set has 8 subjects, at t = 2 it has 6. Each time has one event per cause.
d <- data.frame(tt = c(1,1,2,2,3,3,3,3), s2 = c(2,3,2,3,1,1,1,1),
                Zs = c(0,0,0,0,-1,-1,1,1))
h <- 1/8 + 1/6
v <- cox_marginal(d, g, 2)
eq(v, c(exp(-2*h), rep((-expm1(-2*h))/2, 2)), tol = 1e-8)
# A tree with no observed events in either cause predicts survival one.
d$s2 <- 1L
eq(mr_marginal(fit_imputed_trees(d), g, 2), c(1,0,0))
eq(cox_marginal(d, g, 2), c(1,0,0))
# Use true leaf IDs for both training and independent prediction.
set.seed(8)
z <- round(rnorm(100), 3)
lograte <- -2 + 0.1*z - 0.05*z^2 + z^3
t <- rexp(100, 2*exp(lograte))
d <- data.frame(time=pmin(3,t), state=ifelse(t>3,1,sample(2:3,100,TRUE)), z=z)
for (tree in survival_trees(d)) {
  predicted <- predict_nodes(tree, d$z)
  expected <- row.names(tree$tree$frame)[tree$tree$where]
  stopifnot(identical(unname(predicted), unname(expected)),
            all(predicted %in% names(tree$nodes)))
}
cat("State probabilities, kernels, competing hazards, Cox and tree checks passed.\n")
# When fit directories are supplied, independently reconstruct the saved
# transition curves at seven training covariates for every replicate and arm.
paths <- commandArgs(trailingOnly = TRUE)
if (!length(paths)) paths <- file.path(ROOT, "results", "fits", c("N100", "N500"))
for (path in paths) {
  files <- list.files(file.path(path, "replicates"), "^[0-9]+\\.rds$", full.names = TRUE)
  if (!length(files)) stop("No fitted replicates found at ", path)
  for (file in files) {
    fit <- readRDS(file)
    n <- nrow(fit$data)
    pos <- unique(round(seq(1, n, length.out = 7L)))
    z <- fit$data$Zs
    methods <- method_levels[1:4]
    stopifnot(identical(dimnames(fit$curves)[[2L]], c("12","13")),
              identical(dimnames(fit$curves)[[3L]], methods))
    for (m in methods) for (j in pos) {
      d <- abs(z - z[j])
      k <- if (m %in% c("GF","GB")) {
        rowMeans(vapply(c(0.3,0.5,0.7,1), function(h) exp(-d^2/(2*h*h)), numeric(n)))
      } else exp(-d)
      vals <- drop(crossprod(k, matrix(fit$beta[m, ], nrow = n)))
      eq(vals, fit$curves[j, , m], tol = 1e-8)
    }
  }
  cat("Verified coefficient and curve ordering on", length(files), "fitted replicates in", path, "\n")
}
