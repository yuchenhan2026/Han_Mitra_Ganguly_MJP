# Independent small-problem checks for the numerical fitting implementation.
# Run from any directory; every path is anchored at ROOT.
# Project root: all R code and all generated results live under this directory.
#ROOT <- "C:/Users/yuche/OneDrive/Desktop/02_05Fall2026/Revision/Stat_Comp_Resubmit_v2/Han_Mitra_Ganguly_Revision_v2/R code"
source(file.path(ROOT, "R", "kernel_fits.R"))
source(file.path(ROOT, "R", "simulation_data.R"))

# Duplicated, unsorted centers and unequal individual precisions.
z <- c(-.4, .5, -1.3, .5, 0, 1.7, -.4, .22, -2, 1)
exposure <- c(.7, 1.1, 3, .2, 3, .8, .9, 2.3, 3, 1.3)
events <- c(1, 0, 0, 1, 0, 1, 0, 1, 0, 0)
precision <- seq(.35, 3.4, length.out = length(z))

for (kernel in c("Gaussian", "Matern")) {
  for (centers in list(z, cbind(z, abs(z)))) {
    design <- make_kernel_design(centers, kernel)
    gram <- kernel_matrix(centers, centers, kernel)
    fitted <- fit_frequentist_arms(design, exposure, events)
    eta <- drop(gram %*% fitted)
    score <- crossprod(gram, exposure * exp(eta) - events + .2 * fitted)
    stopifnot(max(abs(score)) < 1e-5)
    zero <- fit_frequentist_arms(design, 0*exposure, 0*events)
    stopifnot(max(abs(zero)) < 1e-9)

    conditional <- conditional_kernel_mode(design, exposure, events, precision,
                                            drop(fitted))
    # Generic BFGS on every original coefficient, with no kernel
    # eigendecomposition, banded inverse, or aggregation of duplicate centers.
    objective <- function(beta) {
      eta <- drop(gram %*% beta)
      sum(exposure * exp(eta) - events * eta) + .5 * sum(precision * beta^2)
    }
    gradient <- function(beta) {
      eta <- drop(gram %*% beta)
      drop(crossprod(gram, exposure * exp(eta) - events)) + precision * beta
    }
    direct <- optim(rep(0, length(z)), objective, gradient, method = "BFGS",
                    control = list(reltol=1e-14, maxit=1000))
    stopifnot(direct$convergence == 0L, max(abs(gradient(conditional))) < 5e-6,
              max(abs(conditional - direct$par)) < 2e-6)
  }
}
dm <- simulate_probability_data(100L, 100001L)
design <- make_kernel_design(dm$Zs, "Gaussian")
time <- cbind(dm$tt, dm$tt)
counts <- cbind(as.integer(dm$s2==2L), as.integer(dm$s2==3L))
fit <- fit_kernel_arms(design, time, counts, seed = 1100001L)
q <- fit$diagnostics$q_trace
prior <- hybrid_prior()
stopifnot(length(q) == 51L, all(q[1:21] == .2), all(q > 0 & q < 1))
previous <- fit$diagnostics$last_previous_beta
spike <- (1-q[50L]) * dnorm(previous, sd = sqrt(prior$nu0))
slab <- q[50L] * dnorm(previous, sd = sqrt(prior$nu1))
probability <- slab / (spike + slab)
reconstructed <- (1-probability)/prior$nu0 + probability/prior$nu1
stopifnot(max(abs(reconstructed - fit$diagnostics$last_precision)) < 1e-12)
cat("Kernel fits, full-coefficient reference fits, and hybrid update checks passed.\n")
