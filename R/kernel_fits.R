# Penalized likelihood fits for log transition intensities.
# Each row is one subject or basis center. Each column is one transition.
# With exposure t and jump count d the log likelihood is sum(d*f - t*exp(f)).
kernel_matrix <- function(x, centers, kernel, bandwidths = c(.3, .5, .7, 1)) {
  x <- as.matrix(x)
  centers <- as.matrix(centers)
  stopifnot(ncol(x) == ncol(centers), all(is.finite(x)), all(is.finite(centers)))
  if (ncol(x) == 1L) {
    distance <- abs(outer(x[, 1L], centers[, 1L], "-"))
    squared_distance <- distance^2
  } else {
    squared_distance <- outer(rowSums(x*x), rowSums(centers*centers), "+") -
      2 * tcrossprod(x, centers)
    squared_distance[squared_distance < 0] <- 0
    distance <- sqrt(squared_distance)
  }
  kernel <- match.arg(kernel, c("Gaussian", "Matern"))
  if (kernel == "Matern") return(exp(-distance))
  stopifnot(length(bandwidths) > 0L, all(is.finite(bandwidths)), all(bandwidths > 0))
  result <- matrix(0, nrow(x), nrow(centers))
  for (h in bandwidths) result <- result + exp(-squared_distance / (2*h^2))
  result / length(bandwidths)
}

make_kernel_design <- function(z, kernel = c("Gaussian", "Matern"),
                               bandwidths = c(.3, .5, .7, 1)) {
  z <- as.matrix(z)
  stopifnot(nrow(z) > 0L, all(is.finite(z)))
  kernel <- match.arg(kernel)
  design <- list(z = z, kernel = kernel, bandwidths = bandwidths)
  # The inverse of the one-dimensional exponential Gram matrix on distinct
  # ordered centers is tridiagonal (the Gaussian Markov covariance identity).
  if (kernel == "Matern" && ncol(z) == 1L) {
    x <- sort(unique(z[, 1L]))
    n <- length(x)
    if (n == 1L) {
      precision <- Matrix::Diagonal(n, 1)
    } else {
      delta <- diff(x)
      correlation <- exp(-delta)
      variance <- -expm1(-2*delta)
      diagonal <- c(1, 1/variance) + c(correlation^2/variance, 0)
      precision <- Matrix::bandSparse(n, k = c(0L, 1L), symmetric = TRUE,
        diagonals = list(diagonal, -correlation / variance))
    }
    design$group <- match(z[, 1L], x)
    design$precision <- precision
    return(design)
  }
  decomposition <- eigen(kernel_matrix(z, z, kernel, bandwidths), symmetric = TRUE)
  # Remove only directions at numerical precision, including exact duplicates.
  keep <- decomposition$values > 2 * .Machine$double.eps * nrow(z) *
    max(decomposition$values)
  design$vectors <- decomposition$vectors[, keep, drop = FALSE]
  design$values <- decomposition$values[keep]
  design$frequentist_basis <- sweep(design$vectors, 2L, sqrt(design$values), "*")
  design$coefficient_basis <- sweep(design$vectors, 2L, design$values, "*")
  design
}

kernel_prediction <- function(design, z_new, coefficients) {
  kernel_matrix(z_new, design$z, design$kernel, design$bandwidths) %*%
    as.matrix(coefficients)
}

validate_arm_data <- function(design, exposure, events) {
  stopifnot(identical(dim(exposure), dim(events)),
            nrow(exposure) == nrow(design$z), ncol(exposure) >= 1L,
            all(is.finite(exposure)), all(is.finite(events)),
            all(exposure >= 0), all(events >= 0), all(events == round(events)),
            all(exposure > 0 | events == 0))
}

# Backtracking for one exact Newton direction. The response is allowed to have
# zero exposure at an unvisited state; its contribution to both derivatives is zero.
update_newton <- function(par, step, eta, eta_step, exposure, events,
                          penalty_value, slope) {
  negative_loglik <- function(f) {
    index <- exposure > 0
    sum(exp(log(exposure[index]) + f[index])) - sum(events * f)
  }
  current <- negative_loglik(eta) + penalty_value(par)
  scale <- 1
  while (scale >= 2^-35) {
    proposal <- par - scale * step
    new_value <- negative_loglik(eta - scale * eta_step) + penalty_value(proposal)
    if (is.finite(new_value) &&
        new_value <= current - 1e-4 * scale * slope + 1e-13*(1 + abs(current)))
      return(proposal)
    scale <- scale/2
  }
  stop("Newton line search failed")
}

dense_poisson <- function(x, exposure, events, precision, initial = numeric(ncol(x))) {
  par <- initial
  penalty <- function(b) .5 * precision * sum(b*b)
  for (iteration in seq_len(80L)) {
    eta <- drop(x %*% par)
    mean_count <- exp(log(exposure) + eta)
    gradient <- drop(crossprod(x, mean_count - events)) + precision * par
    information <- crossprod(x * sqrt(mean_count))
    diag(information) <- diag(information) + precision
    factor <- chol(information)
    step <- backsolve(factor, forwardsolve(t(factor), gradient))
    slope <- sum(step * gradient)
    if (slope <= 1e-15 * (1 + sum(mean_count) + sum(events))) return(par)
    par <- update_newton(par, step, eta, drop(x %*% step), exposure, events,
                         penalty, slope)
  }
  stop("Conditional penalized Poisson fit did not converge (dense basis)")
}

group_sum <- function(x, g) as.numeric(rowsum(x, g, reorder = TRUE))

sparse_poisson <- function(precision, exposure, events, initial,
                           apply_precision = function(f) as.numeric(precision %*% f),
                           penalty = function(f) .5*sum(f*apply_precision(f))) {
  par <- initial
  for (iteration in seq_len(80L)) {
    mean_count <- exp(log(exposure) + par)
    gradient <- mean_count - events + apply_precision(par)
    information <- precision + Matrix::Diagonal(x = mean_count)
    step <- as.numeric(Matrix::solve(information, gradient))
    slope <- sum(step * gradient)
    if (slope <= 1e-15 * (1 + sum(mean_count) + sum(events))) return(par)
    if (max(abs(step)) <= 1e-8 * (1 + max(abs(par)))) return(par)
    par <- update_newton(par, step, par, step, exposure, events, penalty, slope)
  }
  stop("Conditional exponential-kernel fit failed: Newton decrement = ",signif(slope, 4L),
       ", step = ", signif(max(abs(step)),4L), ", score = ", signif(max(abs(gradient)),4L))
}

fit_frequentist_arms <- function(design, exposure, events, lambda = .1) {
  exposure <- as.matrix(exposure)
  events <- as.matrix(events)
  validate_arm_data(design, exposure, events)
  stopifnot(length(lambda) == 1L, is.finite(lambda), lambda > 0)
  result <- matrix(0, nrow(exposure), ncol(exposure), dimnames = dimnames(events))
  if (is.null(design$group)) {
    for (a in seq_len(ncol(events))) {
      theta <- dense_poisson(design$frequentist_basis, exposure[, a], events[, a],
                             precision = 2*lambda)
      result[, a] <- drop(design$vectors %*% (theta / sqrt(design$values)))
    }
  } else {
    g <- design$group
    precision <- 2*lambda * design$precision
    multiplicity <- tabulate(g)
    for (a in seq_len(ncol(events))) {
      f <- sparse_poisson(precision, group_sum(exposure[, a], g),
                          group_sum(events[, a], g), numeric(length(multiplicity)))
      unique_coef <- as.numeric(design$precision %*% f)
      result[, a] <- (unique_coef / multiplicity)[g]
    }
  }
  result
}

conditional_kernel_mode <- function(design, exposure, events, precision, previous) {
  if (is.null(design$group)) {
    # In the numerical range K = U diag(s) U', let c = U'beta. The
    # minimum of beta'D beta subject to U'beta=c is c'(U'D^-1 U)^-1 c.
    u <- design$vectors
    inverse_d <- 1/precision
    factor <- chol(crossprod(u, inverse_d * u))
    basis <- tcrossprod(design$coefficient_basis, factor)
    initial <- forwardsolve(t(factor), crossprod(u, previous))
    theta <- dense_poisson(basis, exposure, events, precision = 1, initial = drop(initial))
    return(drop(inverse_d * (u %*% backsolve(factor, theta))))
  }
  # With inverse Gram matrix P at the distinct centers and f=K beta,
  # the induced penalty for f is .5 f'P diag(1/sum_i D_i^-1) P f.
  g <- design$group
  p <- design$precision
  inverse_d <- 1/precision
  total_variance <- group_sum(inverse_d, g)
  transformed <- Matrix::forceSymmetric(p %*% (Matrix::Diagonal(x = 1/total_variance) %*% p))
  initial <- as.numeric(Matrix::solve(p, group_sum(previous, g)))
  apply_precision <- function(f) as.numeric(p %*% (as.numeric(p %*% f) / total_variance))
  penalty <- function(f) .5 * sum(as.numeric(p %*% f)^2 / total_variance)
  f <- sparse_poisson(transformed, group_sum(exposure, g), group_sum(events, g),
                      initial, apply_precision, penalty)
  aggregate_coef <- as.numeric(p %*% f)
  inverse_d * (aggregate_coef / total_variance)[g]
}

hybrid_prior <- function() {
  list(nu0 = .4, nu1 = 5, a0 = .5, a1 = 3, q0 = .2,
       iterations = 50L, warmup = 20L)
}

fit_kernel_arms <- function(design, exposure, events, prior = hybrid_prior(),
                            seed = 1L, lambda = .1, frequentist = NULL) {
  exposure <- as.matrix(exposure)
  events <- as.matrix(events)
  validate_arm_data(design, exposure, events)
  stopifnot(prior$nu0 > 0, prior$nu1 > prior$nu0, prior$a0 > 0, prior$a1 > 0,
            prior$q0 > 0, prior$q0 < 1, prior$iterations > prior$warmup,
            prior$warmup >= 0, length(seed) == 1L, is.finite(seed))
  if (is.null(frequentist))
    frequentist <- fit_frequentist_arms(design, exposure, events, lambda)
  stopifnot(identical(dim(frequentist), dim(events)), all(is.finite(frequentist)))
  beta <- frequentist
  q <- prior$q0
  q_trace <- numeric(prior$iterations + 1L)
  q_trace[1L] <- q
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  for (iteration in seq_len(prior$iterations)) {
    old_beta <- beta
    # nu0 and nu1 are variances. This is the posterior log-odds of
    # slab membership at the current coefficient and inclusion probability.
    log_odds <- qlogis(q) + .5*log(prior$nu0 / prior$nu1) +
      .5*beta^2*(1/prior$nu0 - 1/prior$nu1)
    inclusion <- plogis(log_odds)
    precision <- (1-inclusion)/prior$nu0 + inclusion/prior$nu1
    for (a in seq_len(ncol(beta))) {
      beta[, a] <- conditional_kernel_mode(design, exposure[, a], events[, a],
                                            precision[, a], old_beta[, a])
    }
    if (iteration > prior$warmup) {
      # Retain the update order of the numerical jobs. Memberships are
      # drawn using the E-step probabilities prior to the coefficient update.
      count <- sum(rbinom(length(inclusion), size = 1, prob = as.vector(inclusion)))
      q <- rbeta(1L, prior$a0 + count, prior$a1 + length(inclusion) - count)
    }
    q_trace[iteration + 1L] <- q
  }
  gram <- kernel_matrix(design$z, design$z, design$kernel, design$bandwidths)
  mean_counts <- exp(log(exposure) + gram %*% beta)
  score <- crossprod(gram, mean_counts - events) + precision*beta
  freq_counts <- exp(log(exposure) + gram %*% frequentist)
  freq_score <- crossprod(gram, freq_counts - events + 2*lambda*frequentist)
  denom <- 1 + apply(abs(crossprod(gram, events)), 2L, max)
  diagnostics <- list(q_trace = q_trace, last_precision = precision,
                      last_previous_beta = old_beta, seed = seed,
                      frequentist_relative_score = apply(abs(freq_score), 2L, max)/denom,
                      bayes_relative_score = apply(abs(score), 2L, max)/denom)
  if (max(c(diagnostics$frequentist_relative_score,
            diagnostics$bayes_relative_score)) > 2e-5)
    stop("Penalized score check failed")
  list(freq = frequentist, bayes = beta, diagnostics = diagnostics)
}
