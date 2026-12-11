# State probabilities for Model 1(b), Case 2. Both transitions have cubic
# log rates and every path is observed to absorption or C = 3.
method_levels <- c("GF", "GB", "MF", "MB", "MR", "MS")

# The simulation rounds a standard normal variate to three decimal places.
# Tail mass beyond the two endpoint bins is < 1.3e-15. For bounded
# conditional probabilities, folding it onto the endpoints incurs at most
# this absolute error, including for a discontinuous tree predictor.
rounded_normal_grid <- function() {
  z <- (-8000:8000) / 1000
  left <- z - 0.0005
  right <- z + 0.0005
  w <- numeric(length(z))
  pos <- z > 0
  w[!pos] <- pnorm(right[!pos]) - pnorm(left[!pos])
  w[pos] <- pnorm(left[pos], lower.tail = FALSE) -
            pnorm(right[pos], lower.tail = FALSE)
  w[1L] <- w[1L] + pnorm(left[1L])
  w[length(w)] <- w[length(w)] + pnorm(tail(right, 1L), lower.tail = FALSE)
  stopifnot(all(w > 0), abs(sum(w) - 1) < 1e-12)
  data.frame(z = z, weight = w / sum(w))
}

check_prob3 <- function(p, context = "probabilities", tol = 1e-9) {
  p <- as.matrix(p)
  if (ncol(p) != 3L || !nrow(p) || any(!is.finite(p)) ||
      any(p < -tol | p > 1 + tol) || any(abs(rowSums(p) - 1) > tol)) {
    stop("Invalid state probabilities for ", context)
  }
  colnames(p) <- c("1", "2", "3")
  p
}

# Conditional finite-horizon occupancy given two constant cause-specific
# log rates. Evaluate total hazard and allocation between causes separately.
state_prob3 <- function(rho12, rho13, horizon = 3) {
  stopifnot(length(rho12) == length(rho13), length(rho12) > 0L,
            all(is.finite(rho12)), all(is.finite(rho13)),
            length(horizon) == 1L, is.finite(horizon), horizon >= 0)
  if (horizon == 0) {
    return(cbind("1" = rep(1, length(rho12)), "2" = 0, "3" = 0))
  }
  log_rate <- pmax(rho12, rho13) + log1p(exp(-abs(rho12 - rho13)))
  H <- exp(log(horizon) + log_rate)
  event <- -expm1(-H)
  cbind("1" = exp(-H), "2" = event * plogis(rho12 - rho13),
        "3" = event * plogis(rho13 - rho12))
}

cubic_reference <- function(grid, horizon = 3) {
  z <- grid$z
  rho <- -2 + 0.1*z - 0.05*z^2 + z^3
  setNames(drop(crossprod(grid$weight, state_prob3(rho, rho, horizon))),
           as.character(1:3))
}

# Use the kernel that generated each row of coefficients. Gaussian fits
# in both cubic jobs use the same equal-weight four-bandwidth mixture.
rkhs_marginal <- function(beta, z_train, grid, horizon = 3, block_size = 512L) {
  n <- length(z_train)
  methods <- method_levels[1:4]
  stopifnot(is.matrix(beta), setequal(rownames(beta), methods),
            ncol(beta) == 2L*n, all(is.finite(beta)), all(is.finite(z_train)))
  beta <- beta[methods, , drop = FALSE]
  ans <- matrix(0, 4L, 3L, dimnames = list(methods, as.character(1:3)))
  make_coefs <- function(m) {
    cbind(beta[m[1L], seq_len(n)], beta[m[1L], n + seq_len(n)],
          beta[m[2L], seq_len(n)], beta[m[2L], n + seq_len(n)])
  }
  b_gauss <- make_coefs(c("GF", "GB"))
  b_matern <- make_coefs(c("MF", "MB"))
  for (first in seq(1L, nrow(grid), by = block_size)) {
    ix <- first:min(first + block_size - 1L, nrow(grid))
    d <- outer(grid$z[ix], z_train, "-")
    dsq <- d^2
    Kg <- matrix(0, nrow(d), ncol(d))
    for (h in c(0.3, 0.5, 0.7, 1)) {
      Kg <- Kg + 0.25 * exp(-dsq / (2 * h^2))
    }
    eta <- cbind(Kg %*% b_gauss, exp(-abs(d)) %*% b_matern)
    for (j in seq_along(methods)) {
      p <- state_prob3(eta[, 2L*j - 1L], eta[, 2L*j], horizon)
      ans[j, ] <- ans[j, ] + drop(crossprod(grid$weight[ix], p))
    }
  }
  check_prob3(ans, "kernel estimates")
}

empty_hazard <- function() list(time = numeric(), jump = numeric())

# Matrix-exponential transition update for each joint cumulative-hazard
# increment. Each increment allocates S(t-) * [1 - exp(-dH2-dH3)] in
# proportion to dH2 and dH3. Include jumps at the horizon.
hazard_prob3 <- function(ha, hb, eta12 = 0, eta13 = 0) {
  stopifnot(length(eta12) == length(eta13), all(is.finite(eta12)),
            all(is.finite(eta13)))
  times <- sort(unique(c(ha$time, hb$time)))
  a <- b <- numeric(length(times))
  a[match(ha$time, times)] <- ha$jump
  b[match(hb$time, times)] <- hb$jump
  stopifnot(all(is.finite(a)), all(is.finite(b)), all(a >= 0), all(b >= 0))
  p1 <- rep(1, length(eta12))
  p2 <- p3 <- numeric(length(p1))
  r12 <- exp(eta12)
  r13 <- exp(eta13)
  for (i in seq_along(times)) {
    if (a[i] == 0 && b[i] == 0) next
    if (b[i] == 0) {
      lost <- p1 * (-expm1(-a[i] * r12))
      p2 <- p2 + lost
    } else if (a[i] == 0) {
      lost <- p1 * (-expm1(-b[i] * r13))
      p3 <- p3 + lost
    } else {
      da <- a[i] * r12
      db <- b[i] * r13
      lost <- p1 * (-expm1(-(da + db)))
      share <- plogis(log(a[i]) + eta12 - log(b[i]) - eta13)
      p2 <- p2 + lost * share
      p3 <- p3 + lost * (1 - share)
    }
    p1 <- p1 - lost
  }
  check_prob3(cbind(p1, p2, p3), "cause-specific hazard update")
}

fit_cox_causes <- function(dm, horizon = 3) {
  cause_fit <- function(cause) {
    d <- data.frame(time = dm$tt, event = dm$s2 == cause, z = dm$Zs)
    if (!any(d$event)) return(list(hazard = empty_hazard(), slope = 0))
    # Strictly positive event times can be extremely small in the cubic
    # Gaussian tail. Keep their actual ordering; ties in the data use Breslow.
    fit <- survival::coxph(survival::Surv(time, event) ~ z, data = d,
                           ties = "breslow",
                           control = survival::coxph.control(timefix = FALSE))
    b <- unname(coef(fit)[1L])
    h <- survival::basehaz(fit, centered = FALSE)
    jump <- diff(c(0, h$hazard))
    if (!is.finite(b) || any(!is.finite(jump)) || any(jump < -1e-12)) {
      stop("Invalid Cox coefficient or baseline hazard for cause ", cause)
    }
    use <- h$time <= horizon & jump > 0
    list(hazard = list(time = h$time[use], jump = jump[use]), slope = b)
  }
  list(cause_fit(2L), cause_fit(3L))
}

cox_marginal <- function(dm, grid, horizon = 3, fits = fit_cox_causes(dm, horizon)) {
  p <- hazard_prob3(fits[[1L]]$hazard, fits[[2L]]$hazard,
                    grid$z * fits[[1L]]$slope, grid$z * fits[[2L]]$slope)
  setNames(drop(crossprod(grid$weight, p)), as.character(1:3))
}

# Modified recursively imputed survival trees, supplied by the authors.
# Keep cause-specific exponential-loss trees and the supplied imputation
# rule. Use genuine leaf numbers because different leaves can have the
# same fitted relative rate, which is predict.rpart's default output.
survival_trees <- function(d) {
  lapply(2:3, function(cause) {
    s <- data.frame(time = d$time, status = as.integer(d$state == cause),
                    z = d$z)
    if (!any(s$status)) return(list(tree = NULL, nodes = list("1" = s)))
    model <- rpart::rpart(survival::Surv(time, status) ~ z, data = s,
                          method = "exp",
                          control = rpart::rpart.control(minsplit = 10L,
                                                         cp = 0.001))
    node_ids <- as.integer(row.names(model$frame))
    train_nodes <- node_ids[model$where]
    # Only the prediction values of this private tree copy are replaced.
    # Its split rules still route new observations to the original leaves.
    model$frame$yval <- node_ids
    list(tree = model, nodes = split(s, train_nodes))
  })
}

predict_nodes <- function(fit, z) {
  if (is.null(fit$tree)) return(rep("1", length(z)))
  as.character(stats::predict(fit$tree, data.frame(z = z), type = "vector"))
}

fit_imputed_trees <- function(dm, n_iter = 3L) {
  d <- data.frame(time = dm$tt, state = dm$s2, z = dm$Zs)
  for (iter in seq_len(n_iter)) {
    trees <- survival_trees(d)
    cens <- which(d$state == 1L)
    if (iter == n_iter || !length(cens)) break
    node <- lapply(trees, predict_nodes, z = d$z[cens])
    for (j in seq_along(cens)) {
      i <- cens[j]
      sample_time <- function(k) {
        leaf <- trees[[k]]$nodes[[node[[k]][j]]]
        obs <- leaf$time[leaf$status == 1L]
        if (!length(obs)) return(Inf)
        future <- obs[obs > d$time[i]]
        if (length(future)) return(future[sample.int(length(future), 1L)])
        d$time[i] + rexp(1L, rate = 0.05)
      }
      imputed <- c(sample_time(1L), sample_time(2L))
      # The original rule imputes a subject only if both trees supply a time.
      if (all(is.finite(imputed))) {
        cause <- if (imputed[1L] < imputed[2L]) 1L else 2L
        d$state[i] <- cause + 1L
        d$time[i] <- imputed[cause]
      }
    }
  }
  trees
}

node_hazard <- function(leaf, horizon) {
  times <- sort(unique(leaf$time[leaf$status == 1L & leaf$time <= horizon]))
  jump <- vapply(times, function(t) {
    sum(leaf$status == 1L & leaf$time == t) / sum(leaf$time >= t)
  }, numeric(1L))
  list(time = times, jump = jump)
}

mr_marginal <- function(trees, grid, horizon = 3) {
  node_a <- predict_nodes(trees[[1L]], grid$z)
  node_b <- predict_nodes(trees[[2L]], grid$z)
  stopifnot(!anyNA(node_a), !anyNA(node_b))
  ha <- lapply(trees[[1L]]$nodes, node_hazard, horizon = horizon)
  hb <- lapply(trees[[2L]]$nodes, node_hazard, horizon = horizon)
  groups <- split(seq_along(node_a), paste(node_a, node_b, sep = "/"))
  result <- numeric(3)
  for (ix in groups) {
    a <- ha[[node_a[ix[1L]]]]
    b <- hb[[node_b[ix[1L]]]]
    if (is.null(a) || is.null(b)) stop("Unknown tree leaf during prediction")
    result <- result + sum(grid$weight[ix]) * drop(hazard_prob3(a, b))
  }
  setNames(result, as.character(1:3))
}
