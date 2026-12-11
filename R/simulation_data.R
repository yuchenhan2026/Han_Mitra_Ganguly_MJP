# Three-state CTMC with two equal cubic log intensities and administrative censoring.
simulate_probability_data <- function(n, seed, censoring_time = 3) {
  stopifnot(n >= 1L, censoring_time > 0)
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  z <- round(rnorm(n), 3)
  log_rate <- -2 + .1 * z - .05 * z^2 + z^3
  waiting_time <- rexp(n) * exp(-log_rate) / 2
  destination <- 2L + as.integer(runif(n) >= .5)
  last_state <- ifelse(waiting_time <= censoring_time, destination, 1L)
  data.frame(id = seq_len(n), s1 = 1L, s2 = last_state,
             tt = pmin(waiting_time, censoring_time), Zs = z,
             trans = paste0(1L, last_state), stringsAsFactors = FALSE)
}
