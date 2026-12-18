# These calculations are conditional illustrations. NHANES did not observe timing.
target <- function(object) {
  v <- subset(object$domain$variables, circ == 1)
  predict_at <- function(code) {
    v$circ <- code
    as.numeric(predict(object$fit, newdata = v, type = "response", se.fit = FALSE))
  }
  data.frame(w = v$wt / sum(v$wt), intact = predict_at(0), circumcised = predict_at(1))
}

binary_scenarios <- function(fits, q0 = .10, q1 = .50) {
  stopifnot(0 <= q0, q0 < q1, q1 <= 1)
  do.call(rbind, lapply(c("behavior","gay","behavior_het"), function(key) {
    z <- target(fits[[key]])
    p0 <- sum(z$w * z$intact)
    p1 <- sum(z$w * z$circumcised)
    diff <- (p1 - p0) / (q1 - q0)
    absent <- p0 - q0 * diff
    present <- absent + diff
    stopifnot(abs(absent + q1 * diff - p1) < 1e-12)
    data.frame(key = key, target_n = nrow(z), intact = p0, circumcised = p1,
      gap = p1 - p0, q0 = q0, q1 = q1, absent = absent, present = present,
      required_difference = diff, feasible = absent >= 0 & present <= 1)
  }))
}
