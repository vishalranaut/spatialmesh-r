library(spatialmesh)

# Preserve the benchmark's RNG sequence. The second design previously
# triggered an optimizer convergence error inside blocked validation.
set.seed(4201)
for (n in c(80, 180)) {
  X <- matrix(runif(2 * n), n)
  y <- sin(4 * X[, 1]) + X[, 2] + rnorm(n, sd = .08)
  cv <- spatial_cv(X, y, 1 + floor(X[, 1] * 4))
  stopifnot(all(is.finite(cv$predictions)), cv$rmse < cv$baseline)
}

# Check the fit against a feasible reference curve and a change of units.
m <- fit_field(X, y)
bins <- subset(m$bins, count > 0)
loss <- function(p) {
  curve <- p[3] - p[1] * expm1(-bins$distance / p[2])
  sum(bins$count * (curve - bins$semivariance)^2)
}
p <- m$parameters
reference <- c(var(y), median(dist(X)), .1 * var(y))
stopifnot(loss(p) <= loss(reference), all(p > 0),
          p[1] <= 50 * var(y), p[3] <= 10 * var(y))
rescaled <- fit_field(X, 4 * y)$parameters
stopifnot(isTRUE(all.equal(rescaled, p * c(16, 1, 16), tolerance = 1e-5)))
