library(spatialmesh)
set.seed(4201)
for (n in c(80, 180)) {
  X <- matrix(runif(2 * n), n)
  y <- sin(4 * X[, 1]) + X[, 2] + rnorm(n, sd = .08)
  time <- system.time(a <- spatial_cv(X, y, 1 + floor(X[, 1] * 4)))
  print(c(n = n, seconds = unname(time[3]), rmse = a$rmse, baseline = a$baseline))
}
