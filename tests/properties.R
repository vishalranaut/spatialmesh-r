library(spatialmesh)
set.seed(111)

# Compare ordinary kriging weights to the augmented linear system.
s <- matrix(runif(36), 18, 2)
t <- matrix(runif(10), 5, 2)
m <- fit_field(s, rnorm(18), parameters = c(2, .4, .02))
out <- krige_field(m, t)
C <- 2 * exp(-as.matrix(dist(s)) / .4) + diag(.02, 18)
K <- rbind(cbind(C, 1), c(rep(1, 18), 0))
d <- as.matrix(dist(rbind(s, t)))[1:18, 19:23]
w <- solve(K, rbind(2 * exp(-d / .4), 1))
stopifnot(max(abs(w[1:18,] - out$weights)) < 1e-9,
          max(abs(colSums(out$weights) - 1)) < 1e-9,
          min(out$variance) >= 0)
