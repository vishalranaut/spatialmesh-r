.sites <- function(coords, values, tolerance) {
  stopifnot(is.matrix(coords), is.numeric(coords), ncol(coords) > 0, nrow(coords) > 0,
            all(is.finite(coords)), is.numeric(values), is.null(dim(values)),
            length(values) == nrow(coords), all(is.finite(values)),
            length(tolerance) == 1, is.finite(tolerance), tolerance >= 0)
  anchor <- integer()
  group <- integer(nrow(coords))
  for (i in seq_len(nrow(coords))) {
    d <- rowSums(sweep(coords[anchor,, drop = FALSE], 2, coords[i,], "-")^2)
    candidates <- which(d <= tolerance^2)
    if (!length(candidates)) {
      anchor <- c(anchor, i)
      group[i] <- length(anchor)
    } else group[i] <- candidates[1]
  }
  count <- tabulate(group)
  list(coords = rowsum(coords, group) / count, values = drop(rowsum(matrix(values), group)) / count,
       count = count, group = group)
}

.fit_variogram <- function(distance, y) {
  d <- distance[upper.tri(distance)]
  gamma <- outer(y, y, "-")^2 / 2
  gamma <- gamma[upper.tri(gamma)]
  if (length(y) < 4 || var(y) == 0) stop("need four distinct sites and variable readings")
  bins <- unique(quantile(d, seq(0, 1, length.out = 11)))
  if (length(bins) < 4) stop("insufficient distance classes")
  group <- cut(d, bins, include.lowest = TRUE)
  h <- as.numeric(tapply(d, group, mean))
  emp <- as.numeric(tapply(gamma, group, mean))
  size <- as.numeric(table(group))
  objective <- function(logpar) {
    b <- exp(logpar)
    err <- b[3] - b[1] * expm1(-h / b[2]) - emp
    sum(size[size > 0] * err[size > 0]^2) / var(y)^2
  }
  start <- c(var(y), median(d), .1 * var(y))
  opt <- optim(log(start), objective, method = "L-BFGS-B",
               lower = log(c(var(y) * 1e-7, min(d) / 20, var(y) * 1e-8)),
               upper = log(c(var(y) * 50, max(d) * 20, var(y) * 10)))
  if (opt$convergence != 0) stop("variogram fit did not converge")
  list(parameters = exp(opt$par), bins = data.frame(distance = h, semivariance = emp, count = size))
}

fit_field <- function(coords, values, tolerance = 1e-8, parameters = NULL) {
  sites <- .sites(coords, values, tolerance)
  D <- as.matrix(dist(sites$coords))
  if (is.null(parameters)) {
    fit <- .fit_variogram(D, sites$values)
    parameters <- fit$parameters
    sites$bins <- fit$bins
  }
  stopifnot(is.numeric(parameters), length(parameters) == 3, all(is.finite(parameters)), all(parameters[1:2] > 0),
            parameters[3] >= 0)
  C <- parameters[1] * exp(-D / parameters[2])
  diag(C) <- diag(C) + parameters[3]
  sites$parameters <- parameters
  sites$inverse <- chol2inv(chol(C))
  sites
}

krige_field <- function(model, targets) {
  X <- model$coords
  stopifnot(is.matrix(targets), is.numeric(targets), nrow(targets) > 0,
            ncol(targets) == ncol(X), all(is.finite(targets)))
  b <- model$parameters
  cross <- matrix(0, nrow(X), nrow(targets))
  for (j in seq_len(nrow(targets))) {
    d <- sqrt(rowSums(sweep(X, 2, targets[j,], "-")^2))
    cross[, j] <- b[1] * exp(-d / b[2])
  }
  raw <- model$inverse %*% cross
  one <- rowSums(model$inverse)
  delta <- 1 - colSums(raw)
  W <- raw + outer(one, delta / sum(one))
  variance <- b[1] - colSums(cross * raw) + delta^2 / sum(one)
  list(mean = drop(crossprod(W, model$values)), variance = pmax(0, variance), weights = W)
}

spatial_cv <- function(coords, values, folds, tolerance = 1e-8) {
  stopifnot(length(folds) == length(values), !anyNA(folds), length(unique(folds)) > 1)
  s <- .sites(coords, values, tolerance)
  ids <- match(folds, unique(folds))
  if (any(vapply(split(ids, s$group), function(f)length(unique(f)) > 1, logical(1))))
    stop("near-duplicates span folds")
  pred <- baseline <- numeric(length(values))
  for (f in unique(ids)) {
    held <- ids == f
    m <- fit_field(coords[!held,, drop = FALSE], values[!held], tolerance)
    pred[held] <- krige_field(m, coords[held,, drop = FALSE])$mean
    baseline[held] <- mean(values[!held])
  }
  list(predictions = pred, rmse = sqrt(mean((pred - values)^2)), baseline = sqrt(mean((baseline - values)^2)))
}
