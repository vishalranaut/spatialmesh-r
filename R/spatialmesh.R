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

# For a fixed range the normalized sill and nugget solve a two-variable
# bounded least-squares problem. Check each edge as well as the interior.
.fit_components <- function(x, z, w) {
  sill <- c(1e-7, 50)
  nugget <- c(1e-8, 10)
  xm <- weighted.mean(x, w)
  zm <- weighted.mean(z, w)
  clamp <- function(v, bounds) pmin(bounds[2], pmax(bounds[1], v))
  slopes <- vapply(nugget, function(b) sum(w * x * (z - b)) / sum(w * x^2), 0)
  a <- c(sill, clamp(slopes, sill))
  b <- c(clamp(zm - sill * xm, nugget), nugget)
  spread <- sum(w * (x - xm)^2)
  if (spread > 0) {
    slope <- sum(w * (x - xm) * (z - zm)) / spread
    intercept <- zm - slope * xm
    if (slope >= sill[1] && slope <= sill[2] &&
        intercept >= nugget[1] && intercept <= nugget[2]) {
      a <- c(a, slope)
      b <- c(b, intercept)
    }
  }
  loss <- vapply(seq_along(a), function(i) sum(w * (a[i] * x + b[i] - z)^2), 0)
  i <- which.min(loss)
  list(sill = a[i], nugget = b[i], loss = loss[i])
}

.fit_variogram <- function(distance, y) {
  d <- distance[upper.tri(distance)]
  scale <- var(y)
  if (length(y) < 4 || !is.finite(scale) || scale <= 0 || any(!is.finite(d) | d <= 0))
    stop("need four distinct sites and variable readings")
  gamma <- outer(y, y, "-")^2 / 2
  gamma <- gamma[upper.tri(gamma)]
  bins <- unique(quantile(d, seq(0, 1, length.out = 11)))
  if (length(bins) < 4) stop("insufficient distance classes")
  group <- cut(d, bins, include.lowest = TRUE)
  h <- as.numeric(tapply(d, group, mean))
  emp <- as.numeric(tapply(gamma, group, mean))
  size <- as.numeric(table(group))
  used <- size > 0
  z <- emp[used] / scale
  w <- size[used]
  profile_at <- function(log_range) {
    x <- -expm1(-h[used] / exp(log_range))
    .fit_components(x, z, w)
  }
  objective <- function(t) profile_at(t)$loss
  grid <- seq(log(min(d) / 20), log(max(d) * 20), length.out = 49)
  losses <- vapply(grid, objective, 0)
  i <- which.min(losses)
  bounds <- grid[c(max(1, i - 1), min(length(grid), i + 1))]
  opt <- optimize(objective, bounds, tol = 1e-8)
  # Retain grid endpoints when the best fit is on a boundary.
  best <- if (opt$objective < losses[i]) opt$minimum else grid[i]
  fit <- profile_at(best)
  parameters <- c(fit$sill * scale, exp(best), fit$nugget * scale)
  list(parameters = parameters, bins = data.frame(distance = h, semivariance = emp, count = size))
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
