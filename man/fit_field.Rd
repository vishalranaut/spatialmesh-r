\name{fit_field}
\alias{fit_field}
\alias{krige_field}
\alias{spatial_cv}
\title{Ordinary Kriging with Spatial Holdout Diagnostics}
\description{Interpolate sensor fields with an exponential variogram, prediction variances and blocked validation.}
\usage{
fit_field(coords, values, tolerance = 1e-8, parameters = NULL)
krige_field(model, targets)
spatial_cv(coords, values, folds, tolerance = 1e-8)
}
\arguments{
  \item{coords}{Numeric matrix of finite site coordinates, one site per row.}
  \item{values}{Numeric vector with one reading per site.}
  \item{tolerance}{Nonnegative distance for grouping near-duplicates.}
  \item{parameters}{Optional numeric vector in order of partial sill, range and nugget. Sill and range must be positive.}
  \item{model}{Fitted kriging model.}
  \item{targets}{Matrix of prediction locations in the same coordinate system.}
  \item{folds}{Nonmissing vector of spatial region identifiers with at least two groups.}
}
\value{The model contains grouped sites, fitted parameters and an inverse covariance matrix. Predictions return means, variances and weights. Spatial validation returns held-out predictions, root mean squared error and mean-only baseline error.}
\details{Nearby sites are consolidated before fitting to reduce ill conditioning. Predictions target a latent field with unknown constant mean and independent measurement noise.}
\examples{
set.seed(7321)
sites <- matrix(runif(120), ncol = 2)
readings <- sin(4*sites[,1]) + sites[,2] + rnorm(60, sd = 0.1)
field <- fit_field(sites, readings)
krige_field(field, matrix(c(.25,.5), 1))$mean
spatial_cv(sites, readings, 1 + floor(4*sites[,1]))$rmse
}
