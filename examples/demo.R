library(spatialmesh)
set.seed(7321)
sites <- matrix(runif(120), ncol = 2)
readings <- sin(4 * sites[, 1]) + sites[, 2] + rnorm(60, sd = 0.1)
field <- fit_field(sites, readings)
krige_field(field, matrix(c(.25, .5), 1))$mean
spatial_cv(sites, readings, 1 + floor(4 * sites[, 1]))$rmse
