# spatialmesh-r

Interpolate sensor fields with an exponential variogram, prediction variances and blocked validation.

Nearby sites are consolidated before fitting to reduce ill conditioning. Predictions target a latent field with unknown constant mean and independent measurement noise.

![Estimated surface and prediction uncertainty](docs/example.png)

## Where is an interpolation least reliable?

Holding out four spatial strips in turn on a 180-site simulation yielded a root mean squared error of 0.364. Predicting each test location with the training mean gave 0.756.

This result comes from the seeded synthetic benchmark on R 4.5.0. The chart uses a separate reproducible demonstration.

## Try it locally

Use R 4.2 or later with PNG graphics support. All computations use packages bundled with R. From the repository root, run the following commands.

```sh
R CMD INSTALL .
Rscript --vanilla examples/demo.R
Rscript --vanilla examples/figure.R
```

```r
library(spatialmesh)
set.seed(7321)
sites <- matrix(runif(120), ncol = 2)
readings <- sin(4*sites[,1]) + sites[,2] + rnorm(60, sd = 0.1)
field <- fit_field(sites, readings)
krige_field(field, matrix(c(.25,.5), 1))$mean
spatial_cv(sites, readings, 1 + floor(4*sites[,1]))$rmse
```

The model contains grouped sites, fitted parameters and an inverse covariance matrix. Predictions return means, variances and weights. Spatial validation returns held-out predictions, root mean squared error and mean-only baseline error.

## API

- `fit_field(coords, values, tolerance = 1e-8, parameters = NULL)`
- `krige_field(model, targets)`
- `spatial_cv(coords, values, folds, tolerance = 1e-8)`

See [implementation notes](docs/design.md) for assumptions, costs and limitations. The [reference manual source](man/fit_field.Rd) documents each argument.

## Verification evidence

Compare weights to an independent augmented linear system. Verify predictions at noiseless sites, the variance of a symmetric two-site case and rejection of near-duplicates split across folds. See [property tests](tests/properties.R).

The [variogram tests](tests/variogram.R) repeat blocked validation on 80 and 180 sites, compare the fit to a reference curve, and check that changing the units of the readings preserves the range.

## Reproduce the checks

```sh
bash verify.sh
```

The script builds the source archive, checks it in a temporary directory, runs the example, and executes the [benchmark](benchmarks/measure.R). Numerical checks live in [tests/invariants.R](tests/invariants.R). Timings depend on the R build, hardware and system load.

Licensed under [Apache 2.0](LICENSE).
