# Ordinary Kriging with Spatial Holdout Diagnostics

Nearby sites are consolidated before fitting to reduce ill conditioning. Predictions target a latent field with unknown constant mean and independent measurement noise.

## Fitting and prediction

Greedy groups use the first site in each group as a fixed anchor within a Euclidean tolerance. Coordinates and observations are averaged per group. Replicates have equal influence within a group. For the covariance model each grouped value is a single measurement with the same nugget. Anchor grouping is order dependent and does not imply transitive proximity.

The variogram fit bins positive pair distances by empirical quantiles. It minimizes count-weighted squared errors between the empirical semivariance and a nugget plus exponential curve. The range parameter is the distance for one e-fold of covariance decay. Fitted components have positive lower bounds. Known covariance parameters can instead be supplied explicitly.

For each candidate range the curve is linear in the sill and nugget. The solver divides semivariances by the sample variance, then evaluates the weighted least-squares solution and the best point on each of the four edges of the parameter box. This handles a flat curve even when the two coefficients cannot be separated. The normalized sill is bounded by `[1e-7, 50]` and the normalized nugget by `[1e-8, 10]`.

The range search evaluates 49 log-spaced points from one twentieth of the shortest pair distance to twenty times the longest. It refines the best neighborhood with a scalar search, keeping the better of the grid and refined fits. This avoids numerical differentiation. A narrow minimum between grid points could still be missed, and a solution at a bound can indicate weak identification.

A Cholesky solve enforces unit weight sums by a scalar correction. Variance includes mean estimation but excludes a fresh measurement error and parameter uncertainty. Dense factorization has cubic cost. Spatial validation withholds entire user-defined regions and refits the variogram. Keep near-duplicates within the same region. Coordinates must use a common projected distance scale.
