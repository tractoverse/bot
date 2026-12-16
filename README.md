

<!-- README.md is generated from README.qmd. Please edit that file -->

# bot <a href="https://tractoverse.github.io/bot/"><img src="man/figures/logo.png" align="right" height="138" alt="bot website" /></a>

<!-- badges: start -->

[![R-CMD-check](https://github.com/tractoverse/bot/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/tractoverse/bot/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/tractoverse/bot/graph/badge.svg)](https://app.codecov.io/gh/tractoverse/bot)
[![pkgdown](https://github.com/tractoverse/bot/actions/workflows/pkgdown.yaml/badge.svg)](https://app.codecov.io/gh/tractoverse/bot)
<!-- badges: end -->

The goal of [**bot**](https://tractoverse.github.io/bot/) (**B**undle
**O**ptimal **T**ransport) is to implement statistical methods for
diffusion MRI tractography data, centered on optimal transport between
[`fiber`](https://tractoverse.github.io/fiber/) bundles.

**bot** is one member of the
[tractoverse](https://tractoverse.github.io/) family of packages.

## Installation

Install the latest released version from CRAN with:

``` r
install.packages("bot")
```

The development version can be installed from
[GitHub](https://github.com/) with:

``` r
# install.packages("remotes")
remotes::install_github("tractoverse/bot")
```

The GMM-OT computations call the Python Optimal Transport (POT) library
through ‘reticulate’ (see the
[bot-api](https://tractoverse.github.io/bot/articles/bot-api.html)
vignette for how to set this up).

## Bundle optimal transport

bot works with `fiber::streamline` and `fiber::bundle` objects that
carry a per-point Gaussian mixture model (GMM) in their `@point_data`
slot. Each GMM is centred at its streamline point, so the component
means are implicit: bot stores the component counts (`gmm_k`) and, for
each component, the weights (`gmm_w_<j>`) and the upper-triangular
entries of the covariance (`gmm_<ll>_<j>`).

- [`gmm_set()`](https://tractoverse.github.io/bot/reference/gmm_set.html)
  stores per-point GMMs on a streamline.
- [`gmm_view()`](https://tractoverse.github.io/bot/reference/gmm_view.html)
  extracts them as `ot.gmm`-shaped arrays (means, covariances, weights).

The distances between streamlines and bundles are computed with the
Gaussian mixture optimal transport distance of Delon and Desolneux,
using the `ot.gmm` module of the Python Optimal Transport (POT) library:

- [`gmm_distance(x, y)`](https://tractoverse.github.io/bot/reference/gmm_distance.html)
  returns the GMM-OT distance between two streamlines or bundles. Both
  inputs are resampled onto a common grid and the pointwise squared
  GMM-OT distance is integrated along the streamlines.
- [`dist(x)`](https://tractoverse.github.io/bot/reference/dist.html)
  returns the pairwise distance matrix (as a `dist` object) within a
  bundle, or the rectangular matrix against a second argument. A
  [mizu](https://shikokuchuo.net/mizu/) pool can be passed to
  parallelise the pairwise computations.

Statistical summaries:

- [`mean(x)`](https://tractoverse.github.io/bot/reference/mean-fiber-bundle-method.html)
  returns the mean streamline of a bundle: the pointwise mean locations
  and, at each point, the GMM-OT barycenter of the per-point GMMs
  (`ot.gmm.gmm_barycenter_fixed_point`).

## Example

``` r
library(bot)

# a streamline with one 2-component GMM per point
sl <- fiber::streamline(cbind(
  X = seq(0, 1, length.out = 10),
  Y = seq(0, 2, length.out = 10),
  Z = seq(0, 0.5, length.out = 10)
))
covs <- array(0, c(10, 2, 3, 3))
w <- matrix(0, 10, 2)
for (i in 1:10) {
  covs[i, 1, , ] <- diag(3)
  covs[i, 2, , ] <- 2 * diag(3)
  w[i, ] <- c(0.5, 0.5)
}
sl <- gmm_set(sl, covs = covs, w = w)

# distance between two streamlines (or bundles)
d <- gmm_distance(sl, sl)
d

# pairwise distances within a bundle
b <- fiber::bundle(streamlines = list(sl, sl))
dist(b)

# mean streamline of a bundle
m <- mean(b)
```

## Status

**bot** is under active development (v0.1.0). The core API — GMM
storage, distances and the bundle mean — is implemented and tested;
clustering and other statistical methods are planned.

## License

**bot** is released under the [MIT license](LICENSE). A license audit of
the release tarball confirmed that no third-party code is bundled with
the package: R and Python dependencies (e.g. the Python Optimal
Transport library and ‘numpy’) are called at runtime through
‘reticulate’ and never shipped, so they do not constrain the MIT
license.
