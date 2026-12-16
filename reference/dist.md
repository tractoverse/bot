# Pairwise distances between GMM-valued streamlines

Computes the matrix of pairwise GMM optimal transport distances between
all streamlines of a bundle (or between a pair of streamlines / a
streamline and a bundle), using
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)
on every pair.

With a [mizu](https://shikokuchuo.net/mizu/) pool (see below), the
pairwise computations are distributed over the pool's R worker
processes; without one the computation runs sequentially in the calling
session.

For any input that is not a bot object (e.g. a numeric matrix or data
frame), the call is delegated to
[`stats::dist()`](https://rdrr.io/r/stats/dist.html), so attaching `bot`
does not mask the base function.

## Usage

``` r
dist(x, y = NULL, pool = NULL, ...)
```

## Arguments

- x:

  A
  [`fiber::bundle`](https://tractoverse.github.io/fiber/reference/bundle.html)
  (or a single
  [`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)).

- y:

  Optional. If given, the distances between `x` and `y` are computed
  (rectangular), otherwise within `x` (square symmetric). Both must
  carry per-point GMMs.

- pool:

  Optional. A mizu pool handle (see
  [`mizu::mizu_pool()`](https://shikokuchuo.net/mizu/reference/mizu_pool.html))
  whose R workers compute the pairwise distances in parallel. `NULL`
  (the default) runs sequentially. The workers must have `bot` installed
  (they re-resolve the Python bridge lazily; see
  [`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)),
  and the mizu package must be installed. Ignored (falling back to
  sequential) when mizu is not available.

- ...:

  Unused, for extensibility.

## Value

An object of class `dist` (like
[`stats::dist()`](https://rdrr.io/r/stats/dist.html)) when `y` is
missing, or a numeric matrix when `y` is given.

## Examples

``` r
if (FALSE) { # reticulate::py_available(initialize = FALSE) && reticulate::py_module_available("ot.gmm")
sl <- fiber::streamline(cbind(
  X = seq(0, 1, length.out = 8),
  Y = seq(0, 2, length.out = 8),
  Z = seq(0, 0.5, length.out = 8)
))
covs <- array(0, c(8, 2, 3, 3))
for (i in 1:8) {
  covs[i, 1, , ] <- diag(3)
  covs[i, 2, , ] <- 2 * diag(3)
}
sl <- gmm_set(sl, covs = covs, w = c(0.5, 0.5))
sl2 <- gmm_set(
  fiber::streamline(cbind(
    X = seq(0, 2, length.out = 8),
    Y = seq(0, 2, length.out = 8),
    Z = seq(0, 0.5, length.out = 8)
  )),
  covs = covs, w = c(0.5, 0.5)
)
b <- fiber::bundle(streamlines = list(sl, sl2))
dist(b)
}
```
