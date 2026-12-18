# [`mean()`](https://rdrr.io/r/base/mean.html) method for `bundle` objects

Returns the mean streamline of a bundle, where the mean is computed
point-wise with the GMM optimal transport barycenter (ot.gmm's
`gmm_barycenter_fixed_point`).

The mean is aligned to the maximally-resampled grid: every streamline is
resampled to `P = max(n_points(s))` points, the mean point path is the
arithmetic mean of the resampled coordinates, and at each point the
per-point GMMs are averaged with the GMM-OT barycenter. The barycenter
is initialised from the GMM of the streamline closest (in GMM-OT
distance) to the mean point path.

`x` must be a
[`fiber::bundle`](https://tractoverse.github.io/fiber/reference/bundle.html)
of GMM-valued streamlines. The optional `n_points` forces every
streamline onto exactly this many points before the mean is computed; by
default the maximally-resampled grid is used.

With a [mizu](https://shikokuchuo.net/mizu/) pool (see below), the
pointwise barycenters are distributed over the pool's R worker
processes; without one (the default) they run sequentially in the
calling session. Workers must have `bot` installed; they re-resolve the
Python bridge lazily (see
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)).
Further arguments in `...` are unused and only kept for extensibility.

## Arguments

- pool:

  Optional. A mizu pool handle (see
  [`mizu::mizu_pool()`](https://shikokuchuo.net/mizu/reference/mizu_pool.html))
  whose R workers compute the per-point barycenters in parallel. `NULL`
  (the default) runs sequentially. Ignored (falling back to sequential)
  when mizu is not available.

## Value

A
[`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
carrying the mean per-point GMMs in `@point_data`.

## See also

[`mean()`](https://rdrr.io/r/base/mean.html)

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
m <- mean(fiber::bundle(streamlines = list(sl, sl2)))
m
}
```
