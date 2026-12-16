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
default the maximally-resampled grid is used. Further arguments in `...`
are unused and only kept for extensibility.

## Value

A
[`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
carrying the mean per-point GMMs in `@point_data`.

## See also

[`mean()`](https://rdrr.io/r/base/mean.html)
