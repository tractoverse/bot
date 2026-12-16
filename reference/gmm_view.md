# View the per-point GMM parameters of a streamline

Extracts the per-point Gaussian mixture models stored in a streamline
and returns them as arrays suitable for the `ot.gmm` module of the
Python Optimal Transport library: `$means` `(P, 3)`, `$covs`
`(P, K, 3, 3)`, `$w` `(P, K)`, where `K` is the (fixed) storage width.

With `drop_zeros = TRUE`, the zero-padded components beyond each point's
`gmm_k` are removed and `$covs` / `$w` become lists (one entry per
point, with `k[i]` components each), the form expected by
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md).

## Usage

``` r
gmm_view(x, drop_zeros = TRUE)
```

## Arguments

- x:

  A
  [`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
  storing per-point GMMs (key `gmm_k` plus the `gmm_w_*`, `gmm_*_*`
  scalar-wise keys in `@point_data`).

- drop_zeros:

  Logical. If `TRUE` (default) the zero-padded components beyond each
  point's `gmm_k` are dropped.

## Value

A named list with elements `means` (matrix), `covs` and `w`.
