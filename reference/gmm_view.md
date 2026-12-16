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

## Examples

``` r
# a streamline with one 2-component GMM per point (distinct covariances)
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
gmm_view(sl)
#> $means
#>              X         Y          Z
#> [1,] 0.0000000 0.0000000 0.00000000
#> [2,] 0.1428571 0.2857143 0.07142857
#> [3,] 0.2857143 0.5714286 0.14285714
#> [4,] 0.4285714 0.8571429 0.21428571
#> [5,] 0.5714286 1.1428571 0.28571429
#> [6,] 0.7142857 1.4285714 0.35714286
#> [7,] 0.8571429 1.7142857 0.42857143
#> [8,] 1.0000000 2.0000000 0.50000000
#> 
#> $covs
#> $covs[[1]]
#> , , 1
#> 
#>      [,1] [,2] [,3]
#> [1,]    1    0    0
#> [2,]    2    0    0
#> 
#> , , 2
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    1    0
#> [2,]    0    2    0
#> 
#> , , 3
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    0    1
#> [2,]    0    0    2
#> 
#> 
#> $covs[[2]]
#> , , 1
#> 
#>      [,1] [,2] [,3]
#> [1,]    1    0    0
#> [2,]    2    0    0
#> 
#> , , 2
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    1    0
#> [2,]    0    2    0
#> 
#> , , 3
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    0    1
#> [2,]    0    0    2
#> 
#> 
#> $covs[[3]]
#> , , 1
#> 
#>      [,1] [,2] [,3]
#> [1,]    1    0    0
#> [2,]    2    0    0
#> 
#> , , 2
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    1    0
#> [2,]    0    2    0
#> 
#> , , 3
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    0    1
#> [2,]    0    0    2
#> 
#> 
#> $covs[[4]]
#> , , 1
#> 
#>      [,1] [,2] [,3]
#> [1,]    1    0    0
#> [2,]    2    0    0
#> 
#> , , 2
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    1    0
#> [2,]    0    2    0
#> 
#> , , 3
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    0    1
#> [2,]    0    0    2
#> 
#> 
#> $covs[[5]]
#> , , 1
#> 
#>      [,1] [,2] [,3]
#> [1,]    1    0    0
#> [2,]    2    0    0
#> 
#> , , 2
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    1    0
#> [2,]    0    2    0
#> 
#> , , 3
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    0    1
#> [2,]    0    0    2
#> 
#> 
#> $covs[[6]]
#> , , 1
#> 
#>      [,1] [,2] [,3]
#> [1,]    1    0    0
#> [2,]    2    0    0
#> 
#> , , 2
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    1    0
#> [2,]    0    2    0
#> 
#> , , 3
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    0    1
#> [2,]    0    0    2
#> 
#> 
#> $covs[[7]]
#> , , 1
#> 
#>      [,1] [,2] [,3]
#> [1,]    1    0    0
#> [2,]    2    0    0
#> 
#> , , 2
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    1    0
#> [2,]    0    2    0
#> 
#> , , 3
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    0    1
#> [2,]    0    0    2
#> 
#> 
#> $covs[[8]]
#> , , 1
#> 
#>      [,1] [,2] [,3]
#> [1,]    1    0    0
#> [2,]    2    0    0
#> 
#> , , 2
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    1    0
#> [2,]    0    2    0
#> 
#> , , 3
#> 
#>      [,1] [,2] [,3]
#> [1,]    0    0    1
#> [2,]    0    0    2
#> 
#> 
#> 
#> $w
#> $w[[1]]
#> [1] 0.5 0.5
#> 
#> $w[[2]]
#> [1] 0.5 0.5
#> 
#> $w[[3]]
#> [1] 0.5 0.5
#> 
#> $w[[4]]
#> [1] 0.5 0.5
#> 
#> $w[[5]]
#> [1] 0.5 0.5
#> 
#> $w[[6]]
#> [1] 0.5 0.5
#> 
#> $w[[7]]
#> [1] 0.5 0.5
#> 
#> $w[[8]]
#> [1] 0.5 0.5
#> 
#> 
```
