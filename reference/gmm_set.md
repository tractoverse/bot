# Store per-point GMM parameters on a streamline

Stores the per-point Gaussian mixture models into the `@point_data` of a
[`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
using the scalar-wise storage convention of
[`gmm_view()`](https://tractoverse.github.io/bot/reference/gmm_view.md).
Means are *not* stored: the GMMs are centred at their point, so the mean
of each component is the point location itself.

## Usage

``` r
gmm_set(x, covs, w)
```

## Arguments

- x:

  A
  [`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
  whose `@point_data` will receive the `gmm_k`, `gmm_w_*` and `gmm_*_*`
  keys.

- covs:

  Either an array of shape `(P, K, 3, 3)`, a list of `P` matrices of
  shape `(K, 3, 3)`, or a list of `P` lists of `K` covariance matrices
  of shape `(3, 3)` (one covariance per component, per point).

- w:

  Either a matrix of shape `(P, K)`, a list of `P` numeric vectors of
  component weights, or a single numeric vector shared by all points.

## Value

A copy of `x` with the GMM parameters stored in `@point_data`. Since S7
objects are copy-on-modify, the result must be assigned, e.g.
`x <- gmm_set(x, covs, w)`.

## Examples

``` r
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
