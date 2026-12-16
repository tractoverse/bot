# Changelog

## bot 0.1.0

- Initial CRAN submission.

- [`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)
  computes the Gaussian mixture optimal transport (GMM-OT) distance
  between two streamlines or two bundles. Bundle inputs return the
  matrix of pairwise distances between their constituent streamlines,
  consistent with
  [`dist()`](https://tractoverse.github.io/bot/reference/dist.md).

- [`dist()`](https://tractoverse.github.io/bot/reference/dist.md)
  computes pairwise GMM-OT distances within a bundle (or against a
  second bundle or streamline) and supports parallel computation over a
  ‘mizu’ pool.

- [`mean()`](https://rdrr.io/r/base/mean.html) computes the GMM-OT
  barycentric mean streamline of a bundle, using the fixed-point solver
  of `ot.gmm`.

- [`gmm_set()`](https://tractoverse.github.io/bot/reference/gmm_set.md)
  and
  [`gmm_view()`](https://tractoverse.github.io/bot/reference/gmm_view.md)
  store and extract per-point Gaussian mixture models on
  [`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
  objects.

- Computations rely on the Gaussian mixture module of the Python Optimal
  Transport (POT) library, accessed through ‘reticulate’ and imported
  lazily on first use.
