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
  ‘mizu’ pool. The pairwise map resolves each streamline’s resampled GMM
  view and batch arrays once per worker instead of once per pair, so the
  per-pair R-side assembly cost shrinks as the bundle grows.

- [`mean()`](https://rdrr.io/r/base/mean.html) computes the GMM-OT
  barycentric mean streamline of a bundle, using the fixed-point solver
  of `ot.gmm`. The pointwise barycenter solves are independent, so
  [`mean()`](https://rdrr.io/r/base/mean.html) also accepts a ‘mizu’
  pool and distributes them over it, scaling nearly linearly with the
  number of workers. All `P` pointwise barycenters are computed in one
  batched Python call (the point dimension is vectorised in the bundled
  `inst/python/gmm_ot.py`), about 10x faster than POT’s per-point
  solver, and the batch is bit-for-bit invariant to how the points are
  split across pool workers, so the parallel mean equals the sequential
  one exactly.

- [`gmm_set()`](https://tractoverse.github.io/bot/reference/gmm_set.md)
  and
  [`gmm_view()`](https://tractoverse.github.io/bot/reference/gmm_view.md)
  store and extract per-point Gaussian mixture models on
  [`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
  objects.

- Computations rely on the Gaussian mixture module of the Python Optimal
  Transport (POT) library, accessed through ‘reticulate’ and imported
  lazily on first use. Per-point squared GMM-OT losses are computed for
  all points of a streamline pair in one batched call (bundled
  `inst/python/gmm_ot.py`), matching `ot.gmm.gmm_ot_loss` numerically
  while avoiding one Python round trip per point. Inside the call, the
  per-point OT solves use POT’s low-level C solver
  (`ot.lp.emd_wrap.emd_c`) directly, bypassing the Python-side wrapper
  of `ot.lp.emd2` whose per-call overhead dominates on the small
  problems bot generates; the public `emd2` remains the fallback.
