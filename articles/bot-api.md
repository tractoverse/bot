# The bot API in detail

This vignette is for developers and power users. It describes the API
surface of **bot**, the storage convention behind the scenes, and the
design decisions (the S7 generic dispatch, the lazy Python bridge, and
the mizu parallelism path).

## API surface

bot exports four functions.

| Function | Purpose |
|----|----|
| [`gmm_set()`](https://tractoverse.github.io/bot/reference/gmm_set.md) | store per-point GMMs on a [`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html) |
| [`gmm_view()`](https://tractoverse.github.io/bot/reference/gmm_view.md) | extract per-point GMMs as `ot.gmm`-shaped arrays |
| [`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md) | GMM-OT distance between streamlines or bundles |
| [`dist()`](https://tractoverse.github.io/bot/reference/dist.md) | pairwise GMM-OT distances (a `dist` generic) |

plus an S7 method on
[`mean()`](https://tractoverse.github.io/bot/reference/mean-fiber-bundle-method.md)
for
[`fiber::bundle`](https://tractoverse.github.io/fiber/reference/bundle.html),
returning the GMM-OT barycentric mean streamline.

## The storage convention

A
[`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
stores per-point data in `@point_data`, whose entries must be numeric
vectors of length `nrow(@points)`. bot stores the GMM parameters
*scalar-wise*: one vector of pointwise scalars per (component,
parameter) key.

For a streamline with `P` points and a maximum of `K` components:

- `gmm_k` — numeric vector of length `P`: the number of components of
  the GMM at each point;
- `gmm_w_<j>` — the weight of component `j` at every point (`j = 1..K`);
- `gmm_<ll>_<j>` — the upper-triangular entries of the covariance of
  component `j` at every point; `ll` runs over `11, 12, 13, 22, 23, 33`.

The component **means** are not stored: every GMM is centred at its
point location, so the mean of component `j` at point `i` is the
location `points[i, ]` itself.

`K` is the maximum number of components over the points of the
streamline. Points with fewer components store `0` weight and a zero
covariance past `gmm_k[i]`, and `K` is inferred from the number of
`gmm_w_*` keys rather than stored. This keeps the representation regular
(which is what makes
[`fiber::reparametrize()`](https://tractoverse.github.io/fiber/reference/reparametrize.html)
work: linear interpolation of each scalar-wise vector).

[`gmm_set()`](https://tractoverse.github.io/bot/reference/gmm_set.md)
normalises its flexible inputs (a `(P, K, 3, 3)` array, a list of
per-point matrices, or a list of lists of covariance matrices; weights
as a `(P, K)` matrix, a list of per-point vectors, or a single shared
vector) into this scalar-wise layout.
[`gmm_view()`](https://tractoverse.github.io/bot/reference/gmm_view.md)
reverses the operation and, with `drop_zeros = TRUE` (the default),
returns the `$covs` and `$w` as per-point *lists* with `k[i]` components
each — the ragged form
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)
expects.

## The `dist` S7 generic

[`dist()`](https://tractoverse.github.io/bot/reference/dist.md) is an S7
generic that dispatches on the first argument:

``` r

dist <- S7::new_generic("dist", "x", function(x, y = NULL, pool = NULL, ...) {
  S7::S7_dispatch()
})
```

There are three methods:

- `dist(fiber::bundle)` — the square symmetric `dist` object within a
  bundle (`y` missing), or the rectangular matrix against `y`;
- `dist(fiber::streamline)` — `0` for a streamline against itself,
  otherwise the rectangular matrix against `y`;
- `dist(S7::class_any)` — **the fallback**. Base
  [`stats::dist`](https://rdrr.io/r/stats/dist.html) is a plain
  function, not an S3 generic, so S7 cannot register methods on it
  directly; without the fallback, attaching `bot` would shadow
  [`stats::dist`](https://rdrr.io/r/stats/dist.html) and break
  `dist(matrix(...))`. The `class_any` method simply delegates to
  `stats::dist(x, ...)`, so base behaviour is preserved for any non-bot
  object (matrices, data frames, …).

The rectangular case (`y` given) computes the matrix of pairwise
distances between the streamlines of `x` and those of `y`; the square
case exploits symmetry and only computes the lower triangle.

## The lazy Python bridge

The heavy lifting is done by the Gaussian mixture module of the Python
Optimal Transport (POT) library, `ot.gmm`, accessed through reticulate.
bot imports it *lazily on first use* and caches the module handle in a
private environment:

``` r

.gmm_cache <- new.env(parent = emptyenv())

.gmm_py <- function() {
  if (is.null(.gmm_cache$ot_gmm)) {
    if (!reticulate::py_module_available("ot.gmm")) {
      stop("bot requires the Python 'ot' module (POT) ...")
    }
    .gmm_cache$ot_gmm <- reticulate::import("ot.gmm", convert = TRUE)
  }
  .gmm_cache$ot_gmm
}
```

Three design points:

1.  **Laziness.** The package is loadable and documentable even when
    `ot` is missing or Python is already initialized to an environment
    without it. A `delay_load = TRUE` import at load time would *not*
    help: reticulate’s delay only defers when Python is not yet
    initialized, and fails eagerly in a pre-initialized console.
2.  **The cache environment.** The imported module is stored in an
    environment rather than a namespace binding, so it stays assignable
    even from code running in a *locked* namespace — e.g. on a mizu
    worker, where `x <<- ...` on a namespace variable errors with
    “cannot change value of locked binding”.
3.  **Actionable errors.** When `ot` is missing, the error names the
    module, suggests `reticulate::py_install("ot", ...)`, and reports
    the active Python interpreter — not a bare `ModuleNotFoundError`.

The Python dependency is declared with `reticulate::py_require("ot")` in
`.onLoad()` — using the PyPI distribution name `"POT"`-equivalent
`"ot"`, not the module name — but only when Python is not already
initialized, to avoid reticulate’s uv resolver spewing in
pre-initialized sessions.

Two more bridge helpers matter:

- `.as_py()` converts an R vector/matrix/array to a *writable* numpy
  `float64` array. POT’s backend requires numpy arrays of a common type,
  and the barycenter solver mutates its init arrays in place, so plain
  [`reticulate::np_array()`](https://rstudio.github.io/reticulate/reference/np_array.html)
  (which may be read-only) is wrapped in `numpy.copy()`.
- The barycenter path (`ot.gmm.gmm_barycenter_fixed_point`) requires the
  input GMM list to be [`unname()`](https://rdrr.io/r/base/unname.html)d
  — named R lists become Python dicts on conversion, which breaks POT’s
  list indexing with a `KeyError`.

## The distance computation

`gmm_distance(x, y)` between two streamlines:

1.  resamples both streamlines onto a common grid of
    `P = max(n_points(x), n_points(y))` points via
    [`fiber::reparametrize()`](https://tractoverse.github.io/fiber/reference/reparametrize.html)
    (interpolating every scalar-wise `@point_data` vector along the
    arc-length grid), fixing up `gmm_k` after interpolation;
2.  assembles the per-point GMMs of both streamlines into zero-padded
    `(P, K, 3)`, `(P, K, 3, 3)` and `(P, K)` arrays and computes the
    squared GMM-OT distance between each pair of per-point GMMs in one
    **batched** Python call (see
    [below](#batched-python-calls-and-the-gil));
3.  integrates the pointwise squared distances with the trapezoidal rule
    on the symmetric arc-length weights, and takes the square root.

When at least one input is a bundle,
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)
returns `dist(x, y)` — the pairwise matrix — instead of a scalar.

## Batched Python calls and the GIL

Each `ot.gmm.gmm_ot_loss` evaluation is a single-point computation.
Calling it once per arc-length position would make
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)
pay `P` R→Python round trips per streamline pair, each crossing the
reticulate bridge and acquiring Python’s Global Interpreter Lock (GIL).
bot instead ships a small bundled module, `inst/python/gmm_ot.py`, whose
`batched_gmm_ot_loss()` computes the per-point losses for all `P`
positions of a pair in one call:

- the per-point GMM parameters arrive as zero-padded `(P, K, 3)`,
  `(P, K, 3, 3)` and `(P, K)` float64 arrays (see [The distance
  computation](#the-distance-computation)), so the endpoint conversion
  is a single contiguous copy per array rather than `P` per-point
  copies;
- the per-point matrix square-root and the D matrix
  (`max(tr C_s + tr C_t - 2 tr C, 0)`, the [Gaussian Bures-Wasserstein
  term](https://arxiv.org/abs/2005.13515)) are vectorised with `numpy`
  (`einsum` over the trailing `(3, 3)` axes), and the [OT
  solves](https://pythonot.github.io/) run in a loop inside Python;
- the resulting `(P,)` vector of squared losses is returned in one round
  trip, which R integrates with the trapezoidal rule.

Two details are worth knowing about the loop:

- **It bypasses the GIL as much as the solver allows.** POT’s public
  `ot.lp.emd2()` wraps the C network-simplex solver with Python-side
  housekeeping (backend dispatch, marginal checks, active-subset
  filtering, dual centering), and that per-call wrapper overhead is pure
  GIL-serialized cost — measured at ~13x the solve itself on the small
  `(k, k)` problems bot generates. bot therefore calls the low-level C
  entry point `ot.lp.emd_wrap.emd_c()` directly, skipping the wrapper.
  It is a private POT implementation detail, so the bundled module
  imports it defensively and falls back to `emd2()` when it is
  unavailable. The results are identical (same C solver; the switch is
  pinned by the regression test).
- The batched call is numerically identical to looping over
  `ot.gmm.gmm_ot_loss` per point (the equality is pinned by a regression
  test), but removes `P - 1` of every `P` round trips.

Two consequences are worth understanding:

1.  **CRAN/no-POT environments still degrade gracefully.** The bundled
    module imports `ot.lp.emd2` (and uses the low-level `emd_c` only
    when importable), so the same lazy resolver and the same actionable
    “install the Python `ot` module” error apply — the batched path does
    not add a new hard dependency. (See [The lazy Python
    bridge](#the-lazy-python-bridge).)
2.  **The GIL caps parallelism, not correctness.** Python threads (and
    processes sharing one interpreter) are serialized on the GIL, so the
    batched call — like any per-pair compute — cannot be sped up by
    adding Python-side threads. bot parallelises *across pairs* with
    mizu workers, each running its own Python interpreter, so the GIL is
    per-worker and the workers scale independently (see [The mizu
    path](#the-mizu-path)). Inside a pair the goal is a different one:
    keep the GIL-serialized fraction small, which is exactly what the
    `emd_c()` shortcut above does (a per-point solve is one C call with
    no Python wrapper in between). The batching still helps mizu: each
    worker now spends its time on vectorised numpy work per pair instead
    of `P` small round trips, so the fixed per-call overhead the pool
    must hide is smaller and per-worker efficiency is higher.

## The mizu path

[`dist()`](https://tractoverse.github.io/bot/reference/dist.md) accepts
a `pool` argument: a mizu pool handle whose R workers compute the
pairwise distances in parallel. The pairwise (i, j) index pairs are
mapped over the pool with
[`mizu::mizu_map()`](https://shikokuchuo.net/mizu/reference/mizu_map.html),
the streamlines travelling as constant arguments and the indices as the
mapped input:

``` r

f <- function(k, Sx, Sy) {
  bot::gmm_distance(Sx[[pairs[k, 1L]]], Sy[[pairs[k, 2L]]])
}
handle <- mizu::mizu_map(pool, seq_len(nrow(pairs)), f,
                         Sx = Sx, Sy = Sy, .template = numeric(1L),
                         .n_chunks = nrow(pairs))
mizu::mizu_collect(handle)
```

Notes:

- Each pair is one [batched](#batched-python-calls-and-the-gil) Python
  call, so the per-task compute on a worker is a single vectorised numpy
  block rather than `P` small round trips — the overhead the pool must
  hide is small (see also
  [bot-benchmark](https://tractoverse.github.io/bot/articles/bot-benchmark.qmd)).
- The workers run **R**, not Python: each worker import-`bot` lazily,
  resolves `ot.gmm` through reticulate, and re-uses the shared Python/R
  bridge. mizu’s Python interop (`mizu_py_launcher()`) is not used,
  because only vectors and strings cross its payload protocol, and bot
  needs to ship whole walks of GMM arrays through the bridge.
- Without a pool (or when mizu is unavailable) the computation runs
  sequentially in the calling session.
- Synchronization: square distances use the lower triangle only, so a
  bundle of `S` streamlines submits `S * (S - 1) / 2` tasks; rectangular
  distances submit `length(Sx) * length(Sy)`.

See
[bot-benchmark](https://tractoverse.github.io/bot/articles/bot-benchmark.qmd)
for a realistic timing comparison with and without a pool.

## Extending

Because `dist` and `mean` are S7 generics, they can be extended by
registering new methods on other S7 classes (e.g. a future
[`fiber::bundle_set`](https://tractoverse.github.io/fiber/reference/bundle_set.html)
class), as long as those objects carry per-point GMMs in the scalar-wise
convention above. The exported surface is deliberately small: everything
else lives in internal helpers that assume the storage convention, so
extending the *data* model is the supported hook, not the function list.

## Notes for CRAN

- [`gmm_set()`](https://tractoverse.github.io/bot/reference/gmm_set.md)
  and
  [`gmm_view()`](https://tractoverse.github.io/bot/reference/gmm_view.md)
  run entirely in R and need no Python.
- [`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md),
  [`dist()`](https://tractoverse.github.io/bot/reference/dist.md) and
  [`mean()`](https://rdrr.io/r/base/mean.html) need `ot.gmm` at run
  time; their examples are guarded by
  `reticulate::py_module_available("ot.gmm")` so they are skipped when
  POT is not installed.
