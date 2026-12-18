# NA

## Reticulate packaging pattern (POT bridge)

- Declare Python deps with `reticulate::py_require("ot")` — but only in
  `.onLoad()` and only when
  `reticulate::py_available(initialize = FALSE)` is FALSE. In
  pre-initialized sessions (e.g. the Positron console), `py_require()`
  runs reticulate’s uv resolver against the active env and can spew a
  noisy “no versions of ot … Python: 3.13.18” dump (or fail load) even
  though the function is wrapped in tryCatch. Guarding on
  `py_available(initialize = FALSE)` skips it entirely there; fresh
  sessions still declare the dependency per the reticulate vignette.
- Do NOT import modules with
  `reticulate::import(..., delay_load = TRUE)` cached via `<<-` into the
  package namespace. `delay_load` only defers when Python is **not yet
  initialized**; in a pre-initialized console it imports eagerly and
  fails. And `<<-` to a namespace variable fails on locked namespaces
  (mizu workers: “cannot change value of locked binding”).
- Lazy resolver pattern (see R/python.R): a function `.gmm_py()` checks
  `reticulate::py_module_available("ot.gmm")` and raises a clear,
  actionable error (module name, `py_install("ot", ...)` hint, active
  Python path) instead of a bare ModuleNotFoundError; it caches the
  imported module in a private environment
  `.gmm_cache <- new.env(parent = emptyenv())` (safe under locked
  namespaces). Call sites use `.gmm_py()$gmm_ot_loss`,
  `.gmm_py()$gmm_barycenter_fixed_point`.

## Two-Python environment (this machine)

- The Positron console’s reticulate resolves to a uv-managed
  interpreter: `~/.cache/uv/archive-v0/mWekwpgcKe-cFWJC/bin/python`
  (Python **3.13.18**), which has **no `ot`**. `VIRTUAL_ENV` points at
  that env.
- The POT-capable interpreter is
  `/Users/stamm-a/.virtualenvs/positron/bin/python` (Python **3.15.3**).
  For actual distance computation (bash/Rscript or a fresh console), set
  `RETICULATE_PYTHON=/Users/stamm-a/.virtualenvs/positron/bin/python`
  before starting R.
- Package code must work in both: initialize lazily, error clearly when
  `ot` is missing, and never hard-pin an interpreter path.

## Testing notes

- `tinytest::test_package("bot")` runs the INSTALLED copy
  (`~/Library/R/arm64/4.6/library/bot`), not the source. Reinstall
  (`install.packages(".", repos=NULL, type="source")`) after every
  source change before testing.
- tinytest evaluates each top-level expression individually, so a
  top-level [`on.exit()`](https://rdrr.io/r/base/on.exit.html) fires
  immediately — wrap pool/cleanup in a function.
- mizu: `mizu_alive()` takes a channel, not a pool handle; pool worker
  count via `mizu::mizu_pool_info(pool)$workers` (a character vector);
  `mizu_map` passes scalar elements (not data-frame rows) to `.f`, so
  send streamlines as constant args and indices as the mapped input.
- Python-side: POT arg order
  `gmm_ot_loss(m_s, m_t, C_s, C_t, w_s, w_t)`; barycenter mutates init
  arrays, so copy inits; `lapply` results must be
  [`unname()`](https://rdrr.io/r/base/unname.html)d (named lists become
  Python dicts → KeyError).

## Response hygiene (token-limit stops)

- After a token-limit stop, the dead turn’s file contents are GONE:
  re-reading whole files to “restore context” causes the repeat stop.
  Freeze the design from notes, then read only the exact line range
  required for the immediate next edit — and stop reading as soon as
  that edit is fully specified.
