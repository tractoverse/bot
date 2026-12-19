## Resubmission

This is a resubmission of v0.1.0. In response to the incoming-feasibility
check on win-builder (`r-devel-linux-x86_64-debian-gcc`), I have fixed the
following NOTE from `R CMD check`:

* `Rd contents`: `mean-fiber-bundle-method.Rd` documented `\arguments`
  without a corresponding `\usage`. The method help page carries
  `@usage NULL` (its `\usage` is supplied by the base `mean()` generic), so
  the per-method `@param` documentation has been folded into the
  `\description`. The page now contains only `\description`, `\value`,
  `\seealso`, and `\examples`.

## R CMD check results

0 errors | 0 warnings | 1 note

The note is the standard new-submission note from the CRAN incoming
feasibility check on Windows:

> Possibly misspelled words in DESCRIPTION:
>   GMM (7:59, 11:46, 12:26)
>   barycenters (8:19)
>   barycentric (12:33)
>   tractography (10:48)

These are domain terms of the package (Gaussian mixture model, GMM;
diffusion MRI tractography).

Checked on:
* R version 4.6.2 (macOS arm64) — 0 errors, 0 warnings, 0 notes
* R devel / release / oldrel on Ubuntu and Windows via GitHub Actions
* R Under development (devel) on Windows via win-builder — 1 note
* R Under development (devel) on Debian (flavor
  `r-devel-linux-x86_64-debian-gcc`) via win-builder — 1 note (the
  `Rd contents` note fixed in this resubmission)
* R 4.6.2 (release) on Windows via win-builder — 1 note
* R Under development (devel) on Linux and Windows via r-hub
* r-hub v2: all 36 platforms - 0 errors, 0 warnings, 0 notes

## Dependencies

`bot` computes distances and barycenters with the Gaussian mixture
module (`ot.gmm`) of the Python Optimal Transport (POT) library,
accessed through 'reticulate'. The Python module is imported lazily on
first use and is only required at run time. Examples and vignettes
that need it are guarded by `reticulate::py_module_available("ot.gmm")`
(short-circuited on `py_available(initialize = FALSE)` in examples, so
a fresh R session skips them without initializing Python) and skip
their computation when POT is not installed. `gmm_set()` and
`gmm_view()`, which only touch the storage of GMM parameters, run
without Python.

## Tooling notes

Two r-hub checks are inapplicable to this pure-R package and report
tooling artifacts rather than code problems:

- **rchk** analyzes compiled code for PROTECT imbalance. `bot` ships
  no compiled code (no `src/`, no `NeedsCompilation`), so the rchk
  checker fails with "bcheck output file does not exist" because there
  is no `bot.so` to analyze. The failure is in the tooling assumption,
  not in the package.
- **valgrind** reports 20 "possibly lost" leak records during the test
  run, all tracing into the Python interpreter embedded by 'reticulate'
  (its event-loop thread's TLS allocations and `libpython3.13.so`
  internals), with zero "definitely lost" bytes. The `R --vanilla`
  baseline is clean, and the ASAN/UBSAN r-hub platforms
  (`gcc-asan`, `clang-asan`, `clang-ubsan`) pass with no findings.

## References

Delon, J. and Desolneux, A. (2020). A Wasserstein-type distance in
the space of Gaussian mixture models. *Journal of Mathematical Imaging
and Vision*, 62(9), 1360-1372.
