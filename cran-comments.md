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
* R 4.6.2 (release) on Windows via win-builder — 1 note
* R Under development (devel) on Linux and Windows via r-hub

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

## References

Delon, J. and Desolneux, A. (2020). A Wasserstein-type distance in
the space of Gaussian mixture models. *Journal of Mathematical Imaging
and Vision*, 62(9), 1360-1372.
