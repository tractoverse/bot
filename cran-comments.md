## R CMD check results

0 errors | 0 warnings | 0 notes

Checked on:
* R version 4.6.2 (macOS arm64)
* R devel / release / oldrel on Ubuntu and Windows via GitHub Actions

## Dependencies

`bot` computes distances and barycenters with the Gaussian mixture
module (`ot.gmm`) of the Python Optimal Transport (POT) library,
accessed through 'reticulate'. The Python module is imported lazily on
first use and is only required at run time. Examples and vignettes
that need it are guarded by
`reticulate::py_module_available("ot.gmm")` and skip their
computation when POT is not installed. `gmm_set()` and `gmm_view()`,
which only touch the storage of GMM parameters, run without Python.

## References

Delon, J. and Desolneux, A. (2020). A Wasserstein-type distance in
the space of Gaussian mixture models. *Journal of Mathematical Imaging
and Vision*, 62(9), 1360-1372.
