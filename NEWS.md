# nullranges 1.21.2

* `bootRanges()` and `matchRanges()` now use compiled C code by
  default, for faster block bootstrapping and covariate matching
  (contributed by Jacob Schreiber via the auto-optimize tool).
  Results and the random number stream are the same as the R code,
  so seeded results are unchanged. Set `compiledCode = FALSE` to run
  the R code only. Inputs the compiled code does not support run the
  R code automatically.
* The package now contains compiled code. On Linux and Windows the
  compiled code can use multiple threads via OpenMP, following
  `data.table::getDTthreads()`, and it uses one thread inside forked
  processes (e.g. `mclapply`).
* The fast path for `matchRanges(method = "rejection")` now works
  with ks >= 1.15.3 and KernSmooth >= 2.23-26 instead of only
  exactly ks 1.15.3 and KernSmooth 2.23-27.

# nullranges 1.19.2

* Trimming boot vignette 

# nullranges 1.13.1

* Removing unevaluated code in vignette

# nullranges 1.5.19

* Remove speedglm dependency as it was removed from CRAN
  (April 2023).

# nullranges 1.1.13

* Bug fix that allows nearest matching method to handle
  categorical (or categorical-like) covariates.

# nullranges 1.1.4

* Needed to drop features that have 0 width after trimming in
  bootRanges.
* Made the validity test for bootRanges only look for iter.

# nullranges 1.1.1

* Change to `factor-Rle` output for `bootRanges` to simplify
  the downstream plyranges.

# nullranges 1.0.0

* `nullranges` is released on Bioconductor! the package offers
  the creation of null genomic feature sets, either through
  sampling from a pool in order to match covariates with a 
  particular focal set, or via block bootstrapping of 
  features optionally with respect to a genome segmentation.
  Critically, nullranges is designed as a modular package,
  solely for the purpose of generating null feature sets, 
  and to be used in conjunction with another package for
  calculating overlaps, such as `GenomicRanges` or `plyranges`.
  Let us know your comments, suggestions or feedback on
  Bioconductor support site or through GitHub Issues.
