# DemoKin 1.0.0

* Added a `NEWS.md` file to track changes to the package.
* Change stable/non-stable references to time varying/non-varying rates.
* Add multi-state process.

# DemoKin 1.0.1

* Submitted to CRAN
* Death counts are placed in the age where Focal experience the death.
* Aggregated kin types are allowed (`s` for older and younger sisters, for example).

# DemoKin 1.0.2

* Added the Two sex multi-state time-varying framework. 

# DemoKin 1.0.3

* Website
* Archive CRAN
* Typos

# DemoKin 1.1.0

* New argument `fast` (default `FALSE`) in `kin()`, `kin2sex()`, `kin_multi_stage()`,
  `kin_multi_stage_time_variant_2sex()`, the six `kin_time_*()` engines and the three
  `timevarying_kin*()` one-step projectors. With `fast = TRUE` the projections run in
  compiled C++ code and the output tables are built directly; the result is identical to
  `fast = FALSE` (same values, columns, row order and classes), typically 5 to 200 times
  faster. The R implementation run by default is unchanged. Equivalence is checked in the
  test suite and on a 46-scenario harness (`dev/equivalence/`).
* The package now contains compiled code (`Rcpp` in Imports and LinkingTo), so installing
  from source needs a C++ compiler (Rtools on Windows, Xcode command line tools on macOS).

# DemoKin 1.2.0

* `fast = TRUE` is now the default in `kin()`, `kin2sex()`, `kin_multi_stage()`,
  `kin_multi_stage_time_variant_2sex()`, the six `kin_time_*()` engines and the three
  `timevarying_kin*()` one-step projectors: the models run through the C++ implementation
  added in version 1.1.0. Results do not change, because both implementations return an
  identical object. The original R code is unchanged and runs with `fast = FALSE`.
* The Singapore data by age and education (`U_mat_fem_edu`, `U_mat_male_edu`,
  `F_mat_fem_edu`, `F_mat_male_edu`, `T_mat_fem_edu`, `T_mat_male_edu`) were rebuilt from
  the Wittgenstein Centre Human Capital Data Explorer, version 3, scenario SSP2 with zero
  migration (SSP2-ZM). The previous transition matrices were wrongly built: a cohort of girls
  projected through the 2020 matrices ended with about 3% post-secondary education, against
  about 88% with the new data. The previous survival data came from version 2 of the same
  source. Names, structure and dimensions are the same as before, so existing code runs
  unchanged, but results that use these data change. The script that builds the data is in
  `data-raw/`.
* The Slovak data by age and parity (`svk_pxs`, `svk_fxs`, `svk_Hxs`, `svk_Uxs`,
  `kin_svk1990_caswell2020`) are for 1980, not 1990 as the help pages said. Only the
  documentation changes; the name `kin_svk1990_caswell2020` is kept (#59). Thanks to Daniel
  Devolder for reporting it.
* Fixed: the first call to `kin_multi_stage_time_variant_2sex()` in a new R session failed
  with sparse-matrix inputs (such as the UK and Singapore data sets) unless the Matrix
  package had been loaded. DemoKin now loads the Matrix namespace itself.
* Documentation: help page for `Male_parity_fert_list_UK`, argument `output_year_last` of
  `kin()` and `kin2sex()`, and broken links in the help pages of the multi-stage functions.
  The parity example of the two-sex multi-stage vignette is now run when the vignette is
  built.
