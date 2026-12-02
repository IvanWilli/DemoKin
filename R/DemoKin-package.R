#' @keywords internal
#' @importFrom Rcpp sourceCpp
#' @importFrom Matrix sparseMatrix
#' @useDynLib DemoKin, .registration = TRUE
"_PACKAGE"

# The import from Matrix above loads the Matrix namespace together with DemoKin. Without
# it, dim(), nrow() and ncol() return NULL for the sparse matrices of the multi-stage data
# sets (class dgCMatrix) until some other code has loaded Matrix, and the first call to
# kin_multi_stage_time_variant_2sex() in a new session fails.

# column names used in dplyr/tidyr pipelines of the multi-stage output functions
utils::globalVariables(c("Sex", "age", "age_focal", "num", "stage", "value", "variable", "year"))
