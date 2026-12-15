## VIASH START
meta <- list(resources_dir = "src/reporting/render_report")
## VIASH END

# Resource values are lists, with a NULL for each missing value (e.g. [null, null]
# in the JSON when the trace has no values for any process of a workflow). All
# missing values should give NA, instead of -Inf for max() or 0 for sum().
source(file.path(meta$resources_dir, "report-functions.R"))

check <- function(values, fun, expected) {
  result <- summarise_resource(values, fun)
  if (!identical(result, expected)) {
    stop(
      "Expected ", deparse(expected), ", got ", deparse(result),
      " for ", deparse(values)
    )
  }
}

cat(">> Check summarise_resource()\n")
check(list(), sum, NA_real_)
check(list(NULL, NULL), max, NA_real_)
check(list(NULL, NULL), sum, NA_real_)
check(list(NA_real_), mean, NA_real_)
check(list(5), mean, 5)
check(list(1, NULL, 2), sum, 3)
check(list(1, NULL, 2), max, 2)

cat("All checks succeeded!\n")
