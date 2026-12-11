# proj() builds paths from the project root, because testthat changes the working directory.
root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
proj <- function(...) file.path(root, ...)

source(proj("R", "params.R"))
# sim_helpers.R looks for `params` in the global environment
assign("params", load_params(proj("params.yaml")), envir = globalenv())
source(proj("R", "sim_helpers.R"))
