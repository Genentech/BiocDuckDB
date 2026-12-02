### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Conditions that BiocDuckDB signals
###
### Every condition that this package builds on purpose has one of two root
### classes, so that a caller can catch all of them with one handler:
###
###   biocduckdb_error    biocduckdb_manifest_error, biocduckdb_resource_error
###                       (and its biocduckdb_stamp_error), biocduckdb_overwrite_error
###   biocduckdb_warning  biocduckdb_format_warning, biocduckdb_stamp_warning,
###                       biocduckdb_lossy_warning
###
### The specific class comes first, then the root, then the base classes.
###

.stopSuite <- function(classes, ..., fields = list()) {
    stop(structure(
        class = c(classes, "biocduckdb_error", "error", "condition"),
        c(list(message = paste0(...), call = NULL), fields)))
}

.warnSuite <- function(classes, ..., fields = list()) {
    warning(structure(
        class = c(classes, "biocduckdb_warning", "warning", "condition"),
        c(list(message = paste0(...), call = NULL), fields)))
}
