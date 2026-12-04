# The hive columns of a partitioned assay are in the manifest: a reader that opens the
# directory sees them as columns, so the fields of the assay list them.

library(SummarizedExperiment)

.partitioned_se <- function(path, blocksize) {
    old <- DelayedArray::getAutoBlockSize()
    DelayedArray::setAutoBlockSize(blocksize)
    on.exit(DelayedArray::setAutoBlockSize(old), add = TRUE)
    m <- matrix(as.numeric(1:60), 6, 10,
                dimnames = list(paste0("g", 1:6), paste0("s", 1:10)))
    se <- SummarizedExperiment(list(counts = m),
                               rowData = DataFrame(symbol = letters[1:6]))
    writeParquet(se, path)
    se
}

.counts_resource <- function(path) {
    dp <- jsonlite::fromJSON(file.path(path, "datapackage.json"), simplifyVector = FALSE)
    dp$resources[[which(vapply(dp$resources, `[[`, "", "name") == "counts")]]
}

test_that("a partitioned assay lists its hive columns in fields and partitioning", {
    path <- tempfile("partcols")
    on.exit(unlink(path, recursive = TRUE))
    .partitioned_se(path, 40)
    res <- .counts_resource(path)
    fields <- vapply(res$schema$fields, `[[`, "", "name")
    expect_identical(fields[1:3], c("__sample__", "__feature__", "value"))
    expect_setequal(fields[-(1:3)], c("__sample__group__", "__feature__group__"))
    expect_setequal(unlist(res$schema$partitioning), fields[-(1:3)])
    expect_true(all(vapply(res$schema$fields[-(1:3)], `[[`, "", "type") == "integer"))

    # the columns of the manifest are the columns that DuckDB reads from the directory
    con <- DBI::dbConnect(duckdb::duckdb())
    on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
    files <- list.files(file.path(path, "assay_counts"), "[.]parquet$",
                        recursive = TRUE, full.names = TRUE)
    seen <- names(DBI::dbGetQuery(con, sprintf("select * from read_parquet(['%s']) limit 0",
                                               paste(files, collapse = "','"))))
    expect_setequal(seen, fields)
})

test_that("a partitioned package round-trips and checks clean", {
    path <- tempfile("partrt")
    on.exit(unlink(path, recursive = TRUE))
    se <- .partitioned_se(path, 40)
    expect_equal(unname(as.matrix(assay(readParquet(path), "counts"))),
                 unname(assay(se, "counts")), ignore_attr = TRUE)
    expect_length(checkParquet(path)$problems$resource, 0L)
})

test_that("an assay written as one file lists no hive column", {
    path <- tempfile("partone")
    on.exit(unlink(path, recursive = TRUE))
    .partitioned_se(path, 1e8)
    res <- .counts_resource(path)
    expect_identical(vapply(res$schema$fields, `[[`, "", "name"),
                     c("__sample__", "__feature__", "value"))
    expect_null(res$schema$partitioning)
})

test_that("the manifest of a partitioned assay conforms to the profile", {
    skip_if_not_installed("jsonvalidate")
    profile <- system.file("schema", "biocduckdb-profile.json", package = "BiocDuckDB")
    skip_if(!nzchar(profile))
    validator <- jsonvalidate::json_schema$new(profile, engine = "ajv")
    path <- tempfile("partprof")
    on.exit(unlink(path, recursive = TRUE))
    .partitioned_se(path, 40)
    json <- paste(readLines(file.path(path, "datapackage.json"), warn = FALSE), collapse = "\n")
    expect_true(validator$validate(json))
})
