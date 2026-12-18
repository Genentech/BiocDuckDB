# A partitioned assay is checked against its grid, and an in-progress marker is
# found at any depth. A cell of the grid that is not there is not a problem (a
# writer that holds no entry for it may write no file), and a statistic that cannot
# be computed is said.

library(SummarizedExperiment)

.grid_package <- function(empty_cell = TRUE) {
    old <- DelayedArray::getAutoBlockSize()
    DelayedArray::setAutoBlockSize(40)
    on.exit(DelayedArray::setAutoBlockSize(old), add = TRUE)
    m <- matrix(as.numeric(1:60), 6, 10, dimnames = list(paste0("g", 1:6), paste0("s", 1:10)))
    if (empty_cell) m[1:3, 1:3] <- 0   # the cell of samples 1 to 3 and genes 1 to 3 holds nothing
    se <- SummarizedExperiment(list(counts = m), rowData = DataFrame(symbol = letters[1:6]))
    out <- tempfile("grid")
    writeParquet(se, out)
    out
}

.cell <- function(path, s, f)
    file.path(path, "assay_counts", paste0("__sample__group__=", s), paste0("__feature__group__=", f))

.edit_manifest <- function(path, FUN) {
    f <- file.path(path, "datapackage.json")
    dp <- jsonlite::read_json(f, simplifyVector = TRUE, simplifyDataFrame = FALSE, simplifyMatrix = FALSE)
    jsonlite::write_json(FUN(dp), f, auto_unbox = TRUE, null = "null", digits = NA)
}

.problems <- function(path, deep) checkParquet(path, deep = deep)$problems

test_that("a clean partitioned assay has no problem, whether its empty cell has a file or not", {
    out <- .grid_package()
    on.exit(unlink(out, recursive = TRUE))
    expect_identical(nrow(.problems(out, TRUE)), 0L)
    expect_identical(nrow(.problems(out, FALSE)), 0L)
    # the cell that holds nothing has an empty file (this writer) ...
    empty <- file.path(.cell(out, 1, 1), "part-0.parquet")
    expect_true(file.exists(empty))
    expect_identical(nrow(arrow::read_parquet(empty)), 0L)
    # ... and a writer that writes no file for it leaves a package that is as clean
    unlink(empty)
    unlink(.cell(out, 1, 1), recursive = TRUE)
    .edit_manifest(out, function(dp) {
        i <- which(vapply(dp$resources, `[[`, "", "name") == "counts")
        dp$resources[[i]]$parts <- dp$resources[[i]]$parts - 1L
        dp
    })
    expect_identical(nrow(.problems(out, TRUE)), 0L)
    expect_no_error(readParquet(out))
})

test_that("a file that is not in a cell of the grid, and a file that is not Parquet, are found without reading a column", {
    out <- .grid_package()
    on.exit(unlink(out, recursive = TRUE))
    stray <- file.path(.cell(out, 2, 1), ".part-1.parquet.tmp")
    writeLines("x", stray)
    p <- .problems(out, FALSE)
    expect_true(any(p$check == "grid" & p$level == "warning" & grepl("not Parquet", p$message)))
    unlink(stray)

    dir.create(file.path(out, "assay_counts", "extra"))
    file.copy(file.path(.cell(out, 2, 1), "part-0.parquet"), file.path(out, "assay_counts", "extra", "part-0.parquet"))
    p <- .problems(out, FALSE)
    expect_true(any(p$check == "grid" & p$level == "error" & grepl("not in a directory of the grid", p$message) &
                    grepl("extra/part-0.parquet", p$message, fixed = TRUE)))
})

test_that("a file in a group that the dimension table does not have, or that holds the keys of another group, is found by the deep check", {
    out <- .grid_package()
    on.exit(unlink(out, recursive = TRUE))
    file.rename(file.path(out, "assay_counts", "__sample__group__=4"),
                file.path(out, "assay_counts", "__sample__group__=9"))
    shallow <- .problems(out, FALSE)
    expect_false(any(shallow$check == "grid"))
    deep <- .problems(out, TRUE)
    expect_true(any(deep$check == "grid" & grepl("does not have", deep$message) &
                    grepl("__sample__group__=9", deep$message, fixed = TRUE)))
    unlink(out, recursive = TRUE)

    out <- .grid_package()
    # a cell file that is the file of another cell: same names, other keys
    file.copy(file.path(.cell(out, 3, 1), "part-0.parquet"), file.path(.cell(out, 2, 1), "part-0.parquet"),
              overwrite = TRUE)
    deep <- .problems(out, TRUE)
    hit <- deep[deep$check == "grid", , drop = FALSE]
    expect_identical(nrow(hit), 1L)
    expect_match(hit$message, "outside the group of its directory")
    expect_match(hit$message, "__sample__group__=2/__feature__group__=1/part-0.parquet", fixed = TRUE)
    expect_false(any(.problems(out, FALSE)$check == "grid"))
})

test_that("an in-progress marker is found in a partition directory, by the check, the reader and the writer", {
    out <- .grid_package()
    on.exit(unlink(out, recursive = TRUE))
    marker <- file.path(.cell(out, 2, 2), "_INCOMPLETE")
    file.create(marker)
    expect_identical(BiocDuckDB:::.incompleteMarkers(file.path(out, "assay_counts")),
                     "__sample__group__=2/__feature__group__=2/_INCOMPLETE")
    for (deep in c(FALSE, TRUE)) {
        p <- .problems(out, deep)
        expect_true(any(p$check == "incomplete" & p$level == "error" &
                        grepl("__sample__group__=2/__feature__group__=2/_INCOMPLETE", p$message, fixed = TRUE)))
    }
    expect_error(readParquet(out), "marked incomplete")
    expect_error(readParquet(out), "__feature__group__=2/_INCOMPLETE", fixed = TRUE)
    res <- jsonlite::read_json(file.path(out, "datapackage.json"))$resources
    counts <- res[[which(vapply(res, `[[`, "", "name") == "counts")]]
    expect_error(BiocDuckDB:::.stampResource(counts, out), "marked incomplete")
    file.remove(marker)
    expect_identical(BiocDuckDB:::.incompleteMarkers(file.path(out, "assay_counts")), character())
    expect_no_error(readParquet(out))
})

test_that("a flat resource is not walked, and a marker at its top is still the reader's own", {
    out <- .grid_package()
    on.exit(unlink(out, recursive = TRUE))
    expect_identical(BiocDuckDB:::.incompleteMarkers(file.path(out, "samples")), character())
    file.create(file.path(out, "samples", "_INCOMPLETE"))
    expect_identical(BiocDuckDB:::.incompleteMarkers(file.path(out, "samples")), "_INCOMPLETE")
    expect_identical(BiocDuckDB:::.incompleteMarkers(file.path(out, "samples"), nested_only = TRUE), character())
})

test_that("a statistic of the deep check that cannot be computed is said, not skipped in silence", {
    out <- .grid_package()
    on.exit(unlink(out, recursive = TRUE))
    expect_identical(nrow(.problems(out, TRUE)), 0L)
    local_mocked_bindings(.parquetSource = function(fullpath) "table_that_is_not_there",
                          .package = "BiocDuckDB")
    p <- .problems(out, TRUE)
    skipped <- p[p$check == "unverified", , drop = FALSE]
    expect_true(nrow(skipped) >= 3L)
    expect_true(all(skipped$level == "warning"))
    expect_true(all(c("features", "samples", "counts") %in% skipped$resource))
    expect_match(skipped$message[[1L]], "could not be computed, so the data was not fully checked")
    # the cheap check computes no statistic, and a read does not report one
    expect_false(any(.problems(out, FALSE)$check == "unverified"))
    expect_no_warning(readParquet(out))
})

test_that("an array written by writeParquet() is marked while it is written, and a failed write leaves the mark", {
    m <- matrix(as.numeric(1:12), 4, 3, dimnames = list(paste0("g", 1:4), paste0("s", 1:3)))
    m[2, 2] <- 0
    ok <- tempfile("arr"); on.exit(unlink(c(ok), recursive = TRUE), add = TRUE)
    writeParquet(m, ok)
    expect_length(list.files(ok, pattern = "[.]parquet$", recursive = TRUE), 1L)
    expect_identical(BiocDuckDB:::.incompleteMarkers(ok), character())

    bad <- tempfile("arr"); on.exit(unlink(bad, recursive = TRUE), add = TRUE)
    local_mocked_bindings(
        .writeCoordArray = function(x, path, ...) {
            dir.create(path, recursive = TRUE, showWarnings = FALSE)
            writeLines("a part of a file", file.path(path, "part-0.parquet"))
            stop("killed")
        }, .package = "DuckDBArray")
    expect_error(writeParquet(m, bad), "killed")
    expect_identical(BiocDuckDB:::.incompleteMarkers(bad), "_INCOMPLETE")
    expect_error(DuckDBDataFrame::DuckDBDataFrame(bad), "marked incomplete")

    # a whole experiment is written aside and moved into place only when it is whole, so
    # a write that fails leaves nothing at the path
    se <- SummarizedExperiment(list(counts = m))
    out <- tempfile("pkg")
    expect_error(writeParquet(se, out), "killed")
    expect_false(dir.exists(out))
})
