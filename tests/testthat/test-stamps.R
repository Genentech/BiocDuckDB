# What a package records about its resources when it is written, and what a read
# and checkParquet() do with it. A resource has the number of its Parquet files
# (parts) and of their rows (rows). A file that is deleted, copied or added after
# the write changes what every computation reads, and nothing in the data shows
# it: a missing entry of a sparse assay is the same as a zero.

skip_if_not_installed("SummarizedExperiment")

# a package whose assay is in several files, one for each cell of a grid, and a
# copy of it that a test can damage
.stamp_se <- function(nr = 6L, nc = 8L) {
    m <- matrix(seq_len(nr * nc) %% 5L, nr, nc,
                dimnames = list(paste0("g", seq_len(nr)), paste0("c", seq_len(nc))))
    SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = m),
        colData = S4Vectors::DataFrame(grp = rep(c("a", "b"), length.out = nc),
                                       row.names = colnames(m)),
        rowData = S4Vectors::DataFrame(sym = LETTERS[seq_len(nr)], row.names = rownames(m)))
}

.stamp_package <- function(block_size = 60, ...) {
    old <- DelayedArray::getAutoBlockSize()
    DelayedArray::setAutoBlockSize(block_size)
    on.exit(DelayedArray::setAutoBlockSize(old))
    out <- tempfile("pkg")
    writeParquet(.stamp_se(...), out)
    out
}

.stamp_copy <- function(path) {
    z <- tempfile("copy")
    dir.create(z)
    file.copy(path, z, recursive = TRUE)
    file.path(z, basename(path))
}

.stamp_manifest <- function(path) {
    jsonlite::read_json(file.path(path, "datapackage.json"), simplifyVector = TRUE,
                        simplifyDataFrame = FALSE, simplifyMatrix = FALSE)
}

.stamp_edit <- function(path, FUN) {
    dp <- FUN(.stamp_manifest(path))
    jsonlite::write_json(dp, file.path(path, "datapackage.json"), auto_unbox = TRUE,
                         null = "null", pretty = TRUE)
    invisible(path)
}

.stamp_resource <- function(path, name) {
    Find(function(r) identical(r[["name"]], name), .stamp_manifest(path)[["resources"]])
}

.stamp_parts <- function(dir) {
    list.files(dir, "[.](parquet|pq|parq)$", recursive = TRUE, all.files = TRUE,
               full.names = TRUE, ignore.case = TRUE)
}

test_that("a package that is written records the writer, and the parts and rows of each Parquet resource", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    dp <- .stamp_manifest(out)
    expect_identical(dp$writer$name, "BiocDuckDB")
    expect_identical(dp$writer$format_revision, 2L)
    expect_match(dp$writer$version, "^[0-9]+([.][0-9]+)+$")
    expect_identical(names(dp)[1:2], c("$schema", "writer"))
    for (r in dp$resources) {
        if (!identical(r$format, "parquet")) next
        files <- DuckDBDataFrame::parquetPartFiles(file.path(out, r$path))
        expect_identical(r$parts, length(files), info = r$name)
        expect_identical(as.numeric(r$rows), DuckDBDataFrame::resourceStamps(file.path(out, r$path))$rows,
                         info = r$name)
    }
    # the assay is in one file for each cell of the grid
    expect_gt(.stamp_resource(out, "counts")$parts, 1L)
    # the rows of an assay are its stored entries, which are the non-zero values
    expect_identical(as.numeric(.stamp_resource(out, "counts")$rows),
                     as.numeric(sum(as.matrix(SummarizedExperiment::assay(.stamp_se(), "counts")) != 0)))
    expect_identical(.stamp_resource(out, "samples")$rows, 8L)
})

test_that("a package that is written passes its own checks, in a read and in checkParquet", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    expect_no_error(readParquet(out))
    ck <- checkParquet(out, deep = TRUE)
    expect_s3_class(ck, "checkParquet")
    expect_true(ck$ok)
    expect_identical(nrow(ck$problems), 0L)
    expect_identical(names(ck$problems), c("resource", "level", "check", "message"))
    expect_output(print(ck), "no errors")
})

# kind, what is done to the copy, and the check of checkParquet() that finds it
.stamp_damage <- list(
    delete_part = function(p) unlink(.stamp_parts(file.path(p, "assay_counts"))[1L]),
    delete_hive_directory = function(p) {
        unlink(dirname(.stamp_parts(file.path(p, "assay_counts"))[1L]), recursive = TRUE)
    },
    copied_part = function(p) {
        f <- .stamp_parts(file.path(p, "assay_counts"))[1L]
        file.copy(f, file.path(dirname(f), "copy-of-part.parquet"))
    },
    underscore_part = function(p) {
        f <- .stamp_parts(file.path(p, "features"))[1L]
        file.copy(f, file.path(p, "features", "_x.parquet"))
    },
    hidden_part = function(p) {
        f <- .stamp_parts(file.path(p, "features"))[1L]
        file.copy(f, file.path(p, "features", ".y.parquet"))
    },
    pq_part = function(p) {
        f <- .stamp_parts(file.path(p, "features"))[1L]
        file.copy(f, file.path(p, "features", "z.pq"))
    },
    part_in_a_subdirectory = function(p) {
        f <- .stamp_parts(file.path(p, "samples"))[1L]
        dir.create(file.path(p, "samples", "sub"))
        file.copy(f, file.path(p, "samples", "sub", "x.parquet"))
    },
    apple_double = function(p) {
        writeBin(as.raw(c(0, 5, 22, 7)),
                 file.path(dirname(.stamp_parts(file.path(p, "assay_counts"))[1L]), "._part-0.parquet"))
    })

test_that("a file that is deleted, copied or added changes the read, and the read says so", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    for (kind in names(.stamp_damage)) {
        p <- .stamp_copy(out)
        .stamp_damage[[kind]](p)
        err <- tryCatch(readParquet(p), error = function(e) e)
        expect_s3_class(err, "biocduckdb_stamp_error")
        expect_s3_class(err, "biocduckdb_resource_error")
        expect_match(conditionMessage(err), "was written with", info = kind)
        expect_match(conditionMessage(err), "BiocDuckDB", info = kind)
        ck <- checkParquet(p)
        expect_false(ck$ok, info = kind)
        expect_true("parts" %in% ck$problems$check, info = kind)
        unlink(dirname(p), recursive = TRUE)
    }
})

test_that("the files that are named in a message are the ones that do not look like the parts of a write", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .stamp_copy(out)
    .stamp_damage$copied_part(p)
    err <- tryCatch(readParquet(p), error = function(e) e)
    expect_match(conditionMessage(err), "copy-of-part.parquet'", fixed = TRUE)
    # with the directory of the partition that it is in
    expect_match(conditionMessage(err), "__sample__group__=", fixed = TRUE)
    expect_match(conditionMessage(err), "a file was added or copied", fixed = TRUE)
    q <- .stamp_copy(out)
    .stamp_damage$delete_part(q)
    err <- tryCatch(readParquet(q), error = function(e) e)
    expect_match(conditionMessage(err), "a file was deleted, or was not copied", fixed = TRUE)
    r <- .stamp_copy(out)
    .stamp_damage$apple_double(r)
    err <- tryCatch(readParquet(r), error = function(e) e)
    expect_match(conditionMessage(err), "._part-0.parquet", fixed = TRUE)
    unlink(dirname(c(p, q, r)), recursive = TRUE)
})

test_that("files that are not parts do not change what a package holds", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .stamp_copy(out)
    writeLines("notes", file.path(p, "features", "README.txt"))
    writeLines("x", file.path(p, "features", ".DS_Store"))
    file.create(file.path(p, "features", "_SUCCESS"))
    file.create(file.path(p, "assay_counts", "_common_metadata"))
    expect_no_error(readParquet(p))
    expect_true(checkParquet(p)$ok)
    unlink(dirname(p), recursive = TRUE)
})

test_that("a resource that still has its _INCOMPLETE marker is not read", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .stamp_copy(out)
    file.create(file.path(p, "features", "_INCOMPLETE"))
    expect_error(readParquet(p), "incomplete")
    ck <- checkParquet(p)
    expect_false(ck$ok)
    expect_true("incomplete" %in% ck$problems$check)
    unlink(dirname(p), recursive = TRUE)
})

test_that("the rows are checked by checkParquet, and a file that is replaced with the same number of files is not seen by a read", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .stamp_copy(out)
    f <- .stamp_parts(file.path(p, "assay_counts"))[1L]
    tb <- arrow::read_parquet(f)
    arrow::write_parquet(tb[-1L, ], f)
    expect_no_error(readParquet(p))
    ck <- checkParquet(p)
    expect_false(ck$ok)
    expect_identical(ck$problems$check, "rows")
    expect_match(ck$problems$message, "rows and the package was written with")
    # a file that is not Parquet has no footer to count
    q <- .stamp_copy(out)
    writeBin(as.raw(1:30), .stamp_parts(file.path(q, "assay_counts"))[1L])
    ckq <- checkParquet(q)
    expect_true("unreadable" %in% ckq$problems$check)
    unlink(dirname(c(p, q)), recursive = TRUE)
})

test_that("BiocDuckDB.check_stamps says what a read does with a difference", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .stamp_copy(out)
    .stamp_damage$copied_part(p)
    old <- options(BiocDuckDB.check_stamps = "warn")
    on.exit(options(old), add = TRUE)
    w <- tryCatch(readParquet(p), warning = function(w) w)
    expect_s3_class(w, "biocduckdb_stamp_warning")
    expect_match(conditionMessage(w), "resource 'counts'")
    options(BiocDuckDB.check_stamps = "off")
    expect_no_warning(expect_no_error(readParquet(p)))
    options(BiocDuckDB.check_stamps = "never")
    expect_error(readParquet(p), "must be \"error\", \"warn\" or \"off\"")
    options(BiocDuckDB.check_stamps = NULL)
    expect_error(readParquet(p), class = "biocduckdb_stamp_error")
    unlink(dirname(p), recursive = TRUE)
})

test_that("a package without stamps is read as before, and checkParquet says that it has none", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .stamp_copy(out)
    .stamp_edit(p, function(dp) {
        dp$writer <- NULL
        dp$resources <- lapply(dp$resources, function(r) { r$parts <- NULL; r$rows <- NULL; r })
        dp
    })
    .stamp_damage$copied_part(p)       # nothing to compare with
    expect_no_error(readParquet(p))
    ck <- checkParquet(p)
    expect_true(ck$ok)
    expect_true(all(ck$problems$level == "info"))
    expect_true(all(c("revision", "stamps") %in% ck$problems$check))
    expect_match(ck$problems$message[ck$problems$check == "revision"], "revision 1")
    unlink(dirname(p), recursive = TRUE)
})

test_that("stamps that were removed from a package that follows revision 2 are an error of checkParquet", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .stamp_copy(out)
    .stamp_edit(p, function(dp) {
        dp$resources <- lapply(dp$resources, function(r) { r$parts <- NULL; r$rows <- NULL; r })
        dp
    })
    ck <- checkParquet(p)
    expect_false(ck$ok)
    expect_true("stamps" %in% ck$problems$check)
    expect_match(ck$problems$message[ck$problems$check == "stamps"][1L], "were removed")
    unlink(dirname(p), recursive = TRUE)
})

test_that("a manifest with a revision that this package does not know is a warning", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .stamp_copy(out)
    .stamp_edit(p, function(dp) { dp$writer$format_revision <- 99L; dp })
    ck <- checkParquet(p)
    expect_true(ck$ok)
    expect_true(any(ck$problems$check == "revision" & ck$problems$level == "warning"))
    unlink(dirname(p), recursive = TRUE)
})

test_that("a parts that is not a number is a manifest error", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .stamp_copy(out)
    .stamp_edit(p, function(dp) {
        i <- which(vapply(dp$resources, `[[`, "", "name") == "features")
        dp$resources[[i]]$parts <- "many"
        dp
    })
    expect_error(readParquet(p), class = "biocduckdb_manifest_error")
    unlink(dirname(p), recursive = TRUE)
})

test_that("the stamps of a nested experiment are in its own manifest, and checkParquet looks into it", {
    skip_if_not_installed("SingleCellExperiment")
    m <- matrix(c(1, 0, 2, 3, 0, 4), 3, 2, dimnames = list(paste0("g", 1:3), c("c1", "c2")))
    alt <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = m))
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = m))
    SingleCellExperiment::altExp(sce, "adt") <- alt
    out <- tempfile("pkg")
    on.exit(unlink(out, recursive = TRUE))
    writeParquet(sce, out)
    nested <- .stamp_resource(out, "adt")
    expect_identical(nested$layout, "nested_experiment")
    expect_null(nested$parts)
    inner <- .stamp_manifest(file.path(out, nested$path))
    expect_identical(inner$writer$format_revision, 2L)
    expect_true(all(vapply(inner$resources, function(r) !is.null(r$parts), NA)))
    expect_true(checkParquet(out)$ok)

    p <- .stamp_copy(out)
    f <- .stamp_parts(file.path(p, nested$path, "assay_counts"))[1L]
    file.copy(f, file.path(dirname(f), "copy-of-part.parquet"))
    ck <- checkParquet(p)
    expect_false(ck$ok)
    expect_identical(ck$problems$resource[ck$problems$check == "parts"], "adt/counts")
    unlink(dirname(p), recursive = TRUE)
})

test_that("checkParquet reports a manifest that is not valid, an entry that is not listed, and a resource that is gone, and never raises", {
    expect_no_error(ck <- checkParquet(tempfile()))
    expect_false(ck$ok)
    expect_identical(ck$problems$check, "manifest")

    d <- tempfile()
    dir.create(d)
    on.exit(unlink(d, recursive = TRUE))
    writeLines("{not json", file.path(d, "datapackage.json"))
    ck <- checkParquet(d)
    expect_false(ck$ok)
    expect_identical(ck$problems$check, "manifest")

    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    p <- .stamp_copy(out)
    writeLines("x", file.path(p, "notes.txt"))
    unlink(file.path(p, "samples"), recursive = TRUE)
    file.create(file.path(p, "_INCOMPLETE"))
    ck <- checkParquet(p)
    expect_false(ck$ok)
    expect_true(all(c("unlisted", "missing", "incomplete") %in% ck$problems$check))
    expect_true(ck$problems$level[ck$problems$check == "unlisted"] == "warning")
    unlink(dirname(p), recursive = TRUE)

    expect_error(checkParquet(c("a", "b")), "single non-NA string")
    expect_error(checkParquet(out, deep = NA), "'deep' must be TRUE or FALSE")
})

test_that("keys are counted over the files that DuckDB reads, hidden names included", {
    out <- .stamp_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .stamp_copy(out)
    old <- options(BiocDuckDB.check_stamps = "off")
    on.exit(options(old), add = TRUE)
    # a part with a key of 99 that arrow's reader did not see, and DuckDB reads
    f <- .stamp_parts(file.path(p, "samples"))[1L]
    tb <- arrow::read_parquet(f)
    tb[["__sample__"]] <- 99L
    arrow::write_parquet(tb[1L, ], file.path(p, "samples", "_x.parquet"))
    err <- tryCatch(readParquet(p), error = function(e) e)
    expect_s3_class(err, "biocduckdb_resource_error")
    expect_match(conditionMessage(err), "key column '__sample__' must hold the integers 1 to")
    ck <- checkParquet(p, deep = TRUE)
    expect_true("keys" %in% ck$problems$check)
    expect_false("keys" %in% checkParquet(p)$problems$check)   # not without deep
    unlink(dirname(p), recursive = TRUE)
})
