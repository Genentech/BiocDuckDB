# What a package is read as. An assay has the type that its manifest gives it, the
# column that holds its values is found by its manifest and not by its position,
# the keys of the dimensions are the integers that the assay holds, and a
# manifest or a resource that is not what it should be is refused with a message
# that names it.

skip_if_not_installed("SummarizedExperiment")

.contract_se <- function(counts = matrix(c(1, 2, 3, 0, 5, 6, 7, 8, 9, 10, 11, 12), 4, 3),
                         sce = FALSE) {
    dimnames(counts) <- list(paste0("g", seq_len(nrow(counts))),
                             paste0("c", seq_len(ncol(counts))))
    args <- list(assays = list(counts = counts),
                 colData = S4Vectors::DataFrame(grp = rep(c("a", "b"), length.out = ncol(counts)),
                                                row.names = colnames(counts)),
                 rowData = S4Vectors::DataFrame(sym = LETTERS[seq_len(nrow(counts))],
                                                row.names = rownames(counts)))
    do.call(if (sce) SingleCellExperiment::SingleCellExperiment
            else SummarizedExperiment::SummarizedExperiment, args)
}

.contract_package <- function(...) {
    out <- tempfile()
    writeParquet(.contract_se(...), out)
    out
}

.contract_copy <- function(path, FUN = NULL) {
    z <- tempfile()
    dir.create(z)
    file.copy(path, z, recursive = TRUE)
    out <- file.path(z, basename(path))
    if (!is.null(FUN)) {
        f <- file.path(out, "datapackage.json")
        dp <- jsonlite::read_json(f, simplifyVector = TRUE, simplifyDataFrame = FALSE,
                                  simplifyMatrix = FALSE)
        jsonlite::write_json(FUN(dp), f, auto_unbox = TRUE, null = "null")
    }
    out
}

.resource_index <- function(dp, name) which(vapply(dp$resources, `[[`, "", "name") == name)

test_that("a double assay of whole numbers is read as a double and takes arithmetic that overflows its storage", {
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE))
    X <- SummarizedExperiment::assay(readParquet(out), "counts")
    expect_identical(S4Arrays::type(X), "double")
    # the file holds the values as uint8; X + X and -X would overflow that
    expect_equal(unname(as.matrix(X + X)), 2 * matrix(c(1, 2, 3, 0, 5, 6, 7, 8, 9, 10, 11, 12), 4, 3),
                 ignore_attr = TRUE)
    expect_equal(unname(as.matrix(-X))[1:3, 1], c(-1, -2, -3))
    expect_equal(unname(as.matrix(X * 100L))[4, 3], 1200)
})

test_that("an integer assay is read as an integer", {
    m <- matrix(c(1L, 2L, 3L, 0L, 5L, 6L), 3, 2)
    out <- .contract_package(m)
    on.exit(unlink(out, recursive = TRUE))
    X <- SummarizedExperiment::assay(readParquet(out), "counts")
    expect_identical(S4Arrays::type(X), "integer")
    expect_equal(unname(as.matrix(X)), m, ignore_attr = TRUE)
})

test_that("the column of the values is the one that the manifest names, not the first one", {
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE))
    # a manifest that lists another field before 'value'
    p <- .contract_copy(out, function(dp) {
        i <- .resource_index(dp, "counts")
        f <- dp$resources[[i]]$schema$fields
        dp$resources[[i]]$schema$fields <- c(f[1:2], list(list(name = "qc", type = "integer")), f[3])
        dp
    })
    expect_equal(sum(as.matrix(SummarizedExperiment::assay(readParquet(p), "counts"))), 74)
    on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
})

test_that("an assay with no index columns named is refused, and not read with its key as its values", {
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .contract_copy(out, function(dp) {
        i <- .resource_index(dp, "counts")
        dp$resources[[i]]$schema$foreignKeys <- NULL
        dp
    })
    on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
    err <- tryCatch(readParquet(p), error = function(e) e)
    expect_s3_class(err, "biocduckdb_resource_error")
    expect_match(conditionMessage(err), "resource 'counts'")
    expect_match(conditionMessage(err), "foreignKeys or sortOrder")
})

test_that("an assay with several columns and none named value is refused and the candidates are listed", {
    res <- list(name = "x", path = "x", layout = "coord_array",
                schema = list(fields = list(list(name = "row"), list(name = "col"),
                                            list(name = "a"), list(name = "b")),
                              foreignKeys = list(list(fields = "row"), list(fields = "col"))))
    err <- tryCatch(.arrayDatacol(res), error = function(e) e)
    expect_s3_class(err, "biocduckdb_resource_error")
    expect_match(conditionMessage(err), "'a', 'b'")
})

test_that("the partitioning of a package is an array in its manifest", {
    old <- DelayedArray::getAutoBlockSize()
    DelayedArray::setAutoBlockSize(40)
    on.exit(DelayedArray::setAutoBlockSize(old), add = TRUE)
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    # read as text, so that a one-element array is not read back as a string
    txt <- paste(readLines(file.path(out, "datapackage.json"), warn = FALSE), collapse = "")
    expect_match(txt, "\"partitioning\"\\s*:\\s*\\[\\s*\"__sample__group__\"\\s*\\]")
    expect_match(txt, "\"partitioning\"\\s*:\\s*\\[\\s*\"__feature__group__\"\\s*\\]")
    se <- readParquet(out)
    expect_equal(unname(as.matrix(SummarizedExperiment::assay(se, "counts"))),
                 matrix(c(1, 2, 3, 0, 5, 6, 7, 8, 9, 10, 11, 12), 4, 3), ignore_attr = TRUE)
})

test_that("a package whose partitioning is a string, as it was written, still reads", {
    old <- DelayedArray::getAutoBlockSize()
    DelayedArray::setAutoBlockSize(40)
    on.exit(DelayedArray::setAutoBlockSize(old), add = TRUE)
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    f <- file.path(out, "datapackage.json")
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    txt <- gsub("\"partitioning\"\\s*:\\s*\\[\\s*(\"[^\"]*\")\\s*\\]", "\"partitioning\": \\1", txt)
    writeLines(txt, f)
    expect_equal(sum(as.matrix(SummarizedExperiment::assay(readParquet(out), "counts"))), 74)
})

test_that("a field spec is built for an integer64 array", {
    spec <- .buildFieldSpec(name = "value", x = .emptyOfType("integer64"))
    expect_identical(spec$type, "integer")
    expect_identical(spec$arrowType, "int64")
    expect_identical(.emptyOfType("double"), double())
    expect_identical(.emptyOfType("logical"), logical())
})

test_that("a manifest with duplicate resource names, an unknown layout or a model that is not a string is refused", {
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE))
    expect_error(
        readParquet(p <- .contract_copy(out, function(dp) { dp$resources[[3L]]$name <- "samples"; dp })),
        "same name: 'samples'", class = "biocduckdb_manifest_error")
    unlink(dirname(p), recursive = TRUE)
    expect_error(
        readParquet(p <- .contract_copy(out, function(dp) { dp$resources[[3L]]$layout <- "weird"; dp })),
        "resource 'counts' has a layout that is not one of", class = "biocduckdb_manifest_error")
    unlink(dirname(p), recursive = TRUE)
    expect_error(
        readParquet(p <- .contract_copy(out, function(dp) { dp$model <- 5; dp })),
        "'model' must be a string", class = "biocduckdb_manifest_error")
    unlink(dirname(p), recursive = TRUE)
})

test_that("a model that no container is written for is read as a list of its resources", {
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .contract_copy(out, function(dp) { dp$model <- "my_galaxy"; dp })
    on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
    x <- readParquet(p)
    expect_s4_class(x, "SimpleList")
    expect_identical(names(x), c("features", "samples", "counts"))
})

test_that("a package that lacks the resources its model needs says which", {
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .contract_copy(out, function(dp) {
        dp$resources <- Filter(function(r) r$name != "samples", dp$resources)
        dp
    })
    on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
    err <- tryCatch(readParquet(p), error = function(e) e)
    expect_s3_class(err, "biocduckdb_manifest_error")
    expect_match(conditionMessage(err), "needs resources named 'features' and 'samples'")
    expect_match(conditionMessage(err), "no 'samples'")

    mae <- list(model = "multi_assay_experiment",
                resources = list(list(name = "a", path = "a", layout = "data_frame")))
    d <- tempfile()
    dir.create(d)
    on.exit(unlink(d, recursive = TRUE), add = TRUE)
    err <- tryCatch(readParquet(d, package = mae), error = function(e) e)
    expect_s3_class(err, "biocduckdb_manifest_error")
    expect_match(conditionMessage(err), "needs a resource named 'subjects'")
})

test_that("a resource that is not in the package is named, and is not a syntax error", {
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .contract_copy(out)
    on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
    unlink(file.path(p, "samples"), recursive = TRUE)
    err <- tryCatch(readParquet(p), error = function(e) e)
    expect_s3_class(err, "biocduckdb_resource_error")
    expect_match(conditionMessage(err), "resource 'samples' (samples): it is not in the package",
                 fixed = TRUE)
    expect_false(grepl("Parser Error", conditionMessage(err)))
})

test_that("a damaged resource file is a resource error that keeps the class of the cause", {
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE))
    p <- .contract_copy(out)
    on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
    f <- list.files(file.path(p, "assay_counts"), "[.]parquet$", recursive = TRUE, full.names = TRUE)
    writeBin(as.raw(1:60), f[1L])
    err <- tryCatch(readParquet(p), error = function(e) e)
    expect_s3_class(err, "biocduckdb_resource_error")
    expect_s3_class(err, "duckdbdataframe_error")
    expect_match(conditionMessage(err), "resource 'counts'")
})

test_that("keys that are not the integers 1 to n are refused with the name of the resource", {
    out <- .contract_package()
    on.exit(unlink(out, recursive = TRUE))
    rewrite <- function(FUN) {
        p <- .contract_copy(out)
        f <- list.files(file.path(p, "samples"), "[.]parquet$", full.names = TRUE, recursive = TRUE)[1L]
        t <- arrow::read_parquet(f)
        t[["__sample__"]] <- FUN(t[["__sample__"]])
        arrow::write_parquet(t, f)
        p
    }
    p0 <- rewrite(function(k) k - 1L)
    err <- tryCatch(readParquet(p0), error = function(e) e)
    expect_s3_class(err, "biocduckdb_resource_error")
    expect_match(conditionMessage(err), "'__sample__' must hold the integers 1 to 3")
    expect_match(conditionMessage(err), "values from 0 to 2")
    pg <- rewrite(function(k) k * 10L)
    expect_error(readParquet(pg), "values from 10 to 30")
    pd <- rewrite(function(k) c(1L, 1L, 3L))
    expect_error(readParquet(pd), "a repeated value")
    unlink(dirname(c(p0, pg, pd)), recursive = TRUE)
})

test_that("the manifest is read as a regular file, and every way it fails is a manifest error", {
    expect_manifest_error <- function(txt, pattern) {
        d <- tempfile()
        dir.create(d)
        on.exit(unlink(d, recursive = TRUE))
        if (!is.null(txt)) writeLines(txt, file.path(d, "datapackage.json"))
        err <- tryCatch(readParquet(d), error = function(e) e)
        expect_s3_class(err, "biocduckdb_manifest_error")
        expect_match(conditionMessage(err), pattern)
    }
    expect_manifest_error(NULL, "there is no datapackage.json")
    expect_manifest_error("[]", "it is empty")
    expect_manifest_error("{}", "it is empty")
    expect_manifest_error("{not json", "is not valid JSON")
    d0 <- tempfile()
    dir.create(d0)
    file.create(file.path(d0, "datapackage.json"))
    err0 <- tryCatch(readParquet(d0), error = function(e) e)
    unlink(d0, recursive = TRUE)
    expect_s3_class(err0, "biocduckdb_manifest_error")
    expect_match(conditionMessage(err0), "is empty, or is not a regular file")
    d <- tempfile()
    dir.create(d)
    on.exit(unlink(d, recursive = TRUE), add = TRUE)
    dir.create(file.path(d, "datapackage.json"))
    err <- tryCatch(readParquet(d), error = function(e) e)
    expect_s3_class(err, "biocduckdb_manifest_error")
    expect_match(conditionMessage(err), "is a directory")
})

test_that("a named pipe in place of the manifest is refused and does not block", {
    skip_on_os("windows")
    d <- tempfile()
    dir.create(d)
    on.exit(unlink(d, recursive = TRUE))
    status <- suppressWarnings(system2("mkfifo", file.path(d, "datapackage.json"),
                                       stdout = FALSE, stderr = FALSE))
    skip_if(status != 0L, "mkfifo is not available")
    err <- tryCatch(readParquet(d), error = function(e) e)
    expect_s3_class(err, "biocduckdb_manifest_error")
    expect_match(conditionMessage(err), "is not a regular file")
})

test_that("a long manifest is read in time that does not grow with the square of its length", {
    d <- tempfile()
    dir.create(d)
    on.exit(unlink(d, recursive = TRUE))
    resources <- lapply(seq_len(20000), function(i) list(name = paste0("r", i), path = paste0("p", i),
                                                         layout = "data_frame"))
    jsonlite::write_json(list(resources = resources), file.path(d, "datapackage.json"),
                         auto_unbox = TRUE)
    elapsed <- system.time(dp <- BiocDuckDB:::.readDatapackage(d))[["elapsed"]]
    expect_length(dp$resources, 20000L)
    expect_lt(elapsed, 10)
})

test_that("a URL in a message does not repeat its user, its password or its signature", {
    redact <- BiocDuckDB:::.redactUrl
    expect_identical(redact("http://user:PASSW0RD@host/pkg/datapackage.json"),
                     "http://***@host/pkg/datapackage.json")
    expect_identical(redact("https://h/p?a=1&X-Amz-Signature=SIGSECRET&b=2"),
                     "https://h/p?a=1&X-Amz-Signature=***&b=2")
    expect_identical(redact("s3://bucket/key@v1/data"), "s3://bucket/key@v1/data")
    expect_identical(redact("/local/path"), "/local/path")
})

test_that("a column that arrow cannot write is named in the error", {
    se <- .contract_se()
    SummarizedExperiment::colData(se)$bad <- complex(real = 1:3, imaginary = 0)
    err <- tryCatch(writeParquet(se, tempfile()), error = function(e) e)
    expect_s3_class(err, "error")
    expect_match(conditionMessage(err), "the column 'bad' cannot be written to Parquet")
})
