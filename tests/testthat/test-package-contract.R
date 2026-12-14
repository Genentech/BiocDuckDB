# What a package says and what it holds must agree, and what a reader cannot use
# must be said: keys that the reader needs, data that the checker looks at,
# resources that are not read, links that leave the package, and the metadata
# values that JSON cannot hold.

skip_if_not_installed("SingleCellExperiment")
skip_if_not_installed("jsonlite")

.pc_package <- function(extra = NULL) {
    set.seed(1)
    m <- matrix(rpois(60, 3), 6, 10, dimnames = list(paste0("g", 1:6), paste0("c", 1:10)))
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = m))
    SummarizedExperiment::colData(sce)$grp <- factor(rep(c("a", "b"), 5))
    SummarizedExperiment::colData(sce)$n <- seq(0.5, 5, by = 0.5)
    SummarizedExperiment::colData(sce)$k <- 1:10
    SummarizedExperiment::rowData(sce)$sym <- paste0("S", 1:6)
    SingleCellExperiment::reducedDim(sce, "PCA") <- matrix(seq_len(20) / 7, 10, 2)
    if (!is.null(extra)) S4Vectors::metadata(sce) <- extra
    out <- tempfile()
    writeParquet(sce, out)
    out
}

.pc_manifest <- function(path, FUN) {
    f <- file.path(path, "datapackage.json")
    dp <- jsonlite::read_json(f, simplifyVector = TRUE, simplifyDataFrame = FALSE,
                              simplifyMatrix = FALSE)
    jsonlite::write_json(FUN(dp), f, auto_unbox = TRUE, null = "null", digits = NA)
    invisible(path)
}

.pc_resource <- function(dp, name) dp$resources[[which(vapply(dp$resources, `[[`, "", "name") == name)]]

.pc_edit_resource <- function(path, name, FUN) {
    .pc_manifest(path, function(dp) {
        i <- which(vapply(dp$resources, `[[`, "", "name") == name)
        dp$resources[[i]] <- FUN(dp$resources[[i]])
        dp
    })
}

.pc_part <- function(path, resource)
    list.files(file.path(path, resource), pattern = "[.]parquet$", full.names = TRUE)[1L]

.pc_array <- function(values, type) {
    # a factor is stored as a dictionary, which is written back as strings
    if (inherits(type, "DictionaryType")) arrow::Array$create(values)
    else arrow::Array$create(values, type = type)
}

# replaces a column of a part file and keeps the types of the others
.pc_set <- function(path, resource, column, values) {
    f <- .pc_part(path, resource)
    tab <- arrow::read_parquet(f, as_data_frame = FALSE)
    if (is.function(values)) values <- values(tab[[column]]$as_vector())
    cols <- lapply(names(tab), function(n)
        if (n == column) .pc_array(values, tab$schema$GetFieldByName(n)$type)
        else tab[[n]])
    names(cols) <- names(tab)
    arrow::write_parquet(do.call(arrow::arrow_table, cols), f)
    invisible(path)
}

.pc_copy <- function(path, from, to) {
    dir.create(file.path(path, to))
    file.copy(list.files(file.path(path, from), full.names = TRUE), file.path(path, to))
    invisible(path)
}

.pc_problems <- function(path, deep = TRUE, level = "error") {
    p <- checkParquet(path, deep = deep)$problems
    p[p$level == level, , drop = FALSE]
}

test_that("a package that was written has no problem, deep or not, and reads without a warning", {
    out <- .pc_package(extra = list(note = "x", tab = data.frame(a = 1:2)))
    on.exit(unlink(out, recursive = TRUE))
    expect_identical(nrow(.pc_problems(out, deep = TRUE, level = "error")), 0L)
    expect_identical(nrow(.pc_problems(out, deep = TRUE, level = "warning")), 0L)
    expect_no_warning(x <- readParquet(out))
    expect_identical(dim(x), c(6L, 10L))
})

test_that("only a string column with categories has levels", {
    schema <- list(fields = list(list(name = "k", type = "integer", categories = list(1L, 2L)),
                                 list(name = "s", type = "string", categories = list("a", "b")),
                                 list(name = "u", categories = list("x"))))
    got <- .schema_collevels(schema, c("k", "s", "u"))
    expect_identical(names(got), c("s", "u"))     # no type: a factor, as written before
    expect_identical(got$s$levels, c("a", "b"))
})

test_that("categories of an integer column do not make it a factor", {
    out <- .pc_package()
    on.exit(unlink(out, recursive = TRUE))
    .pc_edit_resource(out, "samples", function(r) {
        for (i in seq_along(r$schema$fields))
            if (identical(r$schema$fields[[i]]$name, "k")) r$schema$fields[[i]]$categories <- as.list(1:10)
        r
    })
    x <- readParquet(out)
    expect_null(levels(SummarizedExperiment::colData(x)[["k"]]))   # it read as "1", "2", ...
    k <- as.data.frame(SummarizedExperiment::colData(x))$k
    expect_false(is.factor(k))
    expect_identical(as.integer(k), 1:10)
    out2 <- tempfile()
    on.exit(unlink(out2, recursive = TRUE), add = TRUE)
    writeParquet(x, out2)
    fields <- .pc_resource(jsonlite::read_json(file.path(out2, "datapackage.json")), "samples")$schema$fields
    kf <- fields[[which(vapply(fields, `[[`, "", "name") == "k")]]
    expect_identical(kf$type, "integer")
})

test_that("a missing key that the reader needs is named, by the reader and by checkParquet", {
    drop <- function(resource, key) {
        out <- .pc_package()
        .pc_edit_resource(out, resource, function(r) { r$schema[[key]] <- NULL; r })
        out
    }
    cases <- list(list("samples", "sortOrder", "sortOrder"),
                  list("features", "sortOrder", "sortOrder"),
                  list("sample_embeddings", "primaryKey", "primaryKey"),
                  list("sample_embeddings", "sortOrder", "sortOrder"),
                  list("counts", "foreignKeys", "foreignKeys or sortOrder"))
    for (cs in cases) {
        out <- drop(cs[[1L]], cs[[2L]])
        expect_error(readParquet(out), cs[[3L]], info = paste(cs[[1L]], cs[[2L]]))
        p <- .pc_problems(out, deep = FALSE)
        expect_true(any(p$check == "manifest" & grepl(cs[[3L]], p$message)),
                    info = paste(cs[[1L]], cs[[2L]]))
        unlink(out, recursive = TRUE)
    }
})

test_that("a resource that is not read is said on read and by checkParquet", {
    out <- .pc_package(extra = list(tab = data.frame(a = 1:2)))
    on.exit(unlink(out, recursive = TRUE))
    # a second embedding of the samples: only the first is read
    .pc_copy(out, "sample_embeddings", "pca2")
    # a table of no dimension that nothing refers to
    .pc_copy(out, "samples", "orphan")
    .pc_manifest(out, function(dp) {
        e <- .pc_resource(dp, "sample_embeddings"); e$name <- "pca2"; e$path <- "pca2"
        o <- .pc_resource(dp, "samples"); o$name <- "orphan"; o$path <- "orphan"
        o$dimension <- "unbound"
        dp$resources <- c(dp$resources, list(e), list(o))
        dp
    })
    expect_warning(x <- readParquet(out), class = "biocduckdb_lossy_warning")
    msgs <- character()
    withCallingHandlers(readParquet(out), warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
    expect_true(any(grepl("'pca2'", msgs)))
    expect_true(any(grepl("'orphan'", msgs)))
    expect_false(any(grepl("'tab'|unbound_tab", msgs)))
    p <- .pc_problems(out, deep = FALSE, level = "warning")
    expect_setequal(p$resource[p$check == "unread"], c("pca2", "orphan"))
})

test_that("a link inside a resource that leads out of the package is refused", {
    skip_on_os("windows")
    out <- .pc_package()
    outside <- tempfile()
    dir.create(outside)
    on.exit(unlink(c(out, outside), recursive = TRUE))
    file.copy(.pc_part(out, "samples"), file.path(outside, "part-9.parquet"))
    expect_true(file.symlink(file.path(outside, "part-9.parquet"),
                             file.path(out, "samples", "part-9.parquet")))
    expect_error(readParquet(out), "link that leads outside the package",
                 class = "biocduckdb_resource_error")
    p <- .pc_problems(out, deep = FALSE)
    expect_true(any(p$check == "links" & grepl("samples/part-9", p$message, fixed = TRUE)))
    # a link that stays inside is fine
    unlink(file.path(out, "samples", "part-9.parquet"))
    file.symlink(.pc_part(out, "samples"), file.path(out, "samples", "alias"))
    expect_error(.checkInsidePackage(out, file.path(out, "samples"), "samples"), NA)
})

test_that("checkParquet(deep = TRUE) finds what the readers fail on or misread", {
    cases <- list(
        sample_outside = function(o) .pc_set(o, "assay_counts", "__sample__", function(v) c(99L, v[-1L])),
        feature_outside = function(o) .pc_set(o, "assay_counts", "__feature__", function(v) c(99L, v[-1L])),
        null_value = function(o) .pc_set(o, "assay_counts", "value", function(v) c(NA, v[-1L])),
        dup_names = function(o) .pc_set(o, "samples", "__name__", rep("c1", 10L)),
        null_name = function(o) .pc_set(o, "samples", "__name__", c(NA, paste0("c", 2:10))),
        embedding_keys = function(o) .pc_set(o, "sample_embeddings", "__sample__", c(50L, 2:10)),
        ragged = function(o) .pc_set(o, "sample_embeddings", "PCA",
                                     c(list(0.5), rep(list(c(0.5, 1)), 9L))),
        category = function(o) .pc_set(o, "samples", "grp", c("zzz", rep("a", 9L))))
    expected <- c(sample_outside = "coordinates", feature_outside = "coordinates",
                  null_value = "values", dup_names = "names", null_name = "names",
                  embedding_keys = "embedding", ragged = "embedding", category = "categories")
    for (nm in names(cases)) {
        out <- .pc_package()
        cases[[nm]](out)
        deep <- .pc_problems(out, deep = TRUE)
        expect_true(expected[[nm]] %in% deep$check, info = nm)
        # the cheap check reads no column, so it does not see these
        expect_false(expected[[nm]] %in% .pc_problems(out, deep = FALSE)$check, info = nm)
        unlink(out, recursive = TRUE)
    }
})

test_that("a declared type or integer width that the file does not hold is a problem", {
    out <- .pc_package()
    on.exit(unlink(out, recursive = TRUE))
    .pc_edit_resource(out, "samples", function(r) {
        for (i in seq_along(r$schema$fields)) {
            f <- r$schema$fields[[i]]
            if (identical(f$name, "n")) r$schema$fields[[i]]$type <- "string"
            if (identical(f$name, "__sample__")) r$schema$fields[[i]]$arrowType <- "int32"
        }
        r
    })
    p <- .pc_problems(out, deep = FALSE)
    expect_true(any(p$check == "types" & grepl("'n' is declared string", p$message)))
    expect_true(any(p$check == "types" & grepl("'__sample__' is declared int32", p$message)))
})

test_that("a number that JSON cannot hold, or a value that is missing, is not lost without a word", {
    out <- tempfile()
    on.exit(unlink(out, recursive = TRUE))
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(1:4, 2, 2, dimnames = list(c("a", "b"), c("x", "y")))))
    S4Vectors::metadata(se) <- list(nan = NaN, inf = Inf, ninf = -Inf, ok = 1.5)
    expect_no_warning(writeParquet(se, out))
    md <- S4Vectors::metadata(readParquet(out))
    expect_identical(md$nan, NaN)
    expect_identical(md$inf, Inf)
    expect_identical(md$ninf, -Inf)
    expect_identical(md$ok, 1.5)

    for (what in list(list(gone = NULL), list(na = NA_character_), list(na = NA_real_),
                      list(e = list()), list(v = c(1, NaN, 3)))) {
        nm <- names(what)
        out2 <- tempfile()
        on.exit(unlink(out2, recursive = TRUE), add = TRUE)
        S4Vectors::metadata(se) <- what
        if (is.null(what[[1L]]) && !is.list(what[[1L]])) S4Vectors::metadata(se) <- list(gone = NULL)
        expect_warning(writeParquet(se, out2), class = "biocduckdb_lossy_warning", info = nm)
    }
})

test_that("the stubs that scibis writes for a non-finite number and an empty array are read as such", {
    out <- .pc_package(extra = list(a = 1))
    on.exit(unlink(out, recursive = TRUE))
    .pc_manifest(out, function(dp) {
        dp$annotations <- list(
            nan = list("__type__" = "nonfinite_float", value = "nan"),
            inf = list("__type__" = "nonfinite_float", value = "inf"),
            ninf = list("__type__" = "nonfinite_float", value = "-inf"),
            empty = list("__type__" = "empty_array", dtype = "float64", shape = list(0)),
            nested = list("__type__" = "nested_mapping",
                          children = list(x = list("__type__" = "nonfinite_float", value = "inf"))))
        dp
    })
    md <- S4Vectors::metadata(readParquet(out))
    expect_identical(md$nan, NaN)
    expect_identical(md$inf, Inf)
    expect_identical(md$ninf, -Inf)
    expect_identical(md$empty, numeric())
    expect_identical(md$nested$x, Inf)
})
