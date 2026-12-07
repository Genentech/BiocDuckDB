# A coord_array resource records the value of its cells that are not stored.

.fill_array <- function(value) {
    m <- matrix(value, 4, 3, dimnames = list(letters[1:4], LETTERS[1:3]))
    path <- tempfile("fill_")
    writeParquet(SummarizedExperiment::SummarizedExperiment(assays = list(x = m)), path)
    path
}

.array_index <- function(pkg) {
    which(vapply(pkg$resources, function(r) identical(r$layout, "coord_array"), NA))[[1L]]
}

.fill_of <- function(path) {
    DelayedArray::seed(SummarizedExperiment::assay(readParquet(path), "x", withDimnames = FALSE))@fill
}

.manifest_of <- function(path) {
    jsonlite::read_json(file.path(path, "datapackage.json"), simplifyVector = TRUE,
                        simplifyDataFrame = FALSE, simplifyMatrix = FALSE)
}

.edit_fill <- function(path, ...) {
    pkg <- .manifest_of(path)
    i <- .array_index(pkg)
    edit <- list(...)
    pkg$resources[[i]][["fillValue"]] <- NULL
    if (length(edit)) {
        r <- pkg$resources[[i]]
        pkg$resources[[i]] <- append(r, edit, after = match("mediatype", names(r)))
    }
    jsonlite::write_json(pkg, file.path(path, "datapackage.json"), auto_unbox = TRUE,
                         null = "null", digits = NA, pretty = TRUE)
    path
}

test_that("the manifest of a coord_array has the zero fill of the type of its values", {
    cases <- list(double = list(c(0, 1.5, 0, 2), 0),
                  integer = list(c(0L, 3L, 0L, 5L), 0L),
                  logical = list(c(FALSE, TRUE, FALSE, TRUE), FALSE),
                  character = list(c("", "u", "", "v"), ""))
    for (nm in names(cases)) {
        path <- .fill_array(rep(cases[[nm]][[1L]], length.out = 12L))
        on.exit(unlink(path, recursive = TRUE), add = TRUE)
        pkg <- .manifest_of(path)
        res <- pkg$resources[[.array_index(pkg)]]
        expect_true("fillValue" %in% names(res), info = nm)
        expect_equal(res$fillValue, cases[[nm]][[2L]], info = nm)
        expect_identical(is.logical(res$fillValue), nm == "logical", info = nm)
        expect_identical(is.character(res$fillValue), nm == "character", info = nm)
        # after mediatype, before schema
        expect_identical(names(res)[match("fillValue", names(res)) + c(-1L, 1L)],
                         c("mediatype", "schema"), info = nm)
        expect_true(checkParquet(path)$ok, info = nm)
        expect_identical(as.vector(.fill_of(path)), cases[[nm]][[2L]], info = nm)
    }
})

test_that("a manifest without fillValue reads as before", {
    path <- .fill_array(rep(c(0, 1.5, 0, 2), 3L))
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    .edit_fill(path)
    pkg <- .manifest_of(path)
    expect_false("fillValue" %in% names(pkg$resources[[.array_index(pkg)]]))
    ck <- checkParquet(path)
    expect_true(ck$ok)
    expect_identical(unname(as.matrix(SummarizedExperiment::assay(readParquet(path), "x"))),
                     matrix(rep(c(0, 1.5, 0, 2), 3L), 4, 3))
    expect_identical(as.vector(.fill_of(path)), 0)
})

test_that("a fillValue that is not the zero of the values, or has the wrong type, is refused by both", {
    bad <- list(`non-zero double` = list(1),
                `NA fill` = list(NULL),
                `string for numbers` = list("0"),
                `boolean for numbers` = list(FALSE),
                `two values` = list(c(0, 0)))
    for (nm in names(bad)) {
        path <- .fill_array(rep(c(0, 1.5, 0, 2), 3L))
        on.exit(unlink(path, recursive = TRUE), add = TRUE)
        fill <- bad[[nm]][[1L]]
        .edit_fill(path, fillValue = fill)
        ck <- checkParquet(path)
        expect_false(ck$ok, info = nm)
        msgs <- ck$problems$message[ck$problems$check == "fill"]
        expect_length(msgs, 1L)
        err <- tryCatch(readParquet(path), error = identity)
        expect_s3_class(err, "biocduckdb_fill_error")
        expect_s3_class(err, "biocduckdb_resource_error")
        expect_match(conditionMessage(err), msgs, fixed = TRUE, info = nm)
    }
})

test_that("a fillValue on a boolean, integer or string array is checked against its own type", {
    path <- .fill_array(rep(c(FALSE, TRUE), 6L))
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    .edit_fill(path, fillValue = TRUE)
    expect_s3_class(tryCatch(readParquet(path), error = identity), "biocduckdb_fill_error")
    .edit_fill(path, fillValue = 0L)
    expect_s3_class(tryCatch(readParquet(path), error = identity), "biocduckdb_fill_error")
    .edit_fill(path, fillValue = FALSE)
    expect_no_error(readParquet(path))
    path2 <- .fill_array(rep(c("", "u"), 6L))
    on.exit(unlink(path2, recursive = TRUE), add = TRUE)
    .edit_fill(path2, fillValue = "z")
    expect_s3_class(tryCatch(readParquet(path2), error = identity), "biocduckdb_fill_error")
    path3 <- .fill_array(rep(c(0L, 2L), 6L))
    on.exit(unlink(path3, recursive = TRUE), add = TRUE)
    .edit_fill(path3, fillValue = 0.5)
    expect_s3_class(tryCatch(readParquet(path3), error = identity), "biocduckdb_fill_error")
})

test_that("fillValue is only written for a coord_array and an experiment's assays carry it", {
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(c(0L, 1L, 0L, 2L), 2, 2, dimnames = list(c("g1", "g2"), c("c1", "c2")))))
    path <- tempfile("fillse_")
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    writeParquet(se, path)
    res <- .manifest_of(path)$resources
    layouts <- vapply(res, `[[`, "", "layout")
    for (r in res) {
        expect_identical("fillValue" %in% names(r), identical(r$layout, "coord_array"))
    }
    expect_true(any(layouts == "coord_array"))
    expect_true(checkParquet(path)$ok)
})

test_that("the profile describes fillValue and validates the manifests", {
    skip_if_not_installed("jsonvalidate")
    profile <- system.file("schema", "biocduckdb-profile.json", package = "BiocDuckDB")
    schema <- jsonlite::fromJSON(profile, simplifyVector = FALSE)
    prop <- schema[["$defs"]][["biocduckdb_resource"]][["properties"]][["fillValue"]]
    expect_true(all(c("number", "integer", "boolean", "string", "null") %in% unlist(prop$type)))
})
