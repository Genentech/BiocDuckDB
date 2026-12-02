# The manifest contradicting itself, a package newer than the reader, a resource
# that is a link out of the package, a write over the package that the object
# reads from, a coordinate held twice, and the classes of the conditions.

.mg_se <- function() {
    set.seed(3)
    SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(rpois(60, 5), 6, 10)),
        colData = S4Vectors::DataFrame(g = rep(c("a", "b"), 5)))
}

.mg_package <- function(se = .mg_se()) {
    d <- tempfile("mg")
    writeParquet(se, d)
    d
}

# a copy of the package at 'd' whose manifest has been changed by 'f'
.mg_mutate <- function(d, f) {
    out <- tempfile("mgcopy")
    dir.create(out)
    file.copy(d, out, recursive = TRUE)
    p <- file.path(out, basename(d))
    mf <- file.path(p, "datapackage.json")
    j <- jsonlite::read_json(mf, simplifyVector = FALSE)
    jsonlite::write_json(f(j), mf, auto_unbox = TRUE, null = "null")
    p
}

# the first error or warning that 'expr' signals (not messages or lifecycle signals)
.mg_cond <- function(expr) tryCatch(expr, error = function(e) e, warning = function(w) w)

.mg_resource <- function(j, name) {
    which(vapply(j[["resources"]], function(r) identical(r[["name"]], name), logical(1L)))
}

test_that("a manifest that contradicts itself is refused by the reader and the check, with the same words", {
    d <- .mg_package()
    on.exit(unlink(d, recursive = TRUE))
    cases <- list(
        "primaryKey of a field that is not there" = list(
            f = function(j) { j[["resources"]][[.mg_resource(j, "samples")]][["schema"]][["primaryKey"]] <- "zzz"; j },
            msg = "resource 'samples': 'schema\\$primaryKey' names 'zzz', which is not in the fields"),
        "foreign key to a resource that is not there" = list(
            f = function(j) {
                i <- .mg_resource(j, "features")
                j[["resources"]][[i]][["schema"]][["foreignKeys"]] <-
                    list(list(fields = "__feature__", reference = list(resource = "nope", fields = "x")))
                j },
            msg = "resource 'features': a foreign key names the resource 'nope', which is not in the package"),
        "foreignKeys that is not an array of objects" = list(
            f = function(j) { j[["resources"]][[.mg_resource(j, "features")]][["schema"]][["foreignKeys"]] <- 5L; j },
            msg = "resource 'features': 'schema\\$foreignKeys' must be an array of objects"),
        "fields that is not an array of objects" = list(
            f = function(j) { j[["resources"]][[.mg_resource(j, "samples")]][["schema"]][["fields"]] <- 5L; j },
            msg = "resource 'samples': 'schema\\$fields' must be an array of objects"),
        "an empty sortOrder" = list(
            f = function(j) { j[["resources"]][[.mg_resource(j, "samples")]][["schema"]][["sortOrder"]] <- list(); j },
            msg = "resource 'samples': 'schema\\$sortOrder' must be a non-empty array"))
    for (nm in names(cases)) {
        p <- .mg_mutate(d, cases[[nm]][["f"]])
        err <- .mg_cond(readParquet(p))
        expect_s3_class(err, "biocduckdb_manifest_error")
        expect_s3_class(err, "biocduckdb_error")
        expect_match(conditionMessage(err), cases[[nm]][["msg"]], info = nm)
        chk <- checkParquet(p)
        expect_false(chk[["ok"]], info = nm)
        expect_match(chk[["problems"]][["message"]][chk[["problems"]][["check"]] == "manifest"][1L],
                     cases[[nm]][["msg"]], info = nm)
        unlink(dirname(p), recursive = TRUE)
    }
})

test_that("more than five problems of a manifest are counted, not all listed", {
    d <- .mg_package()
    on.exit(unlink(d, recursive = TRUE))
    p <- .mg_mutate(d, function(j) {
        for (i in seq_along(j[["resources"]]))
            j[["resources"]][[i]][["schema"]][["primaryKey"]] <- "zzz"
        j[["resources"]] <- c(j[["resources"]], lapply(1:4, function(k) {
            r <- j[["resources"]][[1L]]; r[["name"]] <- paste0("extra", k); r[["path"]] <- paste0("extra", k); r }))
        j
    })
    err <- .mg_cond(readParquet(p))
    expect_match(conditionMessage(err), "; and [0-9]+ more")
    unlink(dirname(p), recursive = TRUE)
})

test_that("a package of a newer revision and another profile are warned of at read and listed by the check, and an unknown model is information", {
    d <- .mg_package()
    on.exit(unlink(d, recursive = TRUE))

    p <- .mg_mutate(d, function(j) { j[["writer"]][["format_revision"]] <- 9L; j })
    w <- .mg_cond(readParquet(p))
    expect_s3_class(w, "biocduckdb_format_warning")
    expect_s3_class(w, "biocduckdb_warning")
    expect_match(conditionMessage(w), "follows revision 9")
    chk <- checkParquet(p)
    expect_true(chk[["ok"]])
    expect_true(any(chk[["problems"]][["check"]] == "revision" & chk[["problems"]][["level"]] == "warning"))
    unlink(dirname(p), recursive = TRUE)

    # an unknown model is supported (it reads as a list), so the reader does not
    # warn; the check says so as information
    p <- .mg_mutate(d, function(j) { j[["model"]] <- "frob"; j })
    expect_no_warning(x <- readParquet(p))
    expect_s4_class(x, "SimpleList")
    chk <- checkParquet(p)
    expect_true(chk[["ok"]])
    expect_identical(chk[["problems"]][["level"]][chk[["problems"]][["check"]] == "model"], "info")
    unlink(dirname(p), recursive = TRUE)

    p <- .mg_mutate(d, function(j) {
        j[["$schema"]] <- "https://datapackage.org/profiles/1.0/datapackage.json"; j })
    w <- .mg_cond(readParquet(p))
    expect_s3_class(w, "biocduckdb_format_warning")
    expect_match(conditionMessage(w), "version 1 of the Data Package profile")
    unlink(dirname(p), recursive = TRUE)

    # a package that is as it should be does not warn
    expect_no_warning(readParquet(d))
})

test_that("a resource that is a link out of the package is refused, and a link inside is read", {
    d <- .mg_package()
    other <- tempfile("mgother")
    on.exit(unlink(c(d, other), recursive = TRUE))
    skip_if(.Platform$OS.type == "windows", "symbolic links")

    # every resource is a link to another package's directory
    dir.create(other)
    file.copy(file.path(d, "datapackage.json"), other)
    for (e in setdiff(list.files(d), "datapackage.json")) {
        file.symlink(normalizePath(file.path(d, e)), file.path(other, e))
    }
    err <- tryCatch(readParquet(other), error = function(e) e)
    expect_s3_class(err, "biocduckdb_resource_error")
    expect_s3_class(err, "biocduckdb_error")
    expect_match(conditionMessage(err), "is a link that leads outside the package")
    chk <- checkParquet(other)
    expect_false(chk[["ok"]])
    expect_true(any(chk[["problems"]][["check"]] == "links"))

    # a link that stays inside the package is read
    inside <- tempfile("mginside")
    on.exit(unlink(inside, recursive = TRUE), add = TRUE)
    dir.create(inside)
    file.copy(list.files(d, full.names = TRUE), inside, recursive = TRUE)
    mf <- file.path(inside, "datapackage.json")
    j <- jsonlite::read_json(mf, simplifyVector = FALSE)
    i <- .mg_resource(j, "samples")
    file.rename(file.path(inside, "samples"), file.path(inside, "samples_real"))
    file.symlink(file.path(inside, "samples_real"), file.path(inside, "samples"))
    expect_identical(dim(readParquet(inside)), c(6L, 10L))
    expect_true(checkParquet(inside)[["ok"]])

    # and the package itself reached through a link
    via <- tempfile("mgvia")
    on.exit(unlink(via), add = TRUE)
    file.symlink(d, via)
    expect_identical(dim(readParquet(via)), c(6L, 10L))
})

test_that("writing over the package that the object reads from is refused, and nothing is changed", {
    d <- .mg_package()
    on.exit(unlink(d, recursive = TRUE))
    before <- sort(list.files(d, recursive = TRUE))
    stamp <- unname(tools::md5sum(file.path(d, "datapackage.json")))

    lazy <- readParquet(d)
    err <- tryCatch(writeParquet(lazy[, 2:5], d, overwrite = TRUE), error = function(e) e)
    expect_s3_class(err, "biocduckdb_overwrite_error")
    expect_s3_class(err, "biocduckdb_error")
    expect_match(conditionMessage(err), "reads from it")
    expect_match(conditionMessage(err), "Write to a new path")
    expect_identical(sort(list.files(d, recursive = TRUE)), before)
    expect_identical(unname(tools::md5sum(file.path(d, "datapackage.json"))), stamp)
    expect_identical(dim(readParquet(d)), c(6L, 10L))

    # the same object, whole, and when it was reached by another spelling of the path
    expect_error(writeParquet(lazy, d, overwrite = TRUE), class = "biocduckdb_overwrite_error")
    expect_error(writeParquet(lazy, file.path(d, "."), overwrite = TRUE),
                 class = "biocduckdb_overwrite_error")
    expect_error(writeParquet(lazy, paste0(d, "/"), overwrite = TRUE),
                 class = "biocduckdb_overwrite_error")

    # a computed assay reads from the package too
    lazy2 <- lazy
    SummarizedExperiment::assay(lazy2, "twice") <- SummarizedExperiment::assay(lazy, "counts") * 2
    expect_error(writeParquet(lazy2, d, overwrite = TRUE), class = "biocduckdb_overwrite_error")
})

test_that("an object that does not read the package is written over it, and a lazy one is written elsewhere", {
    d <- .mg_package()
    other <- .mg_package(.mg_se()[1:4, ])
    on.exit(unlink(c(d, other), recursive = TRUE))

    # in memory
    writeParquet(.mg_se()[1:5, ], d, overwrite = TRUE)
    expect_identical(dim(readParquet(d)), c(5L, 10L))
    # lazy, but from another package
    writeParquet(readParquet(other), d, overwrite = TRUE)
    expect_identical(dim(readParquet(d)), c(4L, 10L))
    # lazy from this one, to a new path
    out <- tempfile("mgout")
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    writeParquet(readParquet(d)[, 2:5], out)
    expect_identical(dim(readParquet(out)), c(4L, 4L))
})

test_that("a coordinate held twice is found by the deep check", {
    d <- .mg_package()
    on.exit(unlink(d, recursive = TRUE))
    expect_false(any(checkParquet(d, deep = TRUE)[["problems"]][["check"]] == "duplicates"))

    # every entry written again, as an append with an overlapping offset does
    part <- list.files(file.path(d, "assay_counts"), "[.]parquet$", full.names = TRUE)[1L]
    file.copy(part, file.path(dirname(part), "part-copy.parquet"))
    chk <- checkParquet(d, deep = TRUE)
    dup <- chk[["problems"]][chk[["problems"]][["check"]] == "duplicates", ]
    expect_identical(nrow(dup), 1L)
    expect_identical(dup[["level"]], "error")
    expect_identical(dup[["resource"]], "counts")
    expect_match(dup[["message"]], "held 2 times")
    # the shallow check does not read the data
    expect_false(any(checkParquet(d)[["problems"]][["check"]] == "duplicates"))
})

test_that("every condition class that the package names inherits its root", {
    d <- .mg_package()
    on.exit(unlink(d, recursive = TRUE))

    cond <- .mg_cond
    # manifest and resource errors
    expect_s3_class(cond(readParquet(tempfile())), "biocduckdb_manifest_error")
    expect_s3_class(cond(readParquet(tempfile())), "biocduckdb_error")
    gone <- tempfile("gone"); dir.create(gone); file.copy(d, gone, recursive = TRUE)
    unlink(file.path(gone, basename(d), "samples"), recursive = TRUE)
    e <- cond(readParquet(file.path(gone, basename(d))))
    expect_s3_class(e, "biocduckdb_resource_error")
    expect_s3_class(e, "biocduckdb_error")

    # stamps: a file that was added
    part <- list.files(file.path(d, "assay_counts"), "[.]parquet$", full.names = TRUE)[1L]
    file.copy(part, file.path(dirname(part), "part-copy.parquet"))
    e <- cond(readParquet(d))
    expect_s3_class(e, "biocduckdb_stamp_error")
    expect_s3_class(e, "biocduckdb_resource_error")
    expect_s3_class(e, "biocduckdb_error")
    old <- options(BiocDuckDB.check_stamps = "warn")
    on.exit(options(old), add = TRUE)
    w <- cond(readParquet(d))
    expect_s3_class(w, "biocduckdb_stamp_warning")
    expect_s3_class(w, "biocduckdb_warning")

    # data that is not written is a lossy warning
    se <- .mg_se()
    S4Vectors::metadata(se)$env <- new.env()
    w <- cond(writeParquet(se, tempfile("lossy")))
    expect_s3_class(w, "biocduckdb_lossy_warning")
    expect_s3_class(w, "biocduckdb_warning")
    expect_match(conditionMessage(w), "Skipping")
})
