# What checkParquet() and readParquet() say about a set of damaged packages, as
# recorded before their statistics were rewritten as one statement each
# (golden/checkParquet-golden.rds, made by helper-golden-cases.R). The text and the
# rows must stay the same: a statistic that is computed another way may not
# change what is reported.

skip_if_not_installed("SingleCellExperiment")
skip_if_not_installed("jsonlite")

test_that("checkParquet() and readParquet() say the same about damaged packages as when recorded", {
    golden <- lapply(readRDS(test_path("golden", "checkParquet-golden.rds")), golden_requote)
    cases <- golden_cases()
    expect_setequal(names(golden), names(cases))
    for (nm in names(golden)) {
        o <- golden_base()
        cases[[nm]](o)
        got <- golden_observe(o)
        unlink(o, recursive = TRUE)
        # the one addition since the record: a statistic that cannot be computed is
        # said ("unverified"; see test-grid-and-markers.R). It can only appear for a
        # package that is damaged enough for a statistic to fail.
        said <- function(p) {
            p <- p[p[["check"]] != "unverified" | is.na(p[["check"]]), , drop = FALSE]
            rownames(p) <- NULL
            p
        }
        if (nm == "clean") expect_false(any(got$deep[["check"]] == "unverified"))
        expect_identical(said(got$shallow), golden[[nm]]$shallow, info = paste(nm, "shallow"))
        expect_identical(said(got$deep), golden[[nm]]$deep, info = paste(nm, "deep"))
        expect_identical(got$read, golden[[nm]]$read, info = paste(nm, "read"))
    }
})
