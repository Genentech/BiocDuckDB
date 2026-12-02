# The museum: packages that are frozen (see museum/build-museum.R), and that every
# version of the reader has to read as they are. A failure here is a defect of the
# reader, or a change of the format that needs a revision of the profile. It is
# never a reason to rebuild the museum.

.museum <- function(name) testthat::test_path("museum", name)

.museum_counts <- function() {
    matrix(as.integer((seq_len(60) * 7L) %% 11L), 6L, 10L,
           dimnames = list(paste0("gene", 1:6), paste0("s", 1:10)))
}

for (pkg in c("rev2_se", "rev1_se")) {
    local({
        pkg <- pkg
        test_that(paste0("museum ", pkg, " is read as it was written"), {
            expect_no_warning(se <- readParquet(.museum(pkg)))
            expect_s4_class(se, "SummarizedExperiment")
            expect_identical(dim(se), c(6L, 10L))
            expect_identical(rownames(se), paste0("gene", 1:6))
            expect_identical(colnames(se), paste0("s", 1:10))
            expect_identical(SummarizedExperiment::assayNames(se), "counts")
            expect_equal(unname(as.matrix(SummarizedExperiment::assay(se, "counts"))),
                         unname(.museum_counts()))
            expect_identical(unname(as.character(SummarizedExperiment::colData(se)[["group"]])),
                             rep(c("a", "b"), 5L))
            expect_identical(unname(as.character(SummarizedExperiment::rowData(se)[["symbol"]])),
                             paste0("G", 1:6))
        })

        test_that(paste0("museum ", pkg, " passes the deep check"), {
            chk <- checkParquet(.museum(pkg), deep = TRUE)
            expect_true(chk[["ok"]])
            expect_false(any(chk[["problems"]][["level"]] %in% c("error", "warning")))
        })
    })
}

test_that("museum rev2_se carries its stamps, and rev1_se is informational", {
    chk2 <- checkParquet(.museum("rev2_se"))
    expect_false(any(chk2[["problems"]][["check"]] == "stamps"))
    chk1 <- checkParquet(.museum("rev1_se"))
    expect_true(chk1[["ok"]])
    expect_true(any(chk1[["problems"]][["check"]] == "revision" & chk1[["problems"]][["level"]] == "info"))
    expect_true(any(chk1[["problems"]][["check"]] == "stamps" & chk1[["problems"]][["level"]] == "info"))
})

test_that("museum packages are not changed by reading them", {
    before <- tools::md5sum(list.files(.museum("rev2_se"), recursive = TRUE, full.names = TRUE))
    suppressWarnings(readParquet(.museum("rev2_se")))
    checkParquet(.museum("rev2_se"), deep = TRUE)
    after <- tools::md5sum(list.files(.museum("rev2_se"), recursive = TRUE, full.names = TRUE))
    expect_identical(unname(before), unname(after))
})
