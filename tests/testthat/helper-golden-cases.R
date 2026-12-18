# Packages written by the R writers and then damaged in one way each, with what
# checkParquet() and readParquet() say about them, recorded before the checks
# were rewritten as one statement each. golden_observe() summarizes what a
# package says; test-checkParquet-golden.R compares it with the record.

golden_base <- function() {
    set.seed(1)
    m <- matrix(rpois(60, 3), 6, 10, dimnames = list(paste0("g", 1:6), paste0("c", 1:10)))
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = m))
    SummarizedExperiment::colData(sce)$grp <- factor(rep(c("a", "b"), 5))
    SummarizedExperiment::colData(sce)$k <- 1:10
    SummarizedExperiment::rowData(sce)$sym <- paste0("S", 1:6)
    SingleCellExperiment::reducedDim(sce, "PCA") <- matrix(seq_len(20) / 7, 10, 2)
    out <- tempfile("golden")
    writeParquet(sce, out)
    out
}

golden_manifest <- function(path, FUN) {
    f <- file.path(path, "datapackage.json")
    dp <- jsonlite::read_json(f, simplifyVector = TRUE, simplifyDataFrame = FALSE,
                              simplifyMatrix = FALSE)
    jsonlite::write_json(FUN(dp), f, auto_unbox = TRUE, null = "null", digits = NA)
    invisible(path)
}

golden_set <- function(path, resource, column, values) {
    f <- list.files(file.path(path, resource), pattern = "[.]parquet$", full.names = TRUE)[1L]
    tab <- arrow::read_parquet(f, as_data_frame = FALSE)
    if (is.function(values)) values <- values(tab[[column]]$as_vector())
    cols <- lapply(names(tab), function(n) {
        if (n != column) return(tab[[n]])
        type <- tab$schema$GetFieldByName(n)$type
        if (inherits(type, "DictionaryType")) arrow::Array$create(values)
        else arrow::Array$create(values, type = type)
    })
    names(cols) <- names(tab)
    arrow::write_parquet(do.call(arrow::arrow_table, cols), f)
    invisible(path)
}

golden_cases <- function() {
    list(
        clean = function(o) NULL,
        sample_outside = function(o) golden_set(o, "assay_counts", "__sample__", function(v) c(99L, v[-1L])),
        feature_outside = function(o) golden_set(o, "assay_counts", "__feature__", function(v) c(99L, v[-1L])),
        null_value = function(o) golden_set(o, "assay_counts", "value", function(v) c(NA, v[-1L])),
        dup_coord = function(o) {
            golden_set(o, "assay_counts", "__sample__", function(v) c(v[1L], v[-1L]))
            golden_set(o, "assay_counts", "__feature__", function(v) c(v[1L], v[1L], v[-(1:2)]))
            golden_set(o, "assay_counts", "__sample__", function(v) c(v[1L], v[1L], v[-(1:2)]))
        },
        dup_names = function(o) golden_set(o, "samples", "__name__", rep("c1", 10L)),
        null_name = function(o) golden_set(o, "samples", "__name__", c(NA, paste0("c", 2:10))),
        embedding_keys = function(o) golden_set(o, "sample_embeddings", "__sample__", c(50L, 2:10)),
        ragged = function(o) golden_set(o, "sample_embeddings", "PCA", c(list(0.5), rep(list(c(0.5, 1)), 9L))),
        category = function(o) golden_set(o, "samples", "grp", c("zzz", rep("a", 9L))),
        gap_feature_keys = function(o) golden_set(o, "features", "__feature__", c(1:5, 7L)),
        dup_sample_keys = function(o) golden_set(o, "samples", "__sample__", c(1L, 1L, 3:10)),
        null_feature_key = function(o) golden_set(o, "features", "__feature__", c(NA, 2:6)),
        extra_part = function(o) file.copy(file.path(o, "assay_counts", "part-0.parquet"),
                                          file.path(o, "assay_counts", "part-1.parquet")),
        stamps_stripped = function(o) golden_manifest(o, function(dp) {
            dp$resources <- lapply(dp$resources, function(r) { r$parts <- NULL; r$rows <- NULL; r })
            dp
        }),
        missing_assay_file = function(o) unlink(file.path(o, "assay_counts", "part-0.parquet")),
        marker_top = function(o) file.create(file.path(o, "assay_counts", "_INCOMPLETE"))
    )
}

# what a package says, with the path of the package taken out of the text
golden_observe <- function(path) {
    # the repeated coordinate that is named is whichever a parallel GROUP BY meets first
    clean <- function(x) {
        x <- gsub(path, "<pkg>", x, fixed = TRUE)
        x <- gsub("BiocDuckDB [0-9][0-9.]*", "BiocDuckDB <version>", x)
        x <- golden_quotes(x)
        sub("the coordinate \\([^)]*\\) is held", "the coordinate (<coordinates>) is held", x)
    }
    one <- function(deep) {
        p <- tryCatch(checkParquet(path, deep = deep)$problems,
                      error = function(e) data.frame(error = clean(conditionMessage(e))))
        if (!is.null(p[["message"]])) p[["message"]] <- clean(p[["message"]])
        rownames(p) <- NULL
        p
    }
    read <- function() {
        warned <- character()
        res <- withCallingHandlers(
            tryCatch({ readParquet(path); "read" },
                     error = function(e) paste0("error: ", clean(conditionMessage(e)))),
            warning = function(w) {
                warned <<- c(warned, clean(conditionMessage(w)))
                invokeRestart("muffleWarning")
            })
        list(result = res, warnings = warned)
    }
    list(shallow = one(FALSE), deep = one(TRUE), read = read())
}

# R writes the quotes of a message as curly ones in a UTF-8 session and as plain ones
# under R CMD check (useFancyQuotes is off there), so both are compared as plain
golden_quotes <- function(x) gsub("[\u2018\u2019]", "'", x)

golden_requote <- function(rec) {
    for (k in c("shallow", "deep")) {
        if (!is.null(rec[[k]][["message"]])) rec[[k]][["message"]] <- golden_quotes(rec[[k]][["message"]])
        if (!is.null(rec[[k]][["error"]])) rec[[k]][["error"]] <- golden_quotes(rec[[k]][["error"]])
    }
    rec$read$result <- golden_quotes(rec$read$result)
    rec$read$warnings <- golden_quotes(rec$read$warnings)
    rec
}
