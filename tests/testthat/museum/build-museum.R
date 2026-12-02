# Builds the museum: small packages that are frozen, and that every later version
# of the reader has to keep reading as they are. Run once, from this directory,
# with a BiocDuckDB that writes the revision to be kept, and commit the result:
#
#   Rscript build-museum.R
#
# Do not run it to "refresh" a package after a change of the format. A package
# that the reader refuses is the reader's defect, or a change of the format that
# needs a revision of the profile. The museum is what shows which.
#
#   rev2_se/  a SummarizedExperiment as revision 2 writes it: writer block, and the
#             parts and rows of each resource
#   rev1_se/  the same, as it was before the stamps: no writer block, no parts, no rows

suppressMessages({
    library(BiocDuckDB)
    library(SummarizedExperiment)
})

museum_se <- function() {
    counts <- matrix(as.integer((seq_len(60) * 7L) %% 11L), 6L, 10L,
                     dimnames = list(paste0("gene", 1:6), paste0("s", 1:10)))
    SummarizedExperiment(
        assays = list(counts = counts),
        rowData = S4Vectors::DataFrame(symbol = paste0("G", 1:6),
                                       row.names = rownames(counts)),
        colData = S4Vectors::DataFrame(group = rep(c("a", "b"), 5L),
                                       row.names = colnames(counts)))
}

unlink(c("rev2_se", "rev1_se"), recursive = TRUE)
writeParquet(museum_se(), "rev2_se")

# revision 1: the same package without what revision 2 added
dir.create("rev1_se")
file.copy(list.files("rev2_se", full.names = TRUE), "rev1_se", recursive = TRUE)
mf <- file.path("rev1_se", "datapackage.json")
j <- jsonlite::read_json(mf, simplifyVector = FALSE)
j[["writer"]] <- NULL
j[["resources"]] <- lapply(j[["resources"]], function(r) {
    r[["parts"]] <- NULL
    r[["rows"]] <- NULL
    r
})
jsonlite::write_json(j, mf, auto_unbox = TRUE, pretty = TRUE, null = "null")
