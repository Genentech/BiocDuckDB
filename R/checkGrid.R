### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### The grid of a partitioned assay
###
### An assay that is written in groups has one directory for each value of each
### group column, nested in the order of the manifest's 'partitioning':
###   <assay>/__sample__group__=2/__feature__group__=1/part-0.parquet
### A cell of the grid that holds no entry may have no file (the writer that
### partitions in DuckDB writes none) or an empty one, so a cell that is not there
### is not a problem. What is a problem is a file that is not in a cell of the grid,
### a file in a group that the dimension table does not have, and a file that holds
### keys of another group than its directory says.

.GRID_SKIP <- 5L

# the group values of the directories of each file, as a list of integer vectors
# (NA for a name that is not 'column=integer'), and whether each file is in the grid
.gridCells <- function(rel, partcols) {
    dirs <- strsplit(dirname(rel), "/", fixed = TRUE)
    groups <- lapply(dirs, function(d) {
        if (length(d) != length(partcols)) return(NULL)
        want <- paste0(partcols, "=")
        if (!all(startsWith(d, want))) return(NULL)
        val <- substring(d, nchar(want) + 1L)
        if (!all(grepl("^-?[0-9]+$", val))) return(NULL)
        setNames(as.numeric(val), partcols)
    })
    groups
}

.gridList <- function(x) {
    paste0(paste(sprintf("'%s'", head(x, .GRID_SKIP)), collapse = ", "),
           if (length(x) > .GRID_SKIP) sprintf(" and %d more", length(x) - .GRID_SKIP))
}

# Shallow: the names of the files of a partitioned assay. Reads no column.
.gridNameProblems <- function(full, res) {
    partcols <- unlist(res[["schema"]][["partitioning"]])
    if (!identical(res[["layout"]], "coord_array") || length(partcols) == 0L ||
        !is.character(partcols) || !dir.exists(full))
        return(list())
    files <- list.files(full, all.files = TRUE, recursive = TRUE)
    files <- setdiff(files, .incompleteMarkers(full))
    isPart <- grepl("[.](parquet|pq|parq)$", files, ignore.case = TRUE)
    out <- list()
    cells <- .gridCells(files[isPart], partcols)
    outside <- files[isPart][vapply(cells, is.null, NA)]
    if (length(outside))
        out[[length(out) + 1L]] <- list(level = "error", message = sprintf(
            "%d Parquet file%s %s not in a directory of the grid (%s): %s",
            length(outside), if (length(outside) == 1L) "" else "s",
            if (length(outside) == 1L) "is" else "are",
            paste(sprintf("'%s=<n>'", partcols), collapse = "/"), .gridList(outside)))
    stray <- files[!isPart]
    if (length(stray))
        out[[length(out) + 1L]] <- list(level = "warning", message = sprintf(
            "%d file%s in the assay %s not Parquet (a write that was killed leaves such files): %s",
            length(stray), if (length(stray) == 1L) "" else "s",
            if (length(stray) == 1L) "is" else "are", .gridList(stray)))
    out
}

# Deep: the files against the dimension tables, from the footers of the files.
#' @importFrom DBI dbGetQuery dbQuoteIdentifier dbQuoteString
#' @importFrom DuckDBDataFrame acquireDuckDBConn parquetPartFiles parquetSource
.gridFooterProblems <- function(path, res, resources) {
    partcols <- unlist(res[["schema"]][["partitioning"]])
    full <- file.path(path, res[["path"]])
    if (!identical(res[["layout"]], "coord_array") || length(partcols) == 0L ||
        !is.character(partcols) || !dir.exists(full))
        return(list())
    out <- list()
    add <- function(check, message)
        out[[length(out) + 1L]] <<- .problem(res[["name"]], "error", check, message)
    files <- parquetPartFiles(full)
    rel <- substring(files, nchar(full) + 2L)
    cells <- .gridCells(rel, partcols)
    ok <- !vapply(cells, is.null, NA)
    files <- files[ok]; rel <- rel[ok]; cells <- cells[ok]
    if (length(files) == 0L) return(out)
    conn <- acquireDuckDBConn()
    q <- function(x) as.character(dbQuoteIdentifier(conn, x))
    assayfields <- vapply(res[["schema"]][["fields"]], function(f) as.character(f[["name"]]), "")

    # For each group column: the dimension table that has it, the key it groups,
    # and the first and last key of each group.
    ranges <- list()
    for (p in partcols) {
        dim <- NULL
        for (r in resources) {
            if (identical(r[["name"]], res[["name"]]) || !identical(r[["layout"]], "data_frame")) next
            fn <- vapply(r[["schema"]][["fields"]], function(f) as.character(f[["name"]]), "")
            keys <- .schema_keycols(r[["schema"]])
            if (p %in% fn && length(keys) == 1L && keys %in% assayfields) { dim <- r; break }
        }
        if (is.null(dim)) next
        key <- .schema_keycols(dim[["schema"]])
        dpath <- file.path(path, dim[["path"]])
        if (!file.exists(dpath)) next
        got <- tryCatch(
            dbGetQuery(conn, sprintf("SELECT %1$s AS g, min(%2$s) AS lo, max(%2$s) AS hi FROM %3$s GROUP BY %1$s",
                                     q(p), q(key), parquetSource(dpath))),
            error = function(e) { .noteSkipped(dpath, e); NULL })
        if (!is.null(got)) ranges[[p]] <- list(key = key, table = dim[["name"]], got = got)
    }
    if (length(ranges) == 0L) return(out)

    # a group that the dimension table does not have
    for (p in names(ranges)) {
        have <- as.numeric(ranges[[p]][["got"]][["g"]])
        value <- vapply(cells, function(cl) cl[[p]], 0)
        unknown <- rel[!(value %in% have)]
        if (length(unknown))
            add("grid", sprintf("%d file%s in %s that '%s' does not have (its '%s' takes the values %s): %s",
                                length(unknown), if (length(unknown) == 1L) " is" else "s are",
                                if (length(unknown) == 1L) "a group" else "groups", ranges[[p]][["table"]], p,
                                paste(sort(have), collapse = ", "), .gridList(unknown)))
    }

    # the keys that each file holds, from its footer: the smallest and the largest
    keys <- vapply(ranges, `[[`, "", "key")
    lit <- function(x) as.character(dbQuoteString(conn, x))
    foot <- tryCatch({
        parts <- split(seq_along(files), ceiling(seq_along(files) / 2000L))
        do.call(rbind, lapply(parts, function(ix) dbGetQuery(conn, sprintf(
            "SELECT file_name AS f, path_in_schema AS k, min(TRY_CAST(stats_min_value AS DOUBLE)) AS lo, max(TRY_CAST(stats_max_value AS DOUBLE)) AS hi FROM parquet_metadata([%s]) WHERE path_in_schema IN (%s) GROUP BY file_name, path_in_schema",
            paste(lit(files[ix]), collapse = ", "), paste(lit(unique(keys)), collapse = ", ")))))
    }, error = function(e) { .noteSkipped(full, e); NULL })
    if (is.null(foot) || nrow(foot) == 0L) return(out)
    foot <- foot[!is.na(foot$lo) & !is.na(foot$hi), , drop = FALSE]   # an empty file has no statistics
    byfile <- match(foot$f, files)
    foot <- foot[!is.na(byfile), , drop = FALSE]; byfile <- byfile[!is.na(byfile)]
    wrong <- character()
    for (i in seq_len(nrow(foot))) {
        for (p in names(ranges)) {
            if (!identical(ranges[[p]][["key"]], foot$k[[i]])) next
            got <- ranges[[p]][["got"]]
            g <- got[as.numeric(got[["g"]]) == cells[[byfile[[i]]]][[p]], , drop = FALSE]
            if (nrow(g) == 1L && (foot$lo[[i]] < g[["lo"]] || foot$hi[[i]] > g[["hi"]]))
                wrong <- c(wrong, sprintf("%s (holds '%s' from %s to %s, and its group has %s to %s)",
                                          rel[[byfile[[i]]]], foot$k[[i]],
                                          format(foot$lo[[i]], scientific = FALSE),
                                          format(foot$hi[[i]], scientific = FALSE),
                                          format(g[["lo"]], scientific = FALSE),
                                          format(g[["hi"]], scientific = FALSE)))
        }
    }
    if (length(wrong))
        add("grid", sprintf("%d file%s hold%s keys outside the group of %s directory: %s",
                            length(wrong), if (length(wrong) == 1L) "" else "s",
                            if (length(wrong) == 1L) "s" else "", if (length(wrong) == 1L) "its" else "their",
                            .gridList(wrong)))
    out
}
