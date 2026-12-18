#' Check a Parquet Package Without Reading It Into Memory
#'
#' @description
#' Checks a package that \code{\link{writeParquet}} wrote, and reports what it
#' finds. It never raises an error for a problem of the package: every problem
#' is a row of the result. It reads the manifest, lists the files of each
#' resource and reads the footers of the Parquet files, which is metadata and
#' not data.
#'
#' @param path A character string, the directory of the package.
#' @param deep Logical. If \code{TRUE}, also reads the key column of the
#' \code{features} and \code{samples} tables to check that its values are the
#' integers 1 to n, each once, as \code{\link{readParquet}} does when it reads
#' the package, and the index columns of each array to check that no coordinate
#' is held twice, and, for a foreign key from one column to a column of another
#' resource, that each value is held there. \code{FALSE} does not read any
#' column.
#'
#' @details
#' The checks, and the \code{check} that names each:
#' \describe{
#'   \item{\code{manifest}}{\code{datapackage.json} can be read and is the shape
#'     that the readers walk, and it does not contradict itself: a
#'     \code{primaryKey} names a field of its resource, a foreign key names a
#'     resource that is in the package, and the lists of fields, keys and sort
#'     orders are lists of the right kind. \code{\link{readParquet}} refuses the
#'     same package with the same message.}
#'   \item{\code{incomplete}}{No \code{_INCOMPLETE} marker, in the package or in
#'     a resource, at the top of it or in any directory of it (a partitioned assay
#'     has one directory for each group): a write that was not finished.}
#'   \item{\code{unlisted}}{Every entry at the top of the directory is the
#'     manifest or a resource that the manifest lists.}
#'   \item{\code{revision}}{The \code{writer} block, and whether this package
#'     knows the \code{format_revision} that the package follows.}
#'   \item{\code{model}, \code{profile}}{The \code{model} is one that
#'     \code{\link{readParquet}} builds an object for (information when it is
#'     not: a model of one's own is read as a list of its resources, as does a
#'     misspelt one), and \code{$schema} names version 2 of the Data Package
#'     profile (a warning when it does not).}
#'   \item{\code{links}}{A resource directory is not a link that leads outside
#'     the package.}
#'   \item{\code{missing}}{Every resource that the manifest lists is in the
#'     package.}
#'   \item{\code{parts}, \code{rows}}{The number of Parquet files of a resource
#'     (see \code{\link[DuckDBDataFrame]{parquetPartFiles}}) and the number of
#'     their rows, from their footers, are what the manifest recorded when the
#'     package was written. A difference means that the package changed
#'     afterwards.}
#'   \item{\code{unreadable}}{A part that is not a Parquet file.}
#'   \item{\code{stamps}}{A resource that has no \code{parts} and \code{rows}:
#'     for a package written before revision 2 of the profile this is
#'     information, and for a package that says it follows revision 2 or later
#'     the stamps were removed, which is an error.}
#'   \item{\code{columns}}{The columns of a table are those that the manifest
#'     lists.}
#'   \item{\code{keys}}{With \code{deep = TRUE}, the keys of the \code{features}
#'     and \code{samples} tables.}
#'   \item{\code{fill}}{The \code{fillValue} of an array (an assay), when it has
#'     one, is a single value of the type of the values and is their zero, the
#'     only fill that \code{\link{readParquet}} reads.}
#'   \item{\code{duplicates}}{With \code{deep = TRUE}, no coordinate of an array
#'     (an assay) is held twice. Reads the index columns of the array.}
#'   \item{\code{types}}{The \code{type} that a field declares, and its integer
#'     \code{arrowType}, are what the Parquet footer holds: a number declared
#'     over strings reads without an error and fails where a value is used.
#'     Reads the footer of the first file.}
#'   \item{\code{unread}}{A resource that \code{\link{readParquet}} does not
#'     read into the object (a second embedding of a dimension, a table that
#'     nothing refers to). A warning.}
#'   \item{\code{coordinates}, \code{values}}{With \code{deep = TRUE}, an assay
#'     of an experiment: the values of an index column are inside 1 to the
#'     rows of the table that it refers to, none is missing, and no value is
#'     missing.}
#'   \item{\code{names}}{With \code{deep = TRUE}, the names of the rows of the
#'     \code{features} and \code{samples} tables (their \code{primaryKey}) are
#'     each there once.}
#'   \item{\code{embedding}}{With \code{deep = TRUE}, an embedding has one row
#'     for each row of its dimension, with keys 1 to n each once, and every row
#'     has the same number of values.}
#'   \item{\code{categories}}{With \code{deep = TRUE}, a column that declares
#'     \code{categories} holds only values that it lists; any other reads as
#'     \code{NA}.}
#'   \item{\code{grid}}{An assay that is partitioned by a grid (its
#'     \code{partitioning} names the group columns): each Parquet file is in a
#'     directory \code{<column>=<integer>} for each group column, in that order,
#'     and a file that is not Parquet (a write that was killed leaves them) is a
#'     warning. Reads no column. With \code{deep = TRUE} the footers of the
#'     files are read too: a file is in a group that the dimension table does
#'     not have, or holds keys outside the rows of the group of its directory (a
#'     file that was replaced by the file of another cell). A cell of the grid
#'     that has no file is not a problem: a writer that holds no entry for it
#'     may write none.}
#'   \item{\code{unverified}}{With \code{deep = TRUE}, a statistic of the data
#'     could not be computed (the file could not be read), so the data was not
#'     fully checked. A warning, one for each resource, so that a check that
#'     could not look does not report a clean package.}
#' }
#' A nested experiment is checked as a package of its own, and its resources are
#' named \code{<experiment>/<resource>}. A package on a remote path
#' (\code{s3://}, \code{https://}) is not checked beyond its manifest.
#'
#' @return
#' An object of class \code{"checkParquet"}, a list with \code{path},
#' \code{ok} (\code{TRUE} when no problem has the level \code{"error"}) and
#' \code{problems}, a data frame with the columns \code{resource} (or \code{NA}
#' for the package), \code{level} (\code{"error"}, \code{"warning"} or
#' \code{"info"}), \code{check} and \code{message}.
#'
#' @author Patrick Aboyoun
#'
#' @seealso
#' \code{\link{readParquet}}, which checks the number of parts when it reads
#' (see \code{options(BiocDuckDB.check_stamps)}), and
#' \code{\link{writeDatapackage}}, which records them.
#'
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(counts = matrix(rpois(60, 5), 6, 10)))
#' tmpdir <- tempfile()
#' writeParquet(se, tmpdir)
#' checkParquet(tmpdir)
#'
#' # a file that was copied into a resource changes what the package holds
#' file.copy(file.path(tmpdir, "assay_counts", "part-0.parquet"),
#'           file.path(tmpdir, "assay_counts", "part-0-copy.parquet"))
#' checkParquet(tmpdir)
#' unlink(tmpdir, recursive = TRUE)
#'
#' @include readParquet.R
#' @include writeDatapackage.R
#'
#' @export
#' @importFrom S4Vectors isSingleString
checkParquet <- function(path, deep = FALSE) {
    if (!isSingleString(path))
        stop("'path' must be a single non-NA string")
    if (!isTRUE(deep) && !isFALSE(deep))
        stop("'deep' must be TRUE or FALSE")
    .statsState[["active"]] <- isTRUE(deep)
    on.exit(.statsState[["active"]] <- FALSE, add = TRUE)
    problems <- .checkPackage(path, deep = deep)
    problems <- if (length(problems)) {
        do.call(rbind,
                lapply(problems, as.data.frame, stringsAsFactors = FALSE))
    } else {
        data.frame(resource = character(), level = character(),
                   check = character(), message = character(),
                   stringsAsFactors = FALSE)
    }
    structure(list(path = path, ok = !any(problems[["level"]] == "error"),
                   problems = problems),
              class = "checkParquet")
}

#' @export
print.checkParquet <- function(x, ...) {
    p <- x[["problems"]]
    cat("Parquet package '", x[["path"]], "': ",
        if (x[["ok"]]) "no errors" else "errors found", "\n", sep = "")
    if (nrow(p)) {
        for (i in seq_len(nrow(p))) {
            cat(sprintf("  %-7s %-10s %s%s\n", p[["level"]][i], p[["check"]][i],
                        if (is.na(p[["resource"]][i])) "" else paste0("[", p[["resource"]][i], "] "),
                        p[["message"]][i]))
        }
    }
    invisible(x)
}

.problem <- function(resource, level, check, message) {
    list(resource = if (is.null(resource)) NA_character_ else resource,
         level = level, check = check, message = message)
}

# Everything that 'expr' signals, as problems, and nothing raised: an error is a
# problem of level "error", and a warning one of level "warning".
.conditionsOf <- function(expr, resource, check) {
    out <- list()
    withCallingHandlers(
        tryCatch({
            expr
        }, error = function(e) {
            out[[length(out) + 1L]] <<- .problem(resource, "error", check, conditionMessage(e))
        }),
        warning = function(w) {
            out[[length(out) + 1L]] <<- .problem(resource, "warning", check, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    out
}

#' @importFrom DuckDBDataFrame parquetPartFiles resourceStamps
.checkPackage <- function(path, deep) {
    out <- list()
    add <- function(...) out[[length(out) + 1L]] <<- .problem(...)

    if (.isRemoteTarget(path)) {
        pkg <- tryCatch(.readDatapackage(path), error = function(e) e)
        if (inherits(pkg, "error")) {
            return(list(.problem(NULL, "error", "manifest", conditionMessage(pkg))))
        }
        return(list(.problem(NULL, "info", "remote",
                             "a remote package is checked for its manifest only")))
    }
    if (!dir.exists(path)) {
        return(list(.problem(NULL, "error", "manifest",
                             paste0("'", path, "' is not a directory"))))
    }

    package <- tryCatch({
        pkg <- .readDatapackage(path)
        .validateDatapackage(pkg)
        pkg
    }, error = function(e) e)
    if (inherits(package, "error")) {
        return(list(.problem(NULL, "error", "manifest", conditionMessage(package))))
    }

    if (file.exists(file.path(path, .INCOMPLETE))) {
        add(NULL, "error", "incomplete",
            paste0("'", .INCOMPLETE, "' is in the package, so a write of it was not finished"))
    }
    resources <- package[["resources"]] %||% list()
    listed <- vapply(resources, function(r) strsplit(as.character(r[["path"]]), "[/\\\\]")[[1L]][1L],
                     character(1L))
    unknown <- setdiff(list.files(path, all.files = TRUE, no.. = TRUE),
                       c("datapackage.json", .INCOMPLETE, listed))
    if (length(unknown)) {
        add(NULL, "warning", "unlisted",
            paste0("entries that the manifest does not list: ",
                   paste(sprintf("'%s'", head(unknown, 5L)), collapse = ", "),
                   if (length(unknown) > 5L) ", ..."))
    }

    revision <- .revisionStatus(package)[["revision"]]
    out <- c(out, .manifestProblems(package))

    previous <- .readState[["writer"]]
    .readState[["writer"]] <- package[["writer"]]
    on.exit(.readState[["writer"]] <- previous, add = TRUE)

    for (res in resources) {
        out <- c(out, .checkResource(path, res, revision, deep))
    }
    if (deep && isTRUE(package[["model"]] %in% .SE_MODELS)) {
        out <- c(out, .checkContents(path, package))
    }
    if (deep) {
        for (res in resources) {
            skipped <- .takeSkipped(file.path(path, res[["path"]]))
            if (length(skipped))
                out <- c(out, list(.skippedProblem(res[["name"]], skipped)))
        }
    }
    out
}

.typeMatches <- function(declared, arrow_type) {
    arrow_type <- sub("^dictionary<values=([^,]+),.*$", "\\1", arrow_type)
    switch(declared,
           number = grepl("^(u?int|float|double|halffloat|decimal)", arrow_type),
           integer = grepl("^u?int", arrow_type),
           boolean = arrow_type == "bool",
           string = grepl("^(utf8|string|large_utf8|large_string|binary|large_binary)", arrow_type),
           TRUE)
}

#' @importFrom DuckDBDataFrame parquetPartFiles readParquetSchema
.declaredTypeProblems <- function(fullpath, res) {
    fields <- res[["schema"]][["fields"]]
    if (.isRemoteTarget(fullpath) || !file.exists(fullpath) || !is.list(fields))
        return(character())
    files <- tryCatch(parquetPartFiles(fullpath), error = function(e) character())
    if (length(files) == 0L)
        return(character())
    actual <- tryCatch({
        sch <- readParquetSchema(files[[1L]])
        vapply(names(sch), function(n) sch$GetFieldByName(n)$type$ToString(), "")
    }, error = function(e) NULL)
    if (is.null(actual))
        return(character())
    out <- character()
    for (f in fields) {
        nm <- f[["name"]]
        if (!.isString(nm) || !(nm %in% names(actual)))
            next
        arrow <- f[["arrowType"]]
        if (.isString(arrow) && grepl("^u?int", arrow)) {
            if (!identical(actual[[nm]], arrow))
                out <- c(out, sprintf("the field '%s' is declared %s, but the file holds %s",
                                      nm, arrow, actual[[nm]]))
        } else if (.isString(f[["type"]]) && !.typeMatches(f[["type"]], actual[[nm]])) {
            out <- c(out, sprintf("the field '%s' is declared %s, but the file holds %s",
                                  nm, f[["type"]], actual[[nm]]))
        }
    }
    out
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Deep check: what the data of an experiment package holds
###

# The statistics of the deep check that could not be computed, by the path they
# were asked for. A statistic that fails is skipped, as it always was (a file that
# cannot be read has its own problems), but a check that could not look must not
# report a clean package: what was skipped is said as one warning for the resource.
.statsState <- new.env(parent = emptyenv())
.statsState[["skipped"]] <- list()

.noteSkipped <- function(fullpath, e) {
    if (!isTRUE(.statsState[["active"]])) return(invisible(NULL))
    key <- as.character(fullpath)
    .statsState[["skipped"]][[key]] <- c(.statsState[["skipped"]][[key]], conditionMessage(e))
    invisible(NULL)
}

.takeSkipped <- function(fullpath) {
    key <- as.character(fullpath)
    if (length(key) != 1L) return(NULL)
    got <- .statsState[["skipped"]][[key]]
    .statsState[["skipped"]][[key]] <- NULL
    got
}

.skippedProblem <- function(name, skipped) {
    first <- sub("\\s+$", "", gsub("\\s+", " ", skipped[[1L]]))
    .problem(name, "warning", "unverified",
             sprintf("%d statistic%s of the data could not be computed, so the data was not fully checked (the first error: %s)",
                     length(skipped), if (length(skipped) == 1L) "" else "s", substr(first, 1L, 200L)))
}

#' @importFrom DBI dbGetQuery dbQuoteIdentifier
#' @importFrom DuckDBDataFrame acquireDuckDBConn
.resourceStats <- function(fullpath, exprs) {
    tryCatch({
        conn <- acquireDuckDBConn()
        sel <- paste(sprintf("%s AS %s", exprs, vapply(names(exprs), function(x)
            as.character(dbQuoteIdentifier(conn, x)), "")), collapse = ", ")
        res <- dbGetQuery(conn, sprintf("SELECT %s FROM %s", sel, .parquetSource(fullpath)))
        if (nrow(res) == 1L) as.list(res) else NULL
    }, error = function(e) {
        .noteSkipped(fullpath, e)
        NULL
    })
}

#' @importFrom DuckDBDataFrame DuckDBTable tblconn
#' @importFrom dplyr anti_join collect distinct filter n select summarize
#' @importFrom stats setNames
.foreignKeyMissing <- function(path, field, target_path, target_field) {
    tryCatch({
        a <- tblconn(DuckDBTable(path), select = FALSE)
        b <- tblconn(DuckDBTable(target_path), select = FALSE)
        v <- "__fk__"
        a <- distinct(filter(select(a, !!!setNames(list(as.name(field)), v)),
                             !is.na(!!as.name(v))))
        b <- distinct(select(b, !!!setNames(list(as.name(target_field)), v)))
        as.numeric(collect(summarize(anti_join(a, b, by = v), n = n()))[["n"]][[1L]])
    }, error = function(e) NA_real_)
}

#' @importFrom DBI dbQuoteIdentifier dbQuoteString
.checkContents <- function(path, package) {
    out <- list()
    resources <- Filter(function(r) is.list(r) && .isString(r[["name"]]) &&
                            identical(r[["format"]], "parquet") &&
                            is.list(r[["schema"]]) && !is.null(r[["path"]]),
                        package[["resources"]] %||% list())
    if (length(resources) == 0L)
        return(out)
    names(resources) <- vapply(resources, `[[`, character(1L), "name")
    conn <- DuckDBDataFrame::acquireDuckDBConn()
    q <- function(x) as.character(dbQuoteIdentifier(conn, x))
    lit <- function(x) as.character(dbQuoteString(conn, x))
    num <- function(x) if (is.null(x) || length(x) != 1L || is.na(x)) NA_real_ else as.numeric(x)
    full <- function(res) file.path(path, res[["path"]])
    add <- function(resource, check, message)
        out[[length(out) + 1L]] <<- .problem(resource, "error", check, message)

    # the number of rows of the dimension tables
    nrows <- list()
    for (nm in c("features", "samples")) {
        res <- resources[[nm]]
        if (is.null(res)) next
        st <- .resourceStats(full(res), c(n = "count(*)"))
        if (!is.null(st)) nrows[[nm]] <- num(st[["n"]])
    }
    dim_of <- c(feature = "features", sample = "samples")

    for (res in resources) {
        name <- res[["name"]]
        schema <- res[["schema"]]
        layout <- res[["layout"]]
        fields <- schema[["fields"]]
        if (!is.list(fields) || !all(vapply(fields, function(f) is.list(f) && .isString(f[["name"]]),
                                            logical(1L))))
            next
        ftypes <- setNames(lapply(fields, `[[`, "type"), vapply(fields, `[[`, "", "name"))
        partitions <- .schema_partitions(schema)
        fp <- full(res)
        if (.isRemoteTarget(fp) || !file.exists(fp)) next

        # categories: a value that the declared categories do not list reads as NA
        for (f in fields) {
            cats <- f[["categories"]]
            if (length(cats) == 0L || !identical(f[["type"]], "string") ||
                (is.list(cats) && is.list(cats[[1L]])) || f[["name"]] %in% partitions)
                next
            col <- q(f[["name"]])
            st <- .resourceStats(fp, c(bad = sprintf("sum(CASE WHEN %s IS NOT NULL AND %s NOT IN (%s) THEN 1 ELSE 0 END)",
                                                     col, col,
                                                     paste(lit(as.character(unlist(cats))), collapse = ", "))))
            if (!is.null(st) && isTRUE(num(st[["bad"]]) > 0))
                add(name, "categories",
                    sprintf("the column '%s' holds %s value(s) that its categories do not list, which read as NA",
                            f[["name"]], format(num(st[["bad"]]), scientific = FALSE)))
        }

        dimension <- res[["dimension"]]
        pkey <- schema[["primaryKey"]]
        keycol <- .schema_keycols(schema)[1L]

        # the names of a dimension table
        if (name %in% c("features", "samples") && .isString(pkey) && pkey %in% names(ftypes)) {
            st <- .resourceStats(fp, c(n = "count(*)", d = sprintf("count(DISTINCT %s)", q(pkey)),
                                       nas = sprintf("sum(CASE WHEN %s IS NULL THEN 1 ELSE 0 END)", q(pkey))))
            if (!is.null(st) && isTRUE(num(st[["nas"]]) > 0))
                add(name, "names", sprintf("the names in '%s' hold a missing value, and every row needs a name", pkey))
            else if (!is.null(st) && isTRUE(num(st[["d"]]) != num(st[["n"]])))
                add(name, "names", sprintf("the names in '%s' hold a repeated value, and the names of the rows are each held once", pkey))
        }

        # the assay: coordinates inside the dimensions, and every value held
        if (identical(layout, "coord_array") && identical(dimension, "crossed")) {
            fks <- schema[["foreignKeys"]]
            keyed <- character()
            for (fk in fks) {
                fkf <- fk[["fields"]]
                target <- fk[["reference"]][["resource"]]
                if (!.isString(fkf) || !(fkf %in% names(ftypes))) next
                keyed <- c(keyed, fkf)
                n <- if (.isString(target)) nrows[[target]] else NULL
                if (is.null(n) || is.na(n)) next
                st <- .resourceStats(fp, c(lo = sprintf("min(%s)", q(fkf)), hi = sprintf("max(%s)", q(fkf)),
                                           nas = sprintf("sum(CASE WHEN %s IS NULL THEN 1 ELSE 0 END)", q(fkf))))
                if (is.null(st)) next
                lo <- num(st[["lo"]]); hi <- num(st[["hi"]])
                if (isTRUE(num(st[["nas"]]) > 0)) {
                    add(name, "coordinates", sprintf("the index column '%s' holds a missing value", fkf))
                } else if (isTRUE(lo < 1) || isTRUE(hi > n)) {
                    add(name, "coordinates",
                        sprintf("the index column '%s' holds values from %s to %s, outside 1 to %s, the rows of '%s'",
                                fkf, format(lo, scientific = FALSE), format(hi, scientific = FALSE),
                                format(n, scientific = FALSE), target))
                }
            }
            for (v in setdiff(names(ftypes), c(keyed, partitions))) {
                st <- .resourceStats(fp, c(nas = sprintf("sum(CASE WHEN %s IS NULL THEN 1 ELSE 0 END)", q(v))))
                if (!is.null(st) && isTRUE(num(st[["nas"]]) > 0))
                    add(name, "values", sprintf("the value column '%s' holds %s missing value(s), and an assay holds a value at every coordinate it lists",
                                                v, format(num(st[["nas"]]), scientific = FALSE)))
            }
        }

        # a foreign key to a field of another resource: every value is held there
        if (!identical(layout, "coord_array")) {
            for (fk in schema[["foreignKeys"]]) {
                fkf <- fk[["fields"]]
                tgt <- fk[["reference"]][["resource"]]
                tf <- fk[["reference"]][["fields"]]
                if (!.isString(fkf) || !.isString(tgt) || !.isString(tf) ||
                    !(fkf %in% names(ftypes)) || identical(ftypes[[fkf]], "array") ||
                    !(tgt %in% names(resources)) || identical(tgt, name))
                    next
                tfp <- full(resources[[tgt]])
                if (.isRemoteTarget(tfp) || !file.exists(tfp)) next
                miss <- .foreignKeyMissing(fp, fkf, tfp, tf)
                if (isTRUE(miss > 0))
                    add(name, "foreign key",
                        sprintf("the column '%s' holds %s value(s) that '%s' of '%s' does not hold",
                                fkf, format(miss, scientific = FALSE), tf, tgt))
            }
        }

        # an embedding: one row for each row of its dimension, of one length
        if (identical(layout, "embedding_table") && isTRUE(dimension %in% names(dim_of)) &&
            .isString(keycol) && keycol %in% names(ftypes)) {
            target <- dim_of[[dimension]]
            n <- nrows[[target]]
            st <- .resourceStats(fp, c(rows = "count(*)", d = sprintf("count(DISTINCT %s)", q(keycol)),
                                       lo = sprintf("min(%s)", q(keycol)), hi = sprintf("max(%s)", q(keycol)),
                                       nas = sprintf("sum(CASE WHEN %s IS NULL THEN 1 ELSE 0 END)", q(keycol))))
            if (!is.null(st) && !is.null(n) && !is.na(n)) {
                if (isTRUE(num(st[["nas"]]) > 0) || isTRUE(num(st[["d"]]) != num(st[["rows"]])) ||
                    isTRUE(num(st[["lo"]]) < 1) || isTRUE(num(st[["hi"]]) > n) ||
                    isTRUE(num(st[["rows"]]) != n))
                    add(name, "embedding",
                        sprintf("its key column '%s' must hold each of the integers 1 to %s once, one for each row of '%s', and it holds %s rows with values from %s to %s",
                                keycol, format(n, scientific = FALSE), target,
                                format(num(st[["rows"]]), scientific = FALSE),
                                format(num(st[["lo"]]), scientific = FALSE),
                                format(num(st[["hi"]]), scientific = FALSE)))
            }
            for (v in .schema_datacols(schema)) {
                if (!identical(ftypes[[v]], "array")) next
                st <- .resourceStats(fp, c(lo = sprintf("min(len(%s))", q(v)), hi = sprintf("max(len(%s))", q(v)),
                                           nas = sprintf("sum(CASE WHEN %s IS NULL THEN 1 ELSE 0 END)", q(v))))
                if (!is.null(st) && (isTRUE(num(st[["nas"]]) > 0) || isTRUE(num(st[["lo"]]) != num(st[["hi"]]))))
                    add(name, "embedding",
                        sprintf("the embedding '%s' has rows of different lengths or a missing row, and every row holds the same number of values",
                                v))
            }
        }
    }
    for (res in resources) {
        if (!identical(res[["layout"]], "coord_array") || .isRemoteTarget(full(res))) next
        out <- c(out, .gridFooterProblems(path, res, resources))
    }
    out
}

.checkResource <- function(path, res, revision, deep) {
    out <- list()
    name <- res[["name"]]
    add <- function(...) out[[length(out) + 1L]] <<- .problem(name, ...)
    full <- file.path(path, res[["path"]])

    inside <- tryCatch(.checkInsidePackage(path, full, res[["path"]]), error = function(e) e)
    if (inherits(inside, "error")) {
        add("error", "links", conditionMessage(inside))
        return(out)
    }
    if (identical(res[["layout"]], "nested_experiment")) {
        if (!dir.exists(full)) {
            add("error", "missing", paste0("'", res[["path"]], "' is not in the package"))
            return(out)
        }
        inner <- .checkPackage(full, deep)
        for (p in inner) {
            p[["resource"]] <- if (is.na(p[["resource"]])) name else paste0(name, "/", p[["resource"]])
            out[[length(out) + 1L]] <- p
        }
        return(out)
    }
    if (!identical(res[["format"]], "parquet")) {
        return(out)
    }
    if (!file.exists(full)) {
        add("error", "missing", paste0("'", res[["path"]], "' is not in the package"))
        return(out)
    }
    markers <- .incompleteMarkers(full)
    if (length(markers)) {
        add("error", "incomplete",
            paste0(.markerText(markers), if (length(markers) == 1L) " is" else " are",
                   " in the resource, so a write of it was not finished"))
    }

    found <- parquetPartFiles(full)
    stamped_parts <- res[["parts"]]
    stamped_rows <- res[["rows"]]
    if (is.null(stamped_parts) && is.null(stamped_rows)) {
        if (!is.null(revision) && revision >= 2) {
            add("error", "stamps",
                "the manifest follows revision 2 or later but has no parts or rows for the resource, so they were removed")
        } else {
            add("info", "stamps", "no parts or rows were recorded for the resource")
        }
    } else {
        if (!is.null(stamped_parts) && length(found) != stamped_parts) {
            add("error", "parts", .stampMessage(full, res, found, hint = FALSE))
        }
        if (!is.null(stamped_rows)) {
            rows <- tryCatch(resourceStamps(full)[["rows"]], error = function(e) e)
            if (inherits(rows, "error")) {
                add("error", "unreadable", conditionMessage(rows))
            } else if (rows != stamped_rows) {
                add("error", "rows",
                    sprintf("the Parquet files have %s rows and the package was written with %s, so the package changed after it was written",
                            format(rows, scientific = FALSE, big.mark = ","),
                            format(stamped_rows, scientific = FALSE, big.mark = ",")))
            }
        }
    }

    if (isTRUE(res[["layout"]] %in% c("data_frame", "embedding_table", "nested_data_frame"))) {
        out <- c(out, .conditionsOf(.checkSchemaDrift(full, res), name, "columns"))
    }
    if (isTRUE(res[["layout"]] %in% c("data_frame", "embedding_table", "coord_array",
                                      "genomic_ranges", "genomic_ranges_list"))) {
        out <- c(out, lapply(.declaredTypeProblems(full, res), function(m)
            .problem(name, "error", "types", m)))
    }
    for (m in .gridNameProblems(full, res))
        add(m[["level"]], "grid", m[["message"]])
    if (identical(res[["layout"]], "coord_array")) {
        problem <- .fillProblem(res)
        if (!is.null(problem)) {
            add("error", "fill", problem)
        }
    }
    if (deep && identical(res[["layout"]], "coord_array")) {
        out <- c(out, .conditionsOf(.checkDuplicateCoords(full, res), name, "duplicates"))
    }
    if (deep && name %in% c("features", "samples") && identical(res[["layout"]], "data_frame")) {
        keycol <- .schema_keycols(res[["schema"]])[1L]
        out <- c(out, .conditionsOf(.checkDenseKeys(full, res, keycol), name, "keys"))
    }
    out
}
