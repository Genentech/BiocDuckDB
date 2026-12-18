### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### addForeignKeys: foreign keys on a resource descriptor
###

#' Add foreign keys to a resource descriptor
#'
#' \code{writeParquet()} wires the foreign keys of the objects it knows. A resource
#' that is written piece by piece (\code{\link{writeStreamingResource}}) or
#' described by hand needs them added to its descriptor before
#' \code{\link{writeDatapackage}}. This does that, and checks each key against the
#' fields of the resource.
#'
#' @param resource A resource descriptor, or the list of descriptors that
#'   \code{writeParquet()} and \code{writeStreamingResource()} return. The key is
#'   added to the last one, the resource itself (the earlier ones are its
#'   dimension tables).
#' @param refs A list of foreign keys. Each is a list with \code{fields}, the
#'   field or fields of the resource (a character vector for a composite key),
#'   and \code{reference}, a list with \code{resource}, the name of the resource
#'   it refers to, and \code{fields}, the field or fields there.
#'
#' @details
#' A key that is already there (the same \code{fields} and the same resource) is
#' not added twice, so the call can be repeated when a build is resumed. A
#' \code{fields} that is not a field of the resource, or a key on a field that
#' holds a list for each row, is an error: a Frictionless foreign key refers to
#' scalar fields, and a list-valued one is better held as one row for each
#' (row, value) pair in a long table.
#'
#' @return \code{resource}, with the keys added to \code{schema$foreignKeys}.
#'
#' @examples
#' res <- list(list(name = "genes", path = "genes", format = "parquet",
#'                  schema = list(fields = list(list(name = "id", type = "integer"),
#'                                              list(name = "panel", type = "string")))))
#' res <- addForeignKeys(res, list(list(
#'     fields = "panel",
#'     reference = list(resource = "panels", fields = "__name__"))))
#' res[[1L]][["schema"]][["foreignKeys"]]
#'
#' @seealso \code{\link{writeDatapackage}}, \code{\link{writeStreamingResource}},
#'   \code{\link{checkParquet}} (with \code{deep = TRUE} it checks that the values
#'   of a key are held by the field it refers to).
#'
#' @author Patrick Aboyoun
#'
#' @importFrom stats setNames
#' @export
addForeignKeys <- function(resource, refs) {
    if (!is.list(resource) || length(resource) == 0L)
        stop("'resource' must be a resource descriptor, or a list of them")
    if (!is.list(refs))
        stop("'refs' must be a list of foreign keys")
    # a single descriptor is a named list with a name; a list of descriptors is not
    single <- !is.null(names(resource)) && "name" %in% names(resource)
    if (single)
        resource <- list(resource)
    last <- length(resource)
    schema <- resource[[last]][["schema"]]
    if (is.null(schema))
        schema <- list()
    fields <- schema[["fields"]]
    ftypes <- if (is.list(fields) && length(fields))
        setNames(lapply(fields, function(f) f[["type"]]),
                 vapply(fields, function(f) as.character(f[["name"]]), "")) else NULL

    key <- function(fk)
        paste(paste(unlist(fk[["fields"]]), collapse = "+"),
              fk[["reference"]][["resource"]], sep = "->")
    existing <- schema[["foreignKeys"]]
    have <- vapply(if (is.null(existing)) list() else existing, key, character(1L))
    for (fk in refs) {
        local <- fk[["fields"]]
        ref <- fk[["reference"]]
        if (!is.list(fk) || !is.character(local) || length(local) == 0L || anyNA(local) ||
            !is.list(ref) || !.isString(ref[["resource"]]) ||
            !is.character(ref[["fields"]]) || length(ref[["fields"]]) != length(local))
            stop("each foreign key must be a list with 'fields' and a 'reference' that has ",
                 "a 'resource' and as many 'fields' as the key")
        if (!is.null(ftypes)) {
            absent <- setdiff(local, names(ftypes))
            if (length(absent))
                stop("the foreign key names ", paste(sprintf("'%s'", absent), collapse = ", "),
                     ", which is not a field of resource '", resource[[last]][["name"]], "'")
            listed <- local[vapply(local, function(f) identical(ftypes[[f]], "array"), NA)]
            if (length(listed))
                stop("a foreign key cannot be on '", listed[[1L]], "', a field that holds a list ",
                     "for each row. Hold one row for each (row, value) pair in a long table and ",
                     "key that.")
        }
        if (!(key(fk) %in% have)) {
            existing <- c(existing, list(fk))
            have <- c(have, key(fk))
        }
    }
    schema[["foreignKeys"]] <- existing
    resource[[last]][["schema"]] <- schema
    if (single) resource[[1L]] else resource
}
