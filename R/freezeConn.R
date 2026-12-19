### Nothing in this file is exported.
#
# Freezing the lazy query that a loop reuses. A DuckDBMatrix whose values come from
# a long chain of operations (a normalization, a log, a subset) holds that chain as
# a lazy dbplyr query, and every query that is built on it, such as each product of
# a solver that multiplies the matrix by a vector, makes dbplyr expand the whole
# chain again to write the SQL. For a solver that does this hundreds of times the
# expansion is most of the time: the chain is rendered once, and the loop works on
# the text.
#
# Only a caller that knows that the matrix will be queried many times can say so,
# which is why this is called by the loop (runSVD()) and is not done by the
# constructor or by tblconn(): a frozen query has no structure left for the code of
# DuckDBDataFrame that reads it, and the text is not a thing to store in an object
# that is saved. The frozen object is a new object; the matrix that was given is not
# changed. The tables that the text names (registered key tables, temporary tables)
# live until the connection is released, as they do for the lazy query.

#' @importFrom dbplyr op_sort sql_render
#' @importFrom dplyr group_vars sql tbl
.freezeConn <- function(conn) {
    if (!inherits(conn, "tbl_lazy") || inherits(conn[["lazy_query"]], "lazy_base_query")) {
        return(conn)   # a table or a text already: nothing is expanded
    }
    if (length(op_sort(conn)) > 0L || length(group_vars(conn)) > 0L) {
        return(conn)
    }
    text <- as.character(sql_render(conn))
    tbl(conn[["src"]][["con"]], sql(text), vars = colnames(conn))
}

#' @importClassesFrom DuckDBArray DuckDBMatrix
#' @importFrom methods is
.freezeDuckDBMatrix <- function(x) {
    if (!is(x, "DuckDBMatrix")) {
        return(x)
    }
    table <- x@seed@table
    if (length(table@conn) == 0L) {
        return(x)
    }
    frozen <- .freezeConn(table@conn)
    if (identical(frozen, table@conn)) {
        return(x)
    }
    table <- replaceSlots(table, conn = frozen, check = FALSE)
    replaceSlots(x, seed = replaceSlots(x@seed, table = table, check = FALSE), check = FALSE)
}
