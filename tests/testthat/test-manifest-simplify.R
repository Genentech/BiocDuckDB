# .fromManifestJSON parses a datapackage.json without jsonlite's simplification and collapses
# the arrays of scalars itself. It must give exactly what
# fromJSON(simplifyVector = TRUE, simplifyDataFrame = FALSE, simplifyMatrix = FALSE) gives,
# or hand the text to it.

skip_if_not_installed("jsonlite")

.ref_json <- function(text)
    jsonlite::fromJSON(text, simplifyVector = TRUE, simplifyDataFrame = FALSE, simplifyMatrix = FALSE)

.fuzz_strings <- c("a", "", "x y", "éè", "q\\\"uote", "back\\\\slash", "tab\\t", "中文",
                   "NA", "NaN", "Inf", "-Inf", "na", "Infinity", "null", "true", "$date", "2020-01-01", "1e5")

.fuzz_scalar <- function() {
    switch(sample(8L, 1L),
           as.character(sample(-5:1000, 1L)),
           sprintf("%.6g", rnorm(1L) * 10^sample(-3:6, 1L)),
           as.character(sample(c(2147483647, 2147483648, 9007199254740993, 1e300, -1e-300), 1L)),
           sprintf("\"%s\"", sample(.fuzz_strings, 1L)),
           sample(c("true", "false"), 1L),
           "null",
           sprintf("\"%s\"", paste0(sample(letters, 5L, TRUE), collapse = "")),
           sprintf("%d.0", sample(10L, 1L)))
}

# an array of the tokens that jsonlite reads in a special way: the strings that stand
# for a number, null, a nested empty array
.fuzz_tricky <- function() {
    pool <- c(sprintf("\"%s\"", .fuzz_strings), "1", "2", "3.5", "-1", "true", "null", "[]", "{}", "[1]", "[\"NA\"]")
    paste0("[", paste(sample(pool, sample(1:5, 1L), TRUE), collapse = ","), "]")
}

.fuzz_json <- function(depth = 0L) {
    r <- runif(1L)
    if (depth >= 4L || r < 0.35)
        return(.fuzz_scalar())
    if (r < 0.62) {
        k <- sample(c(0L, 1L, 2L, 3L, 5L, 12L), 1L, prob = c(.1, .15, .2, .2, .2, .15))
        if (k > 0L && runif(1L) < 0.5) {
            kind <- sample(c("int", "str", "dbl", "lgl", "mixnum", "obj", "arr"), 1L)
            el <- function() switch(kind,
                int = as.character(sample(100L, 1L)), str = sprintf("\"s%d\"", sample(100L, 1L)),
                dbl = sprintf("%.4f", runif(1L)), lgl = sample(c("true", "false"), 1L),
                mixnum = sample(c(as.character(sample(100L, 1L)), sprintf("%.3f", runif(1L))), 1L),
                obj = .fuzz_json(depth + 1L), arr = .fuzz_json(depth + 1L))
            return(paste0("[", paste(replicate(k, el()), collapse = ","), "]"))
        }
        return(paste0("[", paste(replicate(k, .fuzz_json(depth + 1L)), collapse = ","), "]"))
    }
    k <- sample(c(0L, 1L, 2L, 3L, 6L), 1L, prob = c(.1, .2, .3, .2, .2))
    if (k == 0L)
        return("{}")
    keys <- sample(c(paste0("k", 1:8), "$date", "", "value", "label", "$oid"), k, replace = runif(1L) < 0.1)
    paste0("{", paste(sprintf("\"%s\":%s", keys, vapply(seq_len(k), function(i) .fuzz_json(depth + 1L), "")),
                      collapse = ","), "}")
}

test_that(".fromManifestJSON agrees with jsonlite on 400 generated documents", {
    set.seed(20261215)
    state <- function() { s <- new.env(); s$unsure <- FALSE; s }
    fast <- 0L
    for (i in seq_len(400L)) {
        text <- if (i %% 2L == 0L) .fuzz_tricky() else .fuzz_json()
        want <- tryCatch(.ref_json(text), error = function(e) "ERROR")
        got <- tryCatch(BiocDuckDB:::.fromManifestJSON(text), error = function(e) "ERROR")
        expect_identical(got, want, info = text)
        s <- state()
        out <- tryCatch(BiocDuckDB:::.simplifyParsed(jsonlite::parse_json(text), s), error = function(e) NULL)
        if (!s$unsure && !identical(want, "ERROR")) {
            # whatever the fast path accepts it reproduces
            fast <- fast + 1L
            expect_identical(out, want, info = text)
        }
    }
    expect_gt(fast, 100L)
})

test_that(".fromManifestJSON falls back where the simplification is not reproduced", {
    for (text in c("[1,null,2]", "[[1,2],[]]", "[\"NA\"]", "[1,\"NaN\",3]", "[\"Inf\",\"-Inf\"]", "{\"v\":[1,\"NA\"]}", "{\"$date\":\"2020-01-01\"}", "[[],[\"a\"]]", "[null]")) {
        expect_identical(BiocDuckDB:::.fromManifestJSON(text), .ref_json(text), info = text)
    }
    expect_identical(BiocDuckDB:::.fromManifestJSON("{\"a\":[1,2,3],\"b\":{\"c\":[\"x\",\"y\"]},\"d\":[],\"e\":{}}"),
                     .ref_json("{\"a\":[1,2,3],\"b\":{\"c\":[\"x\",\"y\"]},\"d\":[],\"e\":{}}"))
})

test_that("a manifest that is not JSON is reported as before", {
    f <- tempfile(); dir.create(f)
    on.exit(unlink(f, recursive = TRUE))
    writeLines("{\"resources\": [", file.path(f, "datapackage.json"))
    expect_error(readParquet(f), "is not valid JSON")
})
