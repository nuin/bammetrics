picard_files <- function() {
  dir <- file.path(bm_repo(), "tests", "data", "picard")
  skip_if_not(dir.exists(dir), "no tests/data/picard (BAMMETRICS_REPO)")
  list.files(dir, full.names = TRUE, recursive = TRUE)
}

expect_typed <- function(df, types) {
  for (i in seq_along(df)) {
    column <- df[[i]]
    switch(types[[i]],
      int = if (is.double(column)) {
        expect_true(any(abs(column) > .Machine$integer.max, na.rm = TRUE))
      } else {
        expect_type(column, "integer")
      },
      float = expect_type(column, "double"),
      string = expect_type(column, "character"))
  }
}

test_that("read_table types", {
  skip_without_fixture()
  files <- picard_files()
  expect_gt(length(files), 10)
  for (path in files) {
    out <- suppressWarnings(system2(bm_cli(), c("convert", path, "--format", "json", "-o", "-"),
                                    stdout = TRUE, stderr = FALSE))
    if (!is.null(attr(out, "status"))) {
      # Not a metrics file (a per-base coverage table): both refuse it.
      expect_error(bm_read_table(path), class = "bammetrics_error", info = path)
      next
    }
    cli <- paste(out, collapse = "\n")
    table <- bm_read_table(path)
    expect_identical(table, bammetrics:::.bm_document(cli), info = path)
    expect_identical(attr(table$metrics, "types"), as.character(unlist(table$types)))
    expect_typed(table$metrics, attr(table$metrics, "types"))
    if (is.data.frame(table$histogram)) {
      expect_typed(table$histogram, attr(table$histogram, "types"))
    }
  }
})

test_that("read_table widens, NA and non-finite cells", {
  text <- paste0(
    '{"schema":"bammetrics.metrics/1","headers":[],"class":"X",',
    '"columns":["SMALL","BIG","F","S"],"types":["int","int","float","string"],',
    '"metrics":[{"SMALL":1,"BIG":3000000000,"F":null,"S":"a"},',
    '{"SMALL":null,"BIG":2,"F":0.5,"S":null},',
    '{"SMALL":-2147483647,"BIG":-2147483648,"F":null,"S":"c"}],',
    '"non_finite":[{"row":0,"column":"F","value":"NaN"},{"row":2,"column":"F","value":"-Infinity"}],',
    '"histogram":null}')
  doc <- bammetrics:::.bm_document(text)
  m <- doc$metrics
  expect_identical(m$SMALL, c(1L, NA, -2147483647L))
  expect_identical(m$BIG, c(3e9, 2, -2147483648))
  expect_true(is.nan(m$F[1]))
  expect_equal(m$F[2], 0.5)
  expect_identical(m$F[3], -Inf)
  expect_identical(m$S, c("a", NA, "c"))
  expect_null(doc$histogram)
})
