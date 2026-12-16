test_that("77 tool functions exist", {
  exports <- getNamespaceExports("bammetrics")
  tools <- bm_tools()
  names <- vapply(tools$tools, function(t) t$class, character(1))
  expect_length(names, 77)
  snake <- gsub("^_", "", tolower(gsub("([A-Z])", "_\\1", names)))
  expect_true(all(snake %in% exports))
  expect_true(all(vapply(snake, function(f) is.function(get(f, asNamespace("bammetrics"))), logical(1))))
  expect_equal(bm_version()$version, as.character(utils::packageVersion("bammetrics")))
})

test_that("unknown step is bammetrics_usage", {
  skip_without_fixture()
  bam <- file.path(bm_repo(), "tests", "data", "markdup.bam")
  condition <- tryCatch(bm_chain(bam, c("no-such-step"), output = file.path(new_dir(), "s")),
                        error = function(e) e)
  expect_s3_class(condition, "bammetrics_usage")
  expect_s3_class(condition, "bammetrics_error")
  expect_equal(condition$reply$exit_code, 2L)
  expect_match(conditionMessage(condition), "no-such-step")
})

test_that("a tool function returns its first data.frame", {
  skip_without_fixture()
  dir <- new_dir()
  out <- file.path(dir, "insert.txt")
  df <- collect_insert_size_metrics(file.path(bm_repo(), "tests", "data", "insert_size.bam"), output = out)
  expect_s3_class(df, "data.frame")
  expect_equal(df$MEDIAN_INSERT_SIZE, 310)
  expect_true(file.exists(out))
  expect_true(attr(df, "reply")$ok)
})

test_that("a missing input is bammetrics_input", {
  condition <- tryCatch(collect_insert_size_metrics(file.path(tempdir(), "missing.bam")), error = function(e) e)
  expect_s3_class(condition, "bammetrics_input")
  expect_equal(condition$reply$exit_code, 1L)
})

test_that("options to JSON", {
  json <- bammetrics:::.bm_json
  expect_equal(json(list(a = 1, b = "x", c = TRUE, d = NULL)), '{"a":1,"b":"x","c":true,"d":null}')
  expect_equal(json(list(a = c(1L, 2L))), '{"a":[1,2]}')
  expect_equal(json(list(a = I("one"))), '{"a":["one"]}')
  expect_equal(json(list(a = 0.05, b = NA)), '{"a":0.05,"b":null}')
  expect_equal(json(list(list(verb = "write", options = setNames(list(), character(0))))),
               '[{"verb":"write","options":{}}]')
  expect_equal(json(list("a\"b")), '["a\\"b"]')
  expect_error(json(list(a = Inf)), class = "bammetrics_usage")
})
