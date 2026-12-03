# The language fixture (bindings/fixture/README.md) in testthat.

test_that("chain equals CLI", {
  skip_without_fixture()
  dir <- new_dir()
  prefix <- chain_cli(dir)
  expected <- snapshot(dir)
  expect_equal(names(expected), c("s.insert_size_metrics", "s.marked.bai", "s.marked.bam",
                                  "s.marked.duplication_metrics", "s.quality_yield_metrics"))
  clear_dir(dir)
  steps <- list("mark-duplicates", "insert-size", "quality-yield",
                list(verb = "write", options = list(output = paste0(prefix, ".marked.bam"), index = TRUE)))
  reply <- bm_chain(file.path(bm_repo(), "tests", "data", "markdup.bam"), steps, output = prefix)
  expect_true(reply$ok)
  expect_identical(snapshot(dir), expected)
  expect_setequal(basename(reply$files$path), names(expected))
})

test_that("read_table equals convert", {
  skip_without_fixture()
  dir <- new_dir()
  prefix <- chain_cli(dir)
  metrics <- paste0(prefix, ".insert_size_metrics")
  cli <- paste(run_cli(c("convert", metrics, "--format", "json", "-o", "-")), collapse = "\n")
  reply <- bm_job_wait(bm_job_start("read_table", metrics))
  expect_true(reply$ok)
  expect_true(bammetrics:::.bm_rows_equal(attr(reply, "json"), cli))
  table <- bm_read_table(metrics)
  expect_identical(table, bammetrics:::.bm_document(cli))
  expect_s3_class(table$metrics, "data.frame")
  expect_s3_class(table$histogram, "data.frame")
  expect_identical(table$metrics$MEDIAN_INSERT_SIZE, reply$rows$metrics$MEDIAN_INSERT_SIZE)
})

test_that("cancel from another thread", {
  skip_without_fixture()
  dir <- new_dir()
  sam <- big_sam(dir)
  out <- file.path(dir, "out")
  dir.create(out)
  job <- bm_job_start("chain", sam, c("mark-duplicates", "quality-yield"), list(output = file.path(out, "s")))
  # A thread of the library cancels after 100 ms; the R thread blocks in the wait.
  bammetrics:::.bm_cancel_after(job, 100)
  started <- Sys.time()
  first <- bm_job_wait(job)
  waited <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  expect_false(first$ok)
  expect_equal(first$exit_code, 130L)
  expect_equal(first$error$kind, "cancelled")
  expect_lt(waited, 5)
  expect_length(list.files(out, all.files = TRUE, no.. = TRUE), 0)
  again <- bm_job_wait(job)
  expect_identical(attr(again, "json"), attr(first, "json"))
  # The canceller's share is gone once its thread ended; R's handle frees the job.
  for (i in 1:40) if (bammetrics:::.bm_holders(job) > 1) Sys.sleep(0.05)
  expect_equal(bammetrics:::.bm_holders(job), 1L)
})

test_that("a job dropped while another thread holds it", {
  skip_without_fixture()
  dir <- new_dir()
  sam <- big_sam(dir)
  out <- file.path(dir, "out")
  dir.create(out)
  job <- bm_job_start("chain", sam, c("mark-duplicates", "quality-yield"), list(output = file.path(out, "s")))
  bammetrics:::.bm_cancel_after(job, 200)
  expect_equal(bammetrics:::.bm_holders(job), 2L)
  rm(job)
  invisible(gc())
  # The canceller holds the last share: it cancels, and its drop joins the call.
  Sys.sleep(1.5)
  expect_length(list.files(out, all.files = TRUE, no.. = TRUE), 0)
})

test_that("an interrupt cancels the call", {
  skip_without_fixture()
  skip_on_os("windows")
  dir <- new_dir()
  sam <- big_sam(dir)
  out <- file.path(dir, "out")
  dir.create(out)
  stamp <- file.path(dir, "sent")
  rscript <- file.path(R.home("bin"), "Rscript")
  code <- sprintf(
    "Sys.sleep(0.2); t <- Sys.time(); tools::pskill(%d, tools::SIGINT); writeLines(format(as.numeric(t), digits = 17), '%s')",
    Sys.getpid(), stamp)
  system2(rscript, c("-e", shQuote(code)), wait = FALSE)
  caught <- tryCatch(
    bm_chain(sam, c("mark-duplicates", "quality-yield"), output = file.path(out, "s")),
    interrupt = function(condition) list(condition = condition, at = Sys.time()))
  expect_true(is.list(caught) && !is.null(caught$condition))
  expect_s3_class(caught$condition, "bammetrics_cancelled")
  expect_s3_class(caught$condition, "interrupt")
  expect_equal(caught$condition$reply$exit_code, 130L)
  expect_equal(caught$condition$reply$error$kind, "cancelled")
  sent <- as.numeric(readLines(stamp))
  expect_lt(as.numeric(caught$at) - sent, 0.2)
  expect_length(list.files(out, all.files = TRUE, no.. = TRUE), 0)
})

test_that("a cancel after the call ended keeps the files", {
  skip_without_fixture()
  dir <- new_dir()
  prefix <- file.path(dir, "s")
  bam <- file.path(bm_repo(), "tests", "data", "markdup.bam")
  job <- bm_job_start("chain", bam, c("insert-size", "quality-yield"), list(output = prefix))
  first <- bm_job_wait(job)
  expect_true(first$ok)
  bm_job_cancel(job)
  again <- bm_job_wait(job)
  expect_true(again$ok)
  expect_identical(attr(again, "json"), attr(first, "json"))
  expect_true(all(file.exists(first$files$path)))
  # An interrupt that came after the call returned keeps the finished reply.
  late <- structure(first, interrupted = TRUE)
  expect_identical(bammetrics:::.bm_finish(late), late)
})
