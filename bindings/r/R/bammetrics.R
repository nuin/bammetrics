# The R face of BAMmetrics: every call runs as a job of the Rust library;
# the R thread waits 50 ms at a time and turns an interrupt into a cancel.

.bm_condition <- function(class, message, reply) {
  structure(class = class, list(message = message, call = NULL, reply = reply))
}

# An R value as JSON text; a value with no JSON form is a usage error.
.bm_json <- function(x) {
  text <- .bm_json_raw(x)
  if (is.na(text)) {
    message <- paste0("bammetrics: ", attr(text, "error"))
    stop(.bm_condition(c("bammetrics_usage", "bammetrics_error", "error", "condition"), message, NULL))
  }
  text
}

# The reply of a job, or a condition: an interrupt that cancelled the call
# signals class `bammetrics_cancelled` and `interrupt`; a call that ended
# before the cancel took hold keeps its reply and its files.
.bm_finish <- function(reply, raise = TRUE) {
  if (isTRUE(reply$ok)) {
    return(reply)
  }
  kind <- reply$error$kind
  if (isTRUE(attr(reply, "interrupted")) && identical(kind, "cancelled")) {
    stop(.bm_condition(c("bammetrics_cancelled", "interrupt", "condition"), reply$error$message, reply))
  }
  if (raise) {
    stop(.bm_condition(c(paste0("bammetrics_", kind), "bammetrics_error", "error", "condition"),
                       reply$error$message, reply))
  }
  reply
}

# Run one call to its end on the R thread; an interrupt cancels it.
.bm_call <- function(name, texts = character()) {
  job <- .bm_start(name, texts)
  .bm_finish(.bm_wait(job, TRUE))
}

.bm_options <- function(options) {
  options <- Filter(Negate(is.null), options)
  if (length(options) == 0) "{}" else .bm_json(options)
}

.bm_steps <- function(steps) {
  .bm_json(unname(as.list(steps)))
}

# The reply of a tool as the data.frame of its first metrics file.
.bm_tool <- function(name, options) {
  reply <- .bm_call("run_tool", c(name, .bm_options(options)))
  docs <- reply$rows
  out <- if (length(docs) && is.list(docs[[1]]) && !is.null(docs[[1]]$metrics)) {
    docs[[1]]$metrics
  } else {
    data.frame()
  }
  attr(out, "documents") <- docs
  attr(out, "reply") <- reply
  out
}

#' The library's version: name, version, commit, ABI and schema.
#' @return a list.
#' @export
bm_version <- function() .bm_call("version")$rows

#' Every registry tool with its options (schema tools-1).
#' @return a list.
#' @export
bm_tools <- function() .bm_call("tools")$rows

#' Run one registry tool by its Picard name.
#'
#' @param tool the Picard name, `CollectInsertSizeMetrics`.
#' @param ... Picard options by key, `INPUT = "in.bam"`; a vector of length
#'   2 or more gives the key once per item, `NULL` leaves it out.
#' @return the reply: `ok`, `exit_code`, `error`, `files` (a data.frame),
#'   `rows` (one document per metrics file, named by path), `stdout`, `log`.
#' @export
bm_run_tool <- function(tool, ...) {
  .bm_call("run_tool", c(tool, .bm_options(list(...))))
}

#' Run several steps on one BAM, CRAM, SAM or VCF in one process.
#'
#' @param source the input path.
#' @param steps a character vector of verbs, or a list whose items are a
#'   verb or `list(verb = , options = list(...))`.
#' @param ... chain options of the Python `chain` (`threads`, `reference`, ...).
#' @param output the output prefix (`-o`).
#' @return the reply; `rows` holds the stages and the metrics file paths.
#' @export
bm_chain <- function(source, steps, ..., output = NULL) {
  options <- c(list(...), list(output = output))
  .bm_call("chain", c(source, .bm_steps(steps), .bm_options(options)))
}

#' Read a Picard text, JSON or Parquet metrics file.
#'
#' Columns follow the `types` of schema metrics-1: `int` an integer
#' column (a double column when a value is past 2^31-1, R's integer
#' range), `float` a double column (NaN, Inf, -Inf where Picard printed
#' `?`), `string` a character column; an empty cell is NA.
#'
#' @param path the metrics file.
#' @return the document as a list: `headers`, `class`, `metrics` (a
#'   data.frame), `histogram` (a data.frame, or NULL), and the other
#'   members of metrics-1.
#' @export
bm_read_table <- function(path) .bm_call("read_table", path)$rows

#' Start a call as a job that another thread or a later call may cancel.
#'
#' @param call `version`, `tools`, `run_tool`, `chain`, `qc`, `check`,
#'   `report` or `read_table`.
#' @param ... its arguments: `run_tool(tool, options)`, `chain(source,
#'   steps, options)`, `qc`, `check` and `report` a character vector of
#'   arguments, `read_table(path)`.
#' @return the job handle, class `bm_job`.
#' @export
bm_job_start <- function(call, ...) {
  args <- list(...)
  texts <- switch(call,
    run_tool = c(args[[1]], .bm_options(if (length(args) > 1) args[[2]] else list())),
    chain = c(args[[1]], .bm_steps(args[[2]]), .bm_options(if (length(args) > 2) args[[3]] else list())),
    qc = , check = , report = .bm_json(I(as.character(unlist(args)))),
    read_table = as.character(args[[1]]),
    character()
  )
  .bm_start(call, texts)
}

.bm_check_job <- function(job) {
  if (!inherits(job, "bm_job")) {
    stop(.bm_condition(c("bammetrics_usage", "bammetrics_error", "error", "condition"),
                       "bammetrics: not a job handle (bm_job_start)", NULL))
  }
}

#' Cancel a job; never blocks. A call that already ended keeps its reply.
#' @param job a handle of `bm_job_start`.
#' @export
bm_job_cancel <- function(job) {
  .bm_check_job(job)
  .bm_cancel(job)
}

#' Wait for a job's reply. Every wait returns the same reply; an R
#' interrupt during the wait cancels the job.
#' @param job a handle of `bm_job_start`.
#' @return the reply (see `bm_run_tool`); a failed call is a reply with
#'   `ok` FALSE, not a condition.
#' @export
bm_job_wait <- function(job) {
  .bm_check_job(job)
  .bm_finish(.bm_wait(job, TRUE), raise = FALSE)
}
