# The .Call stubs of the routines in src/rust/src/lib.rs (what
# rextendr::document() writes); internal, so not exported.
.bm_start <- function(name, texts) .Call(wrap__bm_start_, name, texts)
.bm_cancel <- function(job) invisible(.Call(wrap__bm_cancel_, job))
.bm_cancel_after <- function(job, millis) invisible(.Call(wrap__bm_cancel_after_, job, as.integer(millis)))
.bm_holders <- function(job) .Call(wrap__bm_holders_, job)
.bm_finished <- function(job) .Call(wrap__bm_finished_, job)
.bm_wait <- function(job, interruptible = TRUE) .Call(wrap__bm_wait_, job, interruptible)
.bm_json_raw <- function(x) .Call(wrap__bm_json_, x)
.bm_document <- function(text) .Call(wrap__bm_document_, text)
.bm_rows_equal <- function(reply_json, text) .Call(wrap__bm_rows_equal_, reply_json, text)
