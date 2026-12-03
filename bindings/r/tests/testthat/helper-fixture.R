# Paths of the language fixture (bindings/fixture/README.md): from
# BAMMETRICS_REPO and BAMMETRICS_CLI, else from this file's place in the repo.
bm_repo <- function() {
  repo <- Sys.getenv("BAMMETRICS_REPO")
  if (!nzchar(repo)) repo <- file.path(getwd(), "..", "..", "..", "..")
  normalizePath(repo, mustWork = FALSE)
}

bm_cli <- function() {
  cli <- Sys.getenv("BAMMETRICS_CLI")
  if (!nzchar(cli)) cli <- file.path(bm_repo(), "target", "release", "bammetrics")
  normalizePath(cli, mustWork = FALSE)
}

skip_without_fixture <- function() {
  skip_if_not(file.exists(bm_cli()), "no release CLI (BAMMETRICS_CLI)")
  skip_if_not(file.exists(file.path(bm_repo(), "tests", "data", "markdup.bam")), "no repository (BAMMETRICS_REPO)")
}

# Name to bytes of every file in `dir` as its lines split at "\n", the
# lines that start `# Started on:` dropped.
snapshot <- function(dir) {
  marker <- charToRaw("# Started on:")
  names <- sort(list.files(dir))
  out <- lapply(names, function(name) {
    path <- file.path(dir, name)
    bytes <- readBin(path, "raw", file.size(path))
    breaks <- which(bytes == as.raw(10))
    starts <- c(1, breaks + 1)
    ends <- c(breaks - 1, length(bytes))
    lines <- Map(function(from, to) if (to >= from) bytes[from:to] else raw(0), starts, ends)
    started <- vapply(lines, function(line) {
      length(line) >= length(marker) && identical(line[seq_along(marker)], marker)
    }, logical(1))
    lines[!started]
  })
  names(out) <- names
  out
}

clear_dir <- function(dir) unlink(list.files(dir, full.names = TRUE))

new_dir <- function() {
  dir <- tempfile("bm")
  dir.create(dir)
  normalizePath(dir)
}

run_cli <- function(args) {
  out <- system2(bm_cli(), args, stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) stop(paste(c("CLI failed:", out), collapse = "\n"))
  out
}

chain_cli <- function(dir) {
  prefix <- file.path(dir, "s")
  bam <- file.path(bm_repo(), "tests", "data", "markdup.bam")
  run_cli(c("chain", bam, "-o", prefix, "+", "mark-duplicates", "+", "insert-size", "+", "quality-yield",
            "+", "write", paste0(prefix, ".marked.bam"), "--index"))
  prefix
}

big_sam <- function(dir) {
  sam <- file.path(dir, "big.sam")
  python <- Sys.which("python3")
  skip_if(!nzchar(python), "no python3 for bindings/fixture/make_big_sam.py")
  status <- system2(python, c(file.path(bm_repo(), "bindings", "fixture", "make_big_sam.py"), sam))
  stopifnot(status == 0)
  sam
}
