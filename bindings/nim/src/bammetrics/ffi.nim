## importc declarations of the 13 exports of bammetrics.h (ABI 1), written by hand.
## No header is included: the prototypes are declared here, so the C compiler never sees bammetrics.h.
## A job is an opaque pointer; replies are `cstring` the caller frees with bm_free.

import std/os

const
  repoDir = currentSourcePath().parentDir().parentDir().parentDir().parentDir().parentDir()
  libPath* = getEnv("BAMMETRICS_LIB", repoDir / "target/release/libbammetrics_embed.a")
  AbiVersion* = 1

# Static link: the archive by full path, so a dylib in the same directory is never picked.
{.passL: libPath.}
when defined(macosx):
  {.passL: "-framework CoreFoundation -liconv -lm".}
elif defined(linux):
  {.passL: "-lunwind -lc -lm".}

type BmJob* = distinct pointer

{.push importc, cdecl.}
proc bm_version*(): cstring
proc bm_tools*(): cstring
proc bm_run_tool*(name, optionsJson: cstring): cstring
proc bm_chain*(source, stepsJson, optionsJson: cstring): cstring
proc bm_qc*(argvJson: cstring): cstring
proc bm_check*(argvJson: cstring): cstring
proc bm_report*(argvJson: cstring): cstring
proc bm_read_table*(path: cstring): cstring
proc bm_start*(callJson: cstring): BmJob
proc bm_wait*(job: BmJob): cstring
proc bm_cancel*(job: BmJob): cint
proc bm_job_free*(job: BmJob)
proc bm_free*(text: cstring)
{.pop.}
