## BAMmetrics from Nim: JSON in, JSON out over libbammetrics (schema bammetrics.embed/1).
##
## Threads: a `Job` is shared between threads, so compile with `--mm:atomicArc`
## (or `--mm:orc` with isolated hand-over) when one thread waits and another cancels.
import std/[json, locks]
import bammetrics/ffi
export ffi.AbiVersion

type
  Reply* = object
    ## One reply. `raw` is the library's text byte for byte; `node` its parse.
    raw*: string
    node*: JsonNode
  BammetricsError* = object of CatchableError
    kind*: string
    exitCode*: int
  Job* = ref object
    ## A started call. `wait` and `cancel` may run on different threads.
    ## `free` raises while a `wait` is in progress; a Job dropped unfreed is freed
    ## when its last reference goes, which no waiter can hold.
    handle: BmJob
    lock: Lock
    waiters: int
    freed: bool

proc fail(kind, message: string, code = 1) {.noreturn.} =
  var err = newException(BammetricsError, message)
  err.kind = kind
  err.exitCode = code
  raise err

proc take(text: cstring): Reply =
  ## Copy the reply, free the C text, parse.
  if text.isNil: fail("internal", "bammetrics: null reply")
  result.raw = $text
  bm_free(text)
  result.node = parseJson(result.raw)

proc ok*(r: Reply): bool = r.node["ok"].getBool
proc exitCode*(r: Reply): int = r.node["exit_code"].getInt
proc rows*(r: Reply): JsonNode = r.node["rows"]
proc files*(r: Reply): JsonNode = r.node["files"]
proc errorKind*(r: Reply): string =
  let e = r.node["error"]
  if e.kind == JNull: "" else: e["kind"].getStr

proc check*(r: Reply): Reply =
  ## Raise `BammetricsError` unless ok (an answer exit code such as qc 10 keeps ok true).
  if not r.ok:
    let e = r.node["error"]
    fail(e["kind"].getStr, e["message"].getStr, r.exitCode)
  r

proc version*(): Reply = take(bm_version())
proc tools*(): Reply = take(bm_tools())
proc runTool*(name: string, options: JsonNode): Reply =
  take(bm_run_tool(name.cstring, ($options).cstring))
proc chain*(source: string, steps: JsonNode, options: JsonNode = newJObject()): Reply =
  take(bm_chain(source.cstring, ($steps).cstring, ($options).cstring))
proc qc*(argv: openArray[string]): Reply = take(bm_qc(($(%argv)).cstring))
proc check*(argv: openArray[string]): Reply = take(bm_check(($(%argv)).cstring))
proc report*(argv: openArray[string]): Reply = take(bm_report(($(%argv)).cstring))
proc readTable*(path: string): Reply = take(bm_read_table(path.cstring))

proc release(j: Job) =
  bm_job_free(j.handle)
  j.handle = BmJob(nil)
  j.freed = true

proc `=destroy`(j: typeof(Job()[])) =
  if not j.freed and pointer(j.handle) != nil:
    bm_job_free(j.handle)
  deinitLock(j.lock)

proc start*(call: JsonNode): Job =
  ## `{"call": "chain", "args": [...]}`; the job runs on the library's thread.
  result = Job(handle: bm_start(($call).cstring))
  initLock(result.lock)

proc wait*(j: Job): Reply =
  ## Blocks until the job ends; a second call returns the same reply.
  withLock j.lock:
    if j.freed: fail("usage", "bammetrics: job already freed")
    inc j.waiters
  let text = bm_wait(j.handle)
  withLock j.lock:
    dec j.waiters
  take(text)

proc cancel*(j: Job): int =
  ## 0 at once, -1 after `free`. A call that already finished keeps its reply.
  withLock j.lock:
    if j.freed: return -1
    result = int(bm_cancel(j.handle))

proc free*(j: Job) =
  ## Raises while a `wait` runs or after a first `free`.
  withLock j.lock:
    if j.freed: fail("usage", "bammetrics: job already freed")
    if j.waiters > 0: fail("usage", "bammetrics: free while a wait is running")
    j.release()
