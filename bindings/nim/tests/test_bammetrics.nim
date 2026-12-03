## nimble test: the fixture contract of bindings/fixture/README.md in Nim's runner.
import std/[unittest, json, os, osproc, strutils, algorithm, sets, re, strformat, monotimes, times]
import std/atomics
import bammetrics

var freeRaised: Atomic[bool]

const here = currentSourcePath().parentDir()
let
  repo = getEnv("BAMMETRICS_REPO", here / ".." / ".." / "..")
  cli = getEnv("BAMMETRICS_CLI", repo / "target/release/bammetrics")
  bam = absolutePath(repo / "tests/data/markdup.bam")
  work = getTempDir() / ("nim-bm-" & $getCurrentProcessId())
  prefix = work / "run" / "s"

proc listing(dir: string): seq[string] =
  for p in walkDirRec(dir, relative = true): result.add p
  result.sort()

proc normalize(text: string): string =
  var lines: seq[string]
  for l in text.splitLines:
    if not l.startsWith("# Started on:"): lines.add l
  lines.join("\n")

proc bmNames(text: string, pattern: Regex): HashSet[string] =
  for m in text.findAll(pattern): result.incl m

createDir work

suite "bammetrics":
  test "abi is 1":
    check AbiVersion == 1
    let v = version().check()
    check v.rows["name"].getStr == "bammetrics"

  test "missing file is input error":
    let r = readTable("/no/such/file")
    check not r.ok
    check r.errorKind == "input"
    expect BammetricsError:
      discard r.check()

  test "header and ffi.nim name the same 13 functions":
    let header = readFile(repo / "crates/embed/include/bammetrics.h")
    let ffi = readFile(here / ".." / "src/bammetrics/ffi.nim")
    let inHeader = bmNames(header, re"\bbm_[a-z_]+(?=\()")
    let inFfi = bmNames(ffi, re"(?<=\nproc )bm_[a-z_]+")
    check inHeader.len == 13
    check inHeader == inFfi

  test "chain equals CLI":
    createDir work / "cli"
    let cliPrefix = work / "cli" / "s"
    # Same prefix for both runs: the metrics headers name the OUTPUT path.
    let dir = work / "run"
    createDir dir
    let (_, code) = execCmdEx(quoteShellCommand([cli, "chain", bam, "-o", prefix,
      "+", "mark-duplicates", "+", "insert-size", "+", "quality-yield",
      "+", "write", prefix & ".marked.bam", "--index"]))
    check code == 0
    let cliFiles = listing(dir)
    check cliFiles == @["s.insert_size_metrics", "s.marked.bai", "s.marked.bam",
                        "s.marked.duplication_metrics", "s.quality_yield_metrics"]
    let keep = work / "cli-copy"
    createDir keep
    for f in cliFiles: copyFile(dir / f, keep / f)
    removeDir dir
    createDir dir
    let steps = %*[{"verb": "mark-duplicates"}, {"verb": "insert-size"}, {"verb": "quality-yield"},
      {"verb": "write", "options": {"output": prefix & ".marked.bam", "index": true}}]
    let r = chain(bam, steps, %*{"output": prefix}).check()
    check r.exitCode == 0
    check listing(dir) == cliFiles
    for f in cliFiles:
      if f.endsWith(".bam") or f.endsWith(".bai"):
        check readFile(dir / f) == readFile(keep / f)
      else:
        check normalize(readFile(dir / f)) == normalize(readFile(keep / f))

  test "read_table equals convert":
    let f = prefix & ".insert_size_metrics"
    let t = readTable(f).check()
    let (outp, code) = execCmdEx(quoteShellCommand([cli, "convert", f, "--format", "json", "-o", "-"]))
    check code == 0
    check parseJson(outp) == t.rows

  test "cancel from another thread":
    let sam = work / "big.sam"
    let gen = repo / "bindings/fixture/make_big_sam.py"
    check execCmdEx(quoteShellCommand(["python3", gen, sam])).exitCode == 0
    let dir = work / "cancelled"
    createDir dir
    let job = start(%*{"call": "chain",
      "args": [sam, [{"verb": "mark-duplicates"}, {"verb": "quality-yield"}], {"output": dir / "s"}]})
    var th: Thread[Job]
    proc canceller(j: Job) {.thread.} =
      sleep(100)
      try: j.free()
      except BammetricsError: freeRaised.store(true)
      discard j.cancel()
    createThread(th, canceller, job)
    let t0 = getMonoTime()
    let r = job.wait()
    let ms = (getMonoTime() - t0).inMilliseconds
    joinThread(th)
    echo &"cancel: exit {r.exitCode} kind {r.errorKind} wait {ms} ms"
    check r.exitCode == 130
    check r.errorKind == "cancelled"
    check freeRaised.load()  # free during a wait is refused
    check listing(dir).len == 0
    check job.wait().raw == r.raw
    job.free()
    expect BammetricsError:
      job.free()

removeDir work
