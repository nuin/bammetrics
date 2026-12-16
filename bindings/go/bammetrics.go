// Package bammetrics calls the BAMmetrics C library (bammetrics-embed, ABI 1).
// Every call is JSON in and JSON out, schema bammetrics.embed/1.
//
// The static library is linked through CGO_LDFLAGS (scripts/embed-go.sh sets
// it): cmd/go refuses an archive whose objects carry __LLVM,__bitcode sections
// in a #cgo line, and the fat-LTO archive has them.
package bammetrics

/*
#cgo CFLAGS: -I${SRCDIR}/include
#cgo darwin LDFLAGS: -framework CoreFoundation -liconv -lm
#cgo linux LDFLAGS: -lunwind -lc -lm -lpthread -ldl
#include <stdlib.h>
#include "bammetrics.h"
*/
import "C"

import (
	"encoding/json"
	"fmt"
	"sync"
	"unsafe"
)

// File is one file a call wrote: its path and its kind (metrics, bam, index, ...).
type File struct {
	Path string `json:"path"`
	Kind string `json:"kind"`
}

// ErrorInfo is the `error` member of a reply.
type ErrorInfo struct {
	Kind    string `json:"kind"`
	Message string `json:"message"`
}

// Reply is the embed-1 envelope. Rows stays JSON; Raw is the reply text.
type Reply struct {
	Schema   string          `json:"schema"`
	ABI      int             `json:"abi"`
	OK       bool            `json:"ok"`
	ExitCode int             `json:"exit_code"`
	Error    *ErrorInfo      `json:"error"`
	Files    []File          `json:"files"`
	Rows     json.RawMessage `json:"rows"`
	Stdout   *string         `json:"stdout"`
	Log      []string        `json:"log"`
	Raw      string          `json:"-"`
}

// Error is a reply with ok false: kind usage, input, internal or cancelled.
type Error struct {
	Kind     string
	Message  string
	ExitCode int
}

func (e *Error) Error() string {
	return fmt.Sprintf("bammetrics %s (exit %d): %s", e.Kind, e.ExitCode, e.Message)
}

// Err is nil for a reply with ok true, else the *Error of the reply.
func (r *Reply) Err() error {
	if r.OK {
		return nil
	}
	e := &Error{ExitCode: r.ExitCode}
	if r.Error != nil {
		e.Kind, e.Message = r.Error.Kind, r.Error.Message
	}
	return e
}

// decode parses a reply text.
func decode(text string) *Reply {
	var r Reply
	if err := json.Unmarshal([]byte(text), &r); err != nil {
		r = Reply{Schema: "bammetrics.embed/1", ABI: 1, ExitCode: 1,
			Error: &ErrorInfo{Kind: "internal", Message: "reply is not JSON: " + err.Error()}}
	}
	r.Raw = text
	return &r
}

// take copies the text of a reply of the library, frees it and decodes it.
func take(p *C.char) *Reply {
	if p == nil {
		return decode("")
	}
	text := C.GoString(p)
	C.bm_free(p)
	return decode(text)
}

func result(r *Reply) (*Reply, error) { return r, r.Err() }

// withCString runs f on a C copy of s that lives for the call.
func withCString(s string, f func(*C.char)) {
	c := C.CString(s)
	defer C.free(unsafe.Pointer(c))
	f(c)
}

func toJSON(v any, empty string) (string, error) {
	if v == nil {
		return empty, nil
	}
	b, err := json.Marshal(v)
	if err != nil {
		return "", err
	}
	return string(b), nil
}

// argv is the JSON array of a command's arguments; nil is [].
func argv(args []string) string {
	if args == nil {
		args = []string{}
	}
	b, _ := json.Marshal(args)
	return string(b)
}

// Version is `bammetrics --version --json` in Rows.
func Version() (*Reply, error) { return result(take(C.bm_version())) }

// Tools is the tools-1 listing in Rows.
func Tools() (*Reply, error) { return result(take(C.bm_tools())) }

// ReadTable is the metrics-1 document of a metrics file (Picard text, JSON or Parquet) in Rows.
func ReadTable(path string) (*Reply, error) {
	var r *Reply
	withCString(path, func(p *C.char) { r = take(C.bm_read_table(p)) })
	return result(r)
}

// RunTool is `bammetrics NAME KEY=VALUE ...`: options is an object of Picard keys to a
// string, number, boolean or list. A nil options is {}.
func RunTool(tool string, options map[string]any) (*Reply, error) {
	o, err := toJSON(options, "{}")
	if err != nil {
		return nil, err
	}
	var r *Reply
	withCString(tool, func(n *C.char) {
		withCString(o, func(oc *C.char) { r = take(C.bm_run_tool(n, oc)) })
	})
	return result(r)
}

// Chain is `bammetrics chain SOURCE [options] + VERB ...`: steps is a list of verb names
// or {"verb": ..., "options": {...}}, options the keywords of the Python chain.
func Chain(source string, steps []any, options map[string]any) (*Reply, error) {
	s, err := toJSON(steps, "[]")
	if err != nil {
		return nil, err
	}
	o, err := toJSON(options, "{}")
	if err != nil {
		return nil, err
	}
	var r *Reply
	withCString(source, func(src *C.char) {
		withCString(s, func(sc *C.char) {
			withCString(o, func(oc *C.char) { r = take(C.bm_chain(src, sc, oc)) })
		})
	})
	return result(r)
}

func withArgv(args []string, call func(*C.char) *C.char) (*Reply, error) {
	var r *Reply
	withCString(argv(args), func(a *C.char) { r = take(call(a)) })
	return result(r)
}

// Qc is `bammetrics qc ARGS`.
func Qc(args []string) (*Reply, error) {
	return withArgv(args, func(a *C.char) *C.char { return C.bm_qc(a) })
}

// Check is `bammetrics check ARGS`.
func Check(args []string) (*Reply, error) {
	return withArgv(args, func(a *C.char) *C.char { return C.bm_check(a) })
}

// Report is `bammetrics report ARGS`.
func Report(args []string) (*Reply, error) {
	return withArgv(args, func(a *C.char) *C.char { return C.bm_report(a) })
}

// Job is a call running on its own thread. Wait and Cancel may run on different
// goroutines. Free waits for every Wait and Cancel in progress, then frees the C
// job once; a Wait or Free after that finds the job gone. There is no finalizer:
// a job never freed leaks its thread's reply.
type Job struct {
	mu      sync.Mutex
	idle    *sync.Cond
	holders int
	closing bool
	p       *C.struct_bm_job
}

// Start begins a call (version, tools, run_tool, chain, qc, check, report or
// read_table) with the arguments the matching function takes, as JSON values.
// A nil argument list is sent as [].
func Start(call string, args ...any) *Job {
	if args == nil {
		args = []any{}
	}
	b, err := json.Marshal(map[string]any{"call": call, "args": args})
	if err != nil {
		b = []byte("{}")
	}
	j := &Job{}
	j.idle = sync.NewCond(&j.mu)
	withCString(string(b), func(c *C.char) { j.p = C.bm_start(c) })
	return j
}

// hold takes the job for one call; false when the job is freed (or, for a wait, closing).
func (j *Job) hold(forWait bool) bool {
	j.mu.Lock()
	defer j.mu.Unlock()
	if j.p == nil || (forWait && j.closing) {
		return false
	}
	j.holders++
	return true
}

func (j *Job) release() {
	j.mu.Lock()
	j.holders--
	j.idle.Broadcast()
	j.mu.Unlock()
}

// Cancel sets the job's cancel flag and returns at once. A call that finished keeps its reply.
func (j *Job) Cancel() {
	if j.hold(false) {
		C.bm_cancel(j.p)
		j.release()
	}
}

// Wait blocks until the call ends and returns its reply; a second Wait returns the same reply.
// The goroutine's thread is held while it blocks, so other goroutines run on other threads.
func (j *Job) Wait() *Reply {
	if !j.hold(true) {
		return decode(`{"schema":"bammetrics.embed/1","abi":1,"ok":false,"exit_code":2,` +
			`"error":{"kind":"usage","message":"bammetrics: the job is freed"},"files":[],"rows":null,"stdout":null,"log":[]}`)
	}
	defer j.release()
	return take(C.bm_wait(j.p))
}

// Free waits for the Wait and Cancel calls in progress, then frees the job. A second Free does nothing.
func (j *Job) Free() {
	j.mu.Lock()
	j.closing = true
	for j.holders > 0 {
		j.idle.Wait()
	}
	p := j.p
	j.p = nil
	j.mu.Unlock()
	if p != nil {
		C.bm_job_free(p)
	}
}
