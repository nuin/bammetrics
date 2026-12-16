package bammetrics

import (
	"bytes"
	"encoding/json"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"reflect"
	"strings"
	"sync"
	"testing"
	"time"
)

// repo is the checkout with tests/data: BAMMETRICS_REPO, else two levels above bindings/go.
func repo(t *testing.T) string {
	t.Helper()
	if r := os.Getenv("BAMMETRICS_REPO"); r != "" {
		return r
	}
	wd, err := os.Getwd()
	if err != nil {
		t.Fatal(err)
	}
	return filepath.Clean(filepath.Join(wd, "..", ".."))
}

func cli(t *testing.T, args ...string) []byte {
	t.Helper()
	bin := os.Getenv("BAMMETRICS_CLI")
	if bin == "" {
		bin = filepath.Join(repo(t), "target", "release", "bammetrics")
	}
	cmd := exec.Command(bin, args...)
	cmd.Dir = repo(t)
	var stdout, stderr bytes.Buffer
	cmd.Stdout, cmd.Stderr = &stdout, &stderr
	if err := cmd.Run(); err != nil {
		t.Fatalf("cli %v: %v\n%s", args, err, stderr.String())
	}
	return stdout.Bytes()
}

// normalize drops the lines that carry a run time.
func normalize(b []byte) []byte {
	var keep [][]byte
	for _, l := range bytes.Split(b, []byte("\n")) {
		if !bytes.HasPrefix(l, []byte("# Started on:")) {
			keep = append(keep, l)
		}
	}
	return bytes.Join(keep, []byte("\n"))
}

func readDir(t *testing.T, dir string) map[string][]byte {
	t.Helper()
	files := map[string][]byte{}
	entries, err := os.ReadDir(dir)
	if err != nil {
		t.Fatal(err)
	}
	for _, e := range entries {
		b, err := os.ReadFile(filepath.Join(dir, e.Name()))
		if err != nil {
			t.Fatal(err)
		}
		files[e.Name()] = b
	}
	return files
}

func TestVersionAbi1(t *testing.T) {
	r, err := Version()
	if err != nil {
		t.Fatal(err)
	}
	if r.ABI != 1 || r.Schema != "bammetrics.embed/1" || !r.OK {
		t.Fatalf("%+v", r)
	}
	var rows struct {
		Name    string `json:"name"`
		Version string `json:"version"`
	}
	if err := json.Unmarshal(r.Rows, &rows); err != nil || rows.Name != "bammetrics" || rows.Version == "" {
		t.Fatalf("rows %s: %v", r.Rows, err)
	}
	if tl, err := Tools(); err != nil || len(tl.Rows) == 0 {
		t.Fatalf("tools: %v", err)
	}
}

func TestUsageErrorKind(t *testing.T) {
	r, err := RunTool("NoSuchTool", nil)
	e, ok := err.(*Error)
	if !ok || e.Kind != "usage" || e.ExitCode != 2 || r == nil || r.OK {
		t.Fatalf("want usage 2, got %v %+v", err, r)
	}
}

func chainEqualsCLI(t *testing.T) {
	bam := filepath.Join(repo(t), "tests", "data", "markdup.bam")
	dir := t.TempDir()
	prefix := filepath.Join(dir, "s")
	marked := prefix + ".marked.bam"
	cli(t, "chain", bam, "-o", prefix, "+", "mark-duplicates", "+", "insert-size", "+", "quality-yield",
		"+", "write", marked, "--index")
	want := readDir(t, dir)
	if len(want) != 5 {
		t.Fatalf("CLI wrote %d files", len(want))
	}
	for name := range want {
		if err := os.Remove(filepath.Join(dir, name)); err != nil {
			t.Fatal(err)
		}
	}
	steps := []any{"mark-duplicates", "insert-size", "quality-yield",
		map[string]any{"verb": "write", "options": map[string]any{"output": marked, "index": true}}}
	r, err := Chain(bam, steps, map[string]any{"output": prefix})
	if err != nil {
		t.Fatal(err)
	}
	got := readDir(t, dir)
	if len(got) != len(want) || len(r.Files) != len(want) {
		t.Fatalf("files: library %d (reply %d), CLI %d", len(got), len(r.Files), len(want))
	}
	for name, w := range want {
		g, ok := got[name]
		if !ok {
			t.Errorf("library lacks %s", name)
		} else if !bytes.Equal(normalize(g), normalize(w)) {
			t.Errorf("%s differs (%d vs %d bytes)", name, len(g), len(w))
		}
	}
}

func readTableEqualsConvert(t *testing.T) {
	bam := filepath.Join(repo(t), "tests", "data", "markdup.bam")
	dir := t.TempDir()
	prefix := filepath.Join(dir, "s")
	if _, err := Chain(bam, []any{"insert-size"}, map[string]any{"output": prefix}); err != nil {
		t.Fatal(err)
	}
	file := prefix + ".insert_size_metrics"
	r, err := ReadTable(file)
	if err != nil {
		t.Fatal(err)
	}
	decode := func(b []byte) any {
		var v any
		d := json.NewDecoder(bytes.NewReader(b))
		d.UseNumber()
		if err := d.Decode(&v); err != nil {
			t.Fatal(err)
		}
		return v
	}
	want := decode(cli(t, "convert", file, "--format", "json", "-o", "-"))
	if got := decode(r.Rows); !reflect.DeepEqual(got, want) {
		t.Errorf("read_table differs from convert\n%s\n%v", r.Rows, want)
	}
}

// bigSam writes the 600,000-read SAM of bindings/fixture/make_big_sam.py.
func bigSam(t *testing.T, path string) {
	t.Helper()
	var sb strings.Builder
	sb.WriteString("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@RG\tID:rg1\tSM:s1\tLB:lib1\tPU:fc1.1\n")
	quality := strings.Repeat("I", 50)
	const reads = 600_000
	bases := make([]byte, 50)
	for i := 0; i < reads; i++ {
		for b := range bases {
			bases[b] = "ACGT"[(i+b)%4]
		}
		fmt.Fprintf(&sb, "r%d\t0\tchr1\t%d\t60\t50M\t*\t0\t0\t%s\t%s\tRG:Z:rg1\n", i, 1+i*49_950/reads, bases, quality)
	}
	if err := os.WriteFile(path, []byte(sb.String()), 0o644); err != nil {
		t.Fatal(err)
	}
}

func cancelFromAnotherThread(t *testing.T) {
	dir := t.TempDir()
	sam := filepath.Join(dir, "big.sam")
	bigSam(t, sam)
	out := filepath.Join(dir, "out")
	if err := os.Mkdir(out, 0o755); err != nil {
		t.Fatal(err)
	}
	job := Start("chain", sam, []any{"mark-duplicates", "quality-yield"}, map[string]any{"output": filepath.Join(out, "s")})
	var wg sync.WaitGroup
	var first *Reply
	wg.Add(1)
	go func() { defer wg.Done(); first = job.Wait() }()
	time.Sleep(100 * time.Millisecond)
	job.Cancel()
	wg.Wait()
	second := job.Wait()
	job.Free()
	if first.OK || first.ExitCode != 130 || first.Error == nil || first.Error.Kind != "cancelled" {
		t.Fatalf("want cancelled 130, got %+v", first)
	}
	if first.Raw != second.Raw {
		t.Errorf("second wait differs:\n%s\n%s", first.Raw, second.Raw)
	}
	if left, _ := os.ReadDir(out); len(left) != 0 {
		t.Errorf("files left: %v", left)
	}
}

func TestSecondWaitSameReply(t *testing.T) {
	job := Start("version")
	a, b := job.Wait(), job.Wait()
	job.Cancel() // after the call finished: the finished reply stays
	c := job.Wait()
	job.Free()
	if !a.OK || a.Raw != b.Raw || a.Raw != c.Raw {
		t.Errorf("replies differ:\n%s\n%s\n%s", a.Raw, b.Raw, c.Raw)
	}
}

func TestFreeWaitsForWaiter(t *testing.T) {
	dir := t.TempDir()
	sam := filepath.Join(dir, "big.sam")
	bigSam(t, sam)
	job := Start("chain", sam, []any{"quality-yield"}, map[string]any{"output": filepath.Join(dir, "s")})
	var reply *Reply
	var wg sync.WaitGroup
	wg.Add(1)
	go func() { defer wg.Done(); reply = job.Wait() }()
	time.Sleep(50 * time.Millisecond)
	job.Free() // blocks until the waiter returns
	wg.Wait()
	if reply == nil || !reply.OK {
		t.Fatalf("waiter got %+v", reply)
	}
	job.Free() // a second Free does nothing
	if r := job.Wait(); r.OK || r.Error == nil || r.Error.Kind != "usage" {
		t.Errorf("wait after free: %+v", r)
	}
}

// TestFixture runs the three checks of bindings/fixture/README.md under their contract names.
func TestFixture(t *testing.T) {
	t.Run("chain equals CLI", chainEqualsCLI)
	t.Run("read_table equals convert", readTableEqualsConvert)
	t.Run("cancel from another thread", cancelFromAnotherThread)
}
