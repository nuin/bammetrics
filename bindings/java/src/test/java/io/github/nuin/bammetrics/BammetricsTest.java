package io.github.nuin.bammetrics;

import static org.junit.jupiter.api.Assertions.*;

import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import java.io.IOException;
import java.lang.foreign.SymbolLookup;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** The language fixture of bindings/fixture/README.md in JUnit. */
class BammetricsTest {
    static final ObjectMapper JSON = new ObjectMapper();
    static final Path REPO = Path.of(env("BAMMETRICS_REPO", System.getProperty("repo.root"))).toAbsolutePath().normalize();
    static final Path CLI = Path.of(env("BAMMETRICS_CLI", REPO.resolve("target/release/bammetrics").toString()));
    static final Path MARKDUP = REPO.resolve("tests/data/markdup.bam");
    static final Path GENERATOR = REPO.resolve("bindings/fixture/make_big_sam.py");

    static String env(String name, String fallback) {
        String v = System.getenv(name);
        return v == null || v.isEmpty() ? fallback : v;
    }

    static Path cliChain(Path dir) throws Exception {
        Path prefix = dir.resolve("s");
        run(List.of(CLI.toString(), "chain", MARKDUP.toString(), "-o", prefix.toString(), "+", "mark-duplicates", "+",
                "insert-size", "+", "quality-yield", "+", "write", prefix + ".marked.bam", "--index"));
        return prefix;
    }

    static byte[] run(List<String> command) throws Exception {
        Process p = new ProcessBuilder(command).directory(REPO.toFile()).redirectError(ProcessBuilder.Redirect.INHERIT).start();
        byte[] out = p.getInputStream().readAllBytes();
        assertEquals(0, p.waitFor(), String.join(" ", command));
        return out;
    }

    /** Name to bytes, the lines starting {@code # Started on:} dropped. */
    static Map<String, String> snapshot(Path dir) throws IOException {
        Map<String, String> seen = new TreeMap<>();
        try (var files = Files.list(dir)) {
            for (Path p : files.toList()) {
                String text = new String(Files.readAllBytes(p), StandardCharsets.ISO_8859_1);
                seen.put(p.getFileName().toString(), String.join("\n",
                        Arrays.stream(text.split("\n", -1)).filter(l -> !l.startsWith("# Started on:")).toList()));
            }
        }
        return seen;
    }

    static void clear(Path dir) throws IOException {
        try (var files = Files.list(dir)) {
            for (Path p : files.toList()) Files.delete(p);
        }
    }

    @Test
    void versionReply() throws Exception {
        Reply r = Bammetrics.version().orThrow();
        assertEquals("bammetrics.embed/1", r.value().get("schema"));
        assertEquals(1L, r.value().get("abi"));
        assertTrue(Bammetrics.tools().ok());
    }

    @Test
    void everyExportResolves() {
        SymbolLookup lib = Native.open();
        assertEquals(13, Bammetrics.EXPORTS.size());
        for (String name : Bammetrics.EXPORTS) {
            assertTrue(lib.find(name).isPresent(), name);
        }
    }

    @Test
    void nullArgumentIsExit2() {
        assertEquals(2, Bammetrics.runTool(null, (Map<String, ?>) null).exitCode());
        assertEquals(2, Bammetrics.qc(null).exitCode());
        assertEquals(2, Bammetrics.check(null).exitCode());
        assertEquals(2, Bammetrics.report(null).exitCode());
        assertEquals(2, Bammetrics.readTable(null).exitCode());
        BammetricsException e = assertThrows(BammetricsException.class, () -> Bammetrics.qc(null).orThrow());
        assertEquals(2, e.exitCode());
    }

    @Test
    void closeTwiceIsNoOp() {
        Job job = Bammetrics.start("version", List.of());
        assertTrue(job.await().ok());
        job.close();
        job.close();
        job.cancel();
        assertThrows(IllegalStateException.class, job::await);
    }

    @Test
    void platformMapping() {
        assertEquals("macos-aarch64", Native.platform("Mac OS X", "aarch64"));
        assertEquals("macos-x86_64", Native.platform("Mac OS X", "x86_64"));
        assertEquals("linux-aarch64", Native.platform("Linux", "arm64"));
        assertEquals("linux-x86_64", Native.platform("Linux", "amd64"));
        assertEquals("libbammetrics.dylib", Native.fileName("macos-aarch64"));
        assertEquals("libbammetrics.so", Native.fileName("linux-x86_64"));
    }

    @Test
    void missingNativeGivesClearError() {
        UnsatisfiedLinkError e = assertThrows(UnsatisfiedLinkError.class, () -> Native.open("plan9-mips"));
        assertTrue(e.getMessage().contains("plan9-mips"), e.getMessage());
        assertTrue(e.getMessage().contains("/META-INF/native/plan9-mips/libbammetrics.so"), e.getMessage());
    }

    @Test
    @DisplayName("chain equals CLI")
    void chainEqualsCli(@TempDir Path tmp) throws Exception {
        Path prefix = cliChain(tmp);
        Map<String, String> expected = snapshot(tmp);
        assertEquals(List.of("s.insert_size_metrics", "s.marked.bai", "s.marked.bam", "s.marked.duplication_metrics",
                "s.quality_yield_metrics"), new ArrayList<>(expected.keySet()));
        clear(tmp);
        List<Object> steps = List.of("mark-duplicates", "insert-size", "quality-yield",
                Map.of("verb", "write", "options", Map.of("output", prefix + ".marked.bam", "index", true)));
        Reply r = Bammetrics.chain(MARKDUP.toString(), steps, Map.of("output", prefix.toString()));
        assertTrue(r.ok(), r.json());
        assertEquals(expected, snapshot(tmp));
    }

    @Test
    @DisplayName("read_table equals convert")
    void readTableEqualsConvert(@TempDir Path tmp) throws Exception {
        Path prefix = cliChain(tmp);
        Path metrics = Path.of(prefix + ".insert_size_metrics");
        Reply r = Bammetrics.readTable(metrics);
        assertTrue(r.ok(), r.json());
        JsonNode table = JSON.readTree(r.json()).get("rows");
        JsonNode expected = JSON.readTree(run(List.of(CLI.toString(), "convert", metrics.toString(), "--format", "json", "-o", "-")));
        assertEquals(expected, table);
    }

    static Path bigSam(Path dir) throws Exception {
        String given = System.getenv("BAMMETRICS_BIG_SAM");
        if (given != null && !given.isEmpty()) {
            return Path.of(given);
        }
        Path sam = dir.resolve("big.sam");
        run(List.of("python3", GENERATOR.toString(), sam.toString()));
        return sam;
    }

    static Job startBig(Path tmp, Path out) throws Exception {
        Path sam = bigSam(tmp);
        Files.createDirectory(out);
        return Bammetrics.start("chain", List.of(sam.toString(), List.of("mark-duplicates", "quality-yield"),
                Map.of("output", out.resolve("s").toString())));
    }

    @Test
    @DisplayName("cancel from another thread")
    void cancelFromAnotherThread(@TempDir Path tmp) throws Exception {
        Path out = tmp.resolve("out");
        ExecutorService pool = Executors.newSingleThreadExecutor();
        try (Job job = startBig(tmp, out)) {
            Future<Reply> waiter = pool.submit(job::await);
            Thread.sleep(100);
            job.cancel();
            Reply first = waiter.get(30, TimeUnit.SECONDS);
            assertFalse(first.ok());
            assertEquals(130, first.exitCode());
            assertEquals("cancelled", first.errorKind());
            assertEquals(first, job.await(), "a second wait gives the same reply");
            try (var files = Files.list(out)) {
                assertEquals(0, files.count(), "no file after the cancel");
            }
        } finally {
            pool.shutdownNow();
        }
    }

    @Test
    void closeWhileAnotherThreadWaits(@TempDir Path tmp) throws Exception {
        Path out = tmp.resolve("out");
        ExecutorService pool = Executors.newSingleThreadExecutor();
        try {
            Job job = startBig(tmp, out);
            Future<Reply> waiter = pool.submit(job::await);
            Thread.sleep(100);
            job.close();
            Reply r = waiter.get(30, TimeUnit.SECONDS);
            assertEquals(130, r.exitCode());
            assertEquals("cancelled", r.errorKind());
            job.close();
        } finally {
            pool.shutdownNow();
        }
    }

    /**
     * {@code start(...).await()} holds no reference to the job but {@code this} during the native wait. Under a
     * collector run every millisecond and after enough calls for the JIT to compile {@code await}, the job stays
     * reachable until the wait returns: every reply is whole and the process does not crash.
     */
    @Test
    void awaitOnAnUnreferencedJobUnderCollection(@TempDir Path tmp) throws Exception {
        Thread collector = Thread.ofPlatform().daemon().start(() -> {
            while (!Thread.currentThread().isInterrupted()) {
                System.gc();
                try {
                    Thread.sleep(1);
                } catch (InterruptedException e) {
                    return;
                }
            }
        });
        try {
            for (int i = 0; i < 20_000; i++) {
                Reply r = Bammetrics.start("version", List.of()).await();
                assertTrue(r.ok(), r.json());
            }
            Reply chain = Bammetrics.start("chain", List.of(MARKDUP.toString(), List.of("quality-yield"),
                    Map.of("output", tmp.resolve("s").toString()))).await();
            assertTrue(chain.ok(), chain.json());
        } finally {
            collector.interrupt();
            collector.join();
        }
    }

    @Test
    void cancelAfterFinishKeepsTheReply() throws Exception {
        try (Job job = Bammetrics.start("version", List.of())) {
            Reply done = job.await();
            job.cancel();
            assertTrue(done.ok());
            assertEquals(done, job.await());
        }
    }
}
