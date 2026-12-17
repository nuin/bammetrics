package io.github.nuin.bammetrics;

import static java.lang.foreign.ValueLayout.ADDRESS;
import static java.lang.foreign.ValueLayout.JAVA_INT;

import java.lang.foreign.Arena;
import java.lang.foreign.FunctionDescriptor;
import java.lang.foreign.Linker;
import java.lang.foreign.MemorySegment;
import java.lang.foreign.SymbolLookup;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * The 13 exports of {@code bammetrics.h} (ABI 1). Every call takes JSON and returns a {@link Reply}. Run the JVM
 * with {@code --enable-native-access=ALL-UNNAMED}, or Java 25 prints a warning at the first call.
 */
public final class Bammetrics {
    private Bammetrics() {}

    /** The C interface version this binding was written for. */
    public static final int ABI_VERSION = 1;

    /** The 13 exported names, in the order of the header. */
    static final List<String> EXPORTS = List.of("bm_cancel", "bm_chain", "bm_check", "bm_free", "bm_job_free", "bm_qc",
            "bm_read_table", "bm_report", "bm_run_tool", "bm_start", "bm_tools", "bm_version", "bm_wait");

    private static final Linker LINKER = Linker.nativeLinker();
    private static final SymbolLookup LIB = Native.open();

    private static MethodHandle h(String name, FunctionDescriptor d) {
        return LINKER.downcallHandle(LIB.find(name).orElseThrow(() -> new UnsatisfiedLinkError(name)), d);
    }

    private static final MethodHandle VERSION = h("bm_version", FunctionDescriptor.of(ADDRESS));
    private static final MethodHandle TOOLS = h("bm_tools", FunctionDescriptor.of(ADDRESS));
    private static final MethodHandle RUN_TOOL = h("bm_run_tool", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle CHAIN = h("bm_chain", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle QC = h("bm_qc", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle CHECK = h("bm_check", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle REPORT = h("bm_report", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle READ_TABLE = h("bm_read_table", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle START = h("bm_start", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle WAIT = h("bm_wait", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle CANCEL = h("bm_cancel", FunctionDescriptor.of(JAVA_INT, ADDRESS));
    private static final MethodHandle JOB_FREE = h("bm_job_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle FREE = h("bm_free", FunctionDescriptor.ofVoid(ADDRESS));

    /** Copies a reply out of native memory and frees it. */
    private static Reply take(MemorySegment reply) {
        if (reply.equals(MemorySegment.NULL)) {
            throw new IllegalStateException("bammetrics returned a null reply");
        }
        String text;
        try {
            text = reply.reinterpret(Long.MAX_VALUE).getString(0);
        } finally {
            try {
                FREE.invokeExact(reply);
            } catch (Throwable t) {
                throw rethrow(t);
            }
        }
        return Reply.parse(text);
    }

    private static RuntimeException rethrow(Throwable t) {
        if (t instanceof RuntimeException r) throw r;
        if (t instanceof Error e) throw e;
        return new IllegalStateException(t);
    }

    /** One call: every argument a NUL-terminated copy, null kept as a null pointer. */
    private static Reply call(MethodHandle handle, String... args) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment[] a = new MemorySegment[args.length];
            for (int i = 0; i < a.length; i++) {
                a[i] = args[i] == null ? MemorySegment.NULL : arena.allocateFrom(args[i]);
            }
            MemorySegment reply = switch (a.length) {
                case 0 -> (MemorySegment) handle.invokeExact();
                case 1 -> (MemorySegment) handle.invokeExact(a[0]);
                case 2 -> (MemorySegment) handle.invokeExact(a[0], a[1]);
                default -> (MemorySegment) handle.invokeExact(a[0], a[1], a[2]);
            };
            return take(reply);
        } catch (Throwable t) {
            throw rethrow(t);
        }
    }

    private static String json(Object value) {
        return value == null ? null : Json.write(value);
    }

    /** The version, ABI and schema of the library (the {@code rows} member). */
    public static Reply version() { return call(VERSION); }

    /** The tool listing, {@code bammetrics tools --format json} (the {@code rows} member). */
    public static Reply tools() { return call(TOOLS); }

    /**
     * {@code bammetrics NAME KEY=VALUE ...}: each item is {@code KEY=VALUE}; a repeated key is a list option.
     */
    public static Reply runTool(String name, List<String> options) {
        if (options == null) {
            return runTool(name, (Map<String, ?>) null);
        }
        Map<String, Object> keys = new LinkedHashMap<>();
        for (String item : options) {
            int eq = item.indexOf('=');
            if (eq <= 0) {
                throw new IllegalArgumentException("not KEY=VALUE: " + item);
            }
            String key = item.substring(0, eq);
            String value = item.substring(eq + 1);
            Object had = keys.get(key);
            if (had == null) {
                keys.put(key, value);
            } else if (had instanceof List<?> l) {
                @SuppressWarnings("unchecked") List<Object> more = (List<Object>) l;
                more.add(value);
            } else {
                List<Object> more = new ArrayList<>();
                more.add(had);
                more.add(value);
                keys.put(key, more);
            }
        }
        return runTool(name, keys);
    }

    /** {@code bammetrics NAME ...} with the options as an object of Picard keys to a string, number, boolean or list. */
    public static Reply runTool(String name, Map<String, ?> options) {
        return call(RUN_TOOL, name, json(options));
    }

    /**
     * {@code bammetrics chain SOURCE ...}: {@code steps} is a list of verbs (strings) and
     * {@code {"verb": ..., "options": {...}}} maps, {@code options} the keywords of the Python {@code chain}.
     */
    public static Reply chain(String source, List<?> steps, Map<String, ?> options) {
        return call(CHAIN, source, json(steps), json(options));
    }

    /** {@code bammetrics qc ARGV}. */
    public static Reply qc(List<String> argv) { return call(QC, json(argv)); }

    /** {@code bammetrics check ARGV}. */
    public static Reply check(List<String> argv) { return call(CHECK, json(argv)); }

    /** {@code bammetrics report ARGV}. */
    public static Reply report(List<String> argv) { return call(REPORT, json(argv)); }

    /** The {@code metrics-1} table of a metrics file (Picard text, JSON or Parquet) in {@code rows}. */
    public static Reply readTable(Path path) { return call(READ_TABLE, path == null ? null : path.toString()); }

    /**
     * Starts a call as a job: {@code call} is one of {@code version}, {@code tools}, {@code run_tool}, {@code chain},
     * {@code qc}, {@code check}, {@code report}, {@code read_table}; {@code args} its arguments as the C function
     * takes them (JSON values).
     */
    public static Job start(String call, List<?> args) {
        Map<String, Object> request = new LinkedHashMap<>();
        request.put("call", call);
        request.put("args", args == null ? List.of() : args);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment job = (MemorySegment) START.invokeExact(arena.allocateFrom(Json.write(request)));
            return new Job(job);
        } catch (Throwable t) {
            throw rethrow(t);
        }
    }

    static Reply waitFor(MemorySegment job) {
        try {
            return take((MemorySegment) WAIT.invokeExact(job));
        } catch (Throwable t) {
            throw rethrow(t);
        }
    }

    static void cancel(MemorySegment job) {
        try {
            int ignored = (int) CANCEL.invokeExact(job);
        } catch (Throwable t) {
            throw rethrow(t);
        }
    }

    static void free(MemorySegment job) {
        try {
            JOB_FREE.invokeExact(job);
        } catch (Throwable t) {
            throw rethrow(t);
        }
    }
}
