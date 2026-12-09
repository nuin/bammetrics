// Writes crates/core/src/java_math/jvm.tsv: the bits of Math.log10(x),
// Math.pow(10, x) and Math.log(x) for seeded inputs x, which crates/core/src/java_math.rs must
// equal bit for bit (java_math::tests::jvm_table and log_table). Run with the JVM the
// `picard` wrapper uses:
//   /opt/homebrew/opt/openjdk/bin/java tests/data/JavaMath.java 2626 20000 > crates/core/src/java_math/jvm.tsv
//
// Two passes over the same inputs. The first runs in a child JVM with this
// class excluded from compilation, so each call goes through the
// interpreter's math entry. The second runs here after 200,000 warm-up calls,
// so the caller is compiled and HotSpot's compiled path (an intrinsic stub or
// the runtime's fdlibm) computes it.
//
// Inputs, in this order: the 101 exponents q / 10d of QualityUtil; fixed edge
// values (zeros, one, ten, 1 - 1e-16, the next double after one, the smallest
// normal and subnormal doubles, exponents whose power of ten is subnormal or
// overflows, NaN and the infinities); then seeded draws: ll + bump uniform in
// [-400, 300], sums uniform in [1, 3], probabilities 10^u with u uniform in
// [-320, 0], positive values 10^u with u in [-330, 310], and exponents near
// the subnormal edge of pow, uniform in [-324, -307]. The inputs are made
// with StrictMath and Double.parseDouble, so both passes see the same values.
//
// Lines: a header, then x, log10 interpreted, pow interpreted, log10 compiled,
// pow compiled, log interpreted, log compiled, each as the 16 hex digits of
// Double.doubleToRawLongBits.
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

public class JavaMath {
    public static void main(String[] args) throws Exception {
        long seed = Long.parseLong(args[0]);
        int count = Integer.parseInt(args[1]);
        double[] xs = inputs(seed, count);
        if (args.length > 2 && args[2].equals("--interpreted")) {
            StringBuilder out = new StringBuilder();
            for (double x : xs) {
                out.append(hex(Math.log10(x))).append('\t').append(hex(Math.pow(10d, x))).append('\t')
                    .append(hex(Math.log(x))).append('\n');
            }
            System.out.print(out);
            return;
        }
        String[] first = interpreted(seed, count);
        double sink = 0;
        for (int i = 0; i < 200_000; i++) {
            double x = xs[i % xs.length];
            double v = Math.log10(Math.abs(x) + 1) + Math.pow(10d, x / 1000d) + Math.log(Math.abs(x) + 1);
            if (Double.isFinite(v)) {
                sink += v;
            }
        }
        StringBuilder out = new StringBuilder();
        out.append("x\tlog10_interpreted\tpow_interpreted\tlog10_compiled\tpow_compiled\tlog_interpreted\tlog_compiled\n");
        for (int i = 0; i < xs.length; i++) {
            double x = xs[i];
            String[] interp = first[i].split("\t");
            out.append(hex(x)).append('\t').append(interp[0]).append('\t').append(interp[1]).append('\t')
                .append(hex(Math.log10(x))).append('\t').append(hex(Math.pow(10d, x))).append('\t')
                .append(interp[2]).append('\t').append(hex(Math.log(x))).append('\n');
        }
        System.out.print(out);
        if (!Double.isFinite(sink)) {
            System.err.println("the warm-up sum is not finite");
        }
    }

    static String[] interpreted(long seed, int count) throws Exception {
        String java = ProcessHandle.current().info().command().orElse("java");
        String source = System.getProperty("jdk.launcher.sourcefile");
        ProcessBuilder pb = new ProcessBuilder(java, "-XX:CompileCommand=quiet",
            "-XX:CompileCommand=exclude,JavaMath::*", source, Long.toString(seed),
            Integer.toString(count), "--interpreted");
        pb.redirectError(ProcessBuilder.Redirect.INHERIT);
        Process p = pb.start();
        String text = new String(p.getInputStream().readAllBytes());
        if (p.waitFor() != 0) {
            throw new IllegalStateException("the interpreted pass failed");
        }
        String[] lines = text.split("\n");
        if (lines.length != count) {
            throw new IllegalStateException("the interpreted pass gave " + lines.length + " lines");
        }
        return lines;
    }

    static double[] inputs(long seed, int count) {
        List<Double> xs = new ArrayList<>();
        for (int q = 0; q <= 100; q++) {
            xs.add(q / 10d);
        }
        double[] fixed = {0.0, -0.0, 1.0, 10.0, 2.0, 0.5, -1.0, -10.0, 100.0, 1 - 1e-16,
            Math.nextUp(1.0), Math.nextDown(1.0), Double.MIN_NORMAL, Double.MIN_VALUE,
            Double.MAX_VALUE, -307.0, -307.5, -308.0, -308.25, -309.0, -310.0, -315.0, -320.0,
            -323.0, -323.3, -323.306, -323.31, -324.0, -330.0, 300.0, 308.0, 308.25, 308.3,
            309.0, 0.30102999566398120, 1e-300, 3.0, 1.5, 0.1, 0.01, 0.001, 1e-16, 1e-17,
            Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY};
        for (double x : fixed) {
            xs.add(x);
        }
        for (int e = -30; e <= 30; e++) {
            xs.add((double) e);
            xs.add(Double.parseDouble("1e" + e));
        }
        Random random = new Random(seed);
        while (xs.size() < count) {
            int kind = random.nextInt(10);
            double u = random.nextDouble();
            double x;
            if (kind < 4) {
                x = -400 + 700 * u;
            } else if (kind < 6) {
                x = 1 + 2 * u;
            } else if (kind < 8) {
                x = StrictMath.pow(10d, -320 * u);
            } else if (kind < 9) {
                x = StrictMath.pow(10d, -330 + 640 * u);
            } else {
                x = -324 + 17 * u;
            }
            xs.add(x);
        }
        double[] out = new double[count];
        for (int i = 0; i < count; i++) {
            out[i] = xs.get(i);
        }
        return out;
    }

    static String hex(double x) {
        return String.format("%016x", Double.doubleToRawLongBits(x));
    }
}
