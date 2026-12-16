// Writes the JVM tables of crates/core/src/commons_math/jvm/ and the Rust file
// crates/core/src/commons_math/fast_math_tables.rs from commons-math3 3.6.1,
// the copy inside picard.jar 3.5.0. Run under the Picard queue's lock with the
// JVM the `picard` wrapper uses:
//   /opt/homebrew/opt/openjdk/bin/java -cp /opt/homebrew/Cellar/picard-tools/3.5.0/libexec/picard.jar \
//       tests/data/CommonsMath.java crates/core/src/commons_math/jvm crates/core/src/commons_math/fast_math_tables.rs
//
// Every double is the 16 hex digits of Double.doubleToRawLongBits; every int
// and long is decimal.
//
// mt.tsv: five MersenneTwister seeds (int 42, int -7, int 0, long 42, the
// array {42, 7, -2147483648}) and four methods (nextInt, nextDouble,
// nextLong, nextInt(n) with n = 1 + i % 37), each from a fresh generator; the
// first 1,000 values of each stream. mt_digest.tsv: the MD5 of all 10,000
// values of each stream, each value's text followed by a line end ("\n"),
// the value alone (no seed, method or index).
//
// permutation.tsv: what CalculateFingerprintMetrics draws, nextPermutation(3, 3)
// of a new RandomDataGenerator over one MersenneTwister(42), 10,000 times.
//
// gamma.tsv: regularizedGammaP, regularizedGammaQ and logGamma at the two
// shapes the tool reaches (a = 0.5 and 1.0); an exception as "Class: message".
// The inputs of eight more shapes are drawn and not written, so the seeded
// draws equal those of the research probe (MetricsMath.java).
//
// chisq.tsv: ChiSquareTest.chiSquare and chiSquareTest on seeded 3- and
// 2-category vectors, then ChiSquaredDistribution(null, k - 1)
// .cumulativeProbability(cdf_x).
//
// fastmath.tsv: FastMath.exp and FastMath.log on edges and seeded inputs.
//
// fast_math_tables.rs: FastMathLiteralArrays' EXP_INT_A, EXP_INT_B,
// EXP_FRAC_A, EXP_FRAC_B and LN_MANT read by reflection, each double written
// as the u64 of its raw bits, one per line.
import java.io.*;
import java.lang.reflect.Field;
import java.security.MessageDigest;
import java.util.*;
import org.apache.commons.math3.random.*;
import org.apache.commons.math3.special.Gamma;
import org.apache.commons.math3.distribution.ChiSquaredDistribution;
import org.apache.commons.math3.stat.inference.ChiSquareTest;
import org.apache.commons.math3.util.FastMath;

public class CommonsMath {
    static String h(double d) { return String.format("%016x", Double.doubleToRawLongBits(d)); }
    static final String[] SEEDS = {"int:42", "int:-7", "int:0", "long:42", "array:42,7,-2147483648"};
    static final String[] METHODS = {"nextInt", "nextDouble", "nextLong", "nextInt(n)"};
    static final int STREAM = 10000;
    static final int KEPT = 1000;

    static MersenneTwister mt(String s) {
        String[] p = s.split(":");
        switch (p[0]) {
            case "int": return new MersenneTwister(Integer.parseInt(p[1]));
            case "long": return new MersenneTwister(Long.parseLong(p[1]));
            default: return new MersenneTwister(Arrays.stream(p[1].split(",")).mapToInt(Integer::parseInt).toArray());
        }
    }

    static String draw(MersenneTwister g, String method, int i) {
        switch (method) {
            case "nextInt": return Integer.toString(g.nextInt());
            case "nextDouble": return h(g.nextDouble());
            case "nextLong": return Long.toString(g.nextLong());
            default: return Integer.toString(g.nextInt(1 + (i % 37)));
        }
    }

    static String gp(double a, double x, boolean p) {
        try { return h(p ? Gamma.regularizedGammaP(a, x) : Gamma.regularizedGammaQ(a, x)); }
        catch (Exception e) { return e.getClass().getSimpleName() + ": " + e.getMessage(); }
    }

    static double[] literal(String name) throws Exception {
        Class<?> c = Class.forName("org.apache.commons.math3.util.FastMathLiteralArrays");
        Field f = c.getDeclaredField(name);
        f.setAccessible(true);
        return (double[]) f.get(null);
    }

    static double[][] literalPairs(String name) throws Exception {
        Class<?> c = Class.forName("org.apache.commons.math3.util.FastMathLiteralArrays");
        Field f = c.getDeclaredField(name);
        f.setAccessible(true);
        return (double[][]) f.get(null);
    }

    static void table(PrintWriter w, String name, double[] values) {
        w.println();
        w.println("#[rustfmt::skip]");
        w.println("pub(super) static " + name + ": [u64; " + values.length + "] = [");
        for (double v : values) w.println("    0x" + h(v) + ",");
        w.println("];");
    }

    static void tables(File out) throws Exception {
        try (PrintWriter w = new PrintWriter(new FileWriter(out))) {
            w.println("//! `FastMathLiteralArrays` of commons-math3 3.6.1 (picard.jar 3.5.0), each");
            w.println("//! double as the `u64` of `Double.doubleToRawLongBits`. Generated: do not edit.");
            w.println("//!");
            w.println("//! /opt/homebrew/opt/openjdk/bin/java -cp /opt/homebrew/Cellar/picard-tools/3.5.0/libexec/picard.jar \\");
            w.println("//!     tests/data/CommonsMath.java crates/core/src/commons_math/jvm crates/core/src/commons_math/fast_math_tables.rs");
            table(w, "EXP_INT_A", literal("EXP_INT_A"));
            table(w, "EXP_INT_B", literal("EXP_INT_B"));
            table(w, "EXP_FRAC_A", literal("EXP_FRAC_A"));
            table(w, "EXP_FRAC_B", literal("EXP_FRAC_B"));
            double[][] mant = literalPairs("LN_MANT");
            w.println();
            w.println("#[rustfmt::skip]");
            w.println("pub(super) static LN_MANT: [[u64; 2]; " + mant.length + "] = [");
            for (double[] pair : mant) w.println("    [0x" + h(pair[0]) + ", 0x" + h(pair[1]) + "],");
            w.println("];");
        }
    }

    public static void main(String[] a) throws Exception {
        File dir = new File(a[0]);
        tables(new File(a[1]));
        try (PrintWriter w = new PrintWriter(new FileWriter(new File(dir, "mt.tsv")));
             PrintWriter d = new PrintWriter(new FileWriter(new File(dir, "mt_digest.tsv")))) {
            w.println("seed\tmethod\tindex\tvalue");
            d.println("seed\tmethod\tmd5");
            for (String s : SEEDS) {
                for (String m : METHODS) {
                    MersenneTwister g = mt(s);
                    MessageDigest md5 = MessageDigest.getInstance("MD5");
                    for (int i = 0; i < STREAM; i++) {
                        String v = draw(g, m, i);
                        md5.update((v + "\n").getBytes("US-ASCII"));
                        if (i < KEPT) w.println(s + "\t" + m + "\t" + i + "\t" + v);
                    }
                    StringBuilder hex = new StringBuilder();
                    for (byte b : md5.digest()) hex.append(String.format("%02x", b));
                    d.println(s + "\t" + m + "\t" + hex);
                }
            }
        }
        try (PrintWriter w = new PrintWriter(new FileWriter(new File(dir, "permutation.tsv")))) {
            w.println("index\tp0\tp1\tp2");
            RandomGenerator g = new MersenneTwister(42);
            for (int i = 0; i < 10000; i++) {
                int[] p = new RandomDataGenerator(g).nextPermutation(3, 3);
                w.println(i + "\t" + p[0] + "\t" + p[1] + "\t" + p[2]);
            }
        }
        double[] as = {0.5, 1.0, 0.1, 1.5, 2.0, 2.5, 3.0, 5.0, 10.0, 100.0};
        Random r = new Random(2828);
        try (PrintWriter w = new PrintWriter(new FileWriter(new File(dir, "gamma.tsv")))) {
            w.println("a\tx\tregularizedGammaP\tregularizedGammaQ\tlogGamma(a)");
            for (double av : as) {
                List<Double> xs = new ArrayList<>(Arrays.asList(0.0, -0.0, Double.MIN_VALUE, 1e-300, 1e-20, 1e-10, 1e-5,
                    0.25, 0.5, 1.0, av, av + 1 - 1e-12, av + 1, Math.nextUp(av + 1), Math.nextDown(av + 1), 2.0, 10.0,
                    100.0, 700.0, 746.0, 1000.0, 1e5, 1e300, Double.MAX_VALUE, Double.POSITIVE_INFINITY, Double.NaN, -1.0));
                for (int i = 0; i < 2000; i++) xs.add(StrictMath.pow(10, -8 + 12 * r.nextDouble()));
                for (int i = 0; i < 500; i++) xs.add(av + 1 + (r.nextDouble() - 0.5) * 2);
                if (av != 0.5 && av != 1.0) continue;
                for (double x : xs) w.println(h(av) + "\t" + h(x) + "\t" + gp(av, x, true) + "\t" + gp(av, x, false) + "\t" + h(Gamma.logGamma(av)));
            }
        }
        ChiSquareTest t = new ChiSquareTest();
        try (PrintWriter w = new PrintWriter(new FileWriter(new File(dir, "chisq.tsv")))) {
            w.println("expected\tobserved\tchiSquare\tchiSquareTest\tcdf_x\tcdf");
            for (int i = 0; i < 5000; i++) {
                int k = (i % 2 == 0) ? 3 : 2;
                double[] e = new double[k]; long[] o = new long[k];
                int blocks = 1 + r.nextInt(i % 5 == 0 ? 5 : 400);
                for (int j = 0; j < k; j++) { e[j] = blocks * (0.01 + r.nextDouble()); o[j] = r.nextInt(blocks + 1); }
                if (i % 7 == 0) { double s = 0; for (double v : e) s += v; long so = 0; for (long v : o) so += v; for (int j = 0; j < k; j++) e[j] = e[j] * so / s; }
                if (i % 11 == 0) Arrays.fill(o, 0L);
                StringBuilder es = new StringBuilder(), os = new StringBuilder();
                for (int j = 0; j < k; j++) { es.append(j > 0 ? "," : "").append(h(e[j])); os.append(j > 0 ? "," : "").append(o[j]); }
                String cs, ct;
                try { cs = h(t.chiSquare(e, o)); } catch (Exception ex) { cs = ex.getClass().getSimpleName(); }
                try { ct = h(t.chiSquareTest(e, o)); } catch (Exception ex) { ct = ex.getClass().getSimpleName() + ": " + ex.getMessage(); }
                double cx = r.nextDouble() * 50;
                w.println(es + "\t" + os + "\t" + cs + "\t" + ct + "\t" + h(cx) + "\t" + h(new ChiSquaredDistribution(null, k - 1.0).cumulativeProbability(cx)));
            }
        }
        try (PrintWriter w = new PrintWriter(new FileWriter(new File(dir, "fastmath.tsv")))) {
            w.println("x\tFastMath.exp\tFastMath.log");
            List<Double> xs = new ArrayList<>(Arrays.asList(0.0, -0.0, 1.0, -1.0, 709.0, 709.78, 710.0, -709.0, -709.5, -745.0, -746.0, -750.0,
                    Double.MIN_VALUE, Double.MIN_NORMAL, Double.MAX_VALUE, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN, 0.5, 2.0, 1e-300));
            for (int i = 0; i < 5000; i++) xs.add(-750 + 1460 * r.nextDouble());
            for (int i = 0; i < 5000; i++) xs.add(StrictMath.pow(10, -320 + 628 * r.nextDouble()));
            for (int i = 0; i < 2000; i++) xs.add(-1 + 2 * r.nextDouble());
            for (double x : xs) w.println(h(x) + "\t" + h(FastMath.exp(x)) + "\t" + h(FastMath.log(x)));
        }
    }
}
