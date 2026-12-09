// Writes the two JVM tables of CrosscheckFingerprints' Java behaviour that
// crates/core/src/java.rs must equal:
//
//   chm     crates/core/src/java/chm.tsv: the iteration order of a
//           ConcurrentHashMap(files) filled by putAll of each file's map in
//           file order (FingerprintChecker.fingerprintFiles at NUM_THREADS=1),
//           java::tests::chm_table
//   number  crates/core/src/java/number_format.tsv: NumberFormat.getInstance
//           (Locale.US) with at most 4 fraction digits, as writeMatrix prints
//           a LOD, java::tests::number_format_table
//
// Run with the JVM the `picard` wrapper uses:
//   java --add-opens java.base/java.util.concurrent=ALL-UNNAMED \
//     tests/data/JavaCrosscheck.java chm 2727 2000 > crates/core/src/java/chm.tsv
//   java tests/data/JavaCrosscheck.java number 2727 5000 > crates/core/src/java/number_format.tsv
// `chm-orders` in place of `chm` prints each row's files and whole order, for
// a row the checksum does not match.
//
// chm: each row is one seeded list of files, each file a list of keys whose
// hashCode is drawn (java.util.Random, the draws below, which the Rust test
// repeats) from a pool of 32 values, with collisions on purpose. Keys are
// distinct objects (identity equality), each file's keys fed through a
// LinkedHashMap so putAll sees them in the drawn order. Columns: row, the
// total key count, `tree` when a bin of the final table is a TreeBin (read
// by reflection) else `list`, and a checksum of the iteration order:
// c = c * 1000003 + index over the keys' global indices (long arithmetic).
//
// number: hex bits of the double, then the formatted text.
import java.lang.reflect.Field;
import java.text.NumberFormat;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Random;
import java.util.concurrent.ConcurrentHashMap;

public class JavaCrosscheck {
    static final class Key {
        final int hash;
        final int index;

        Key(int hash, int index) {
            this.hash = hash;
            this.index = index;
        }

        @Override
        public int hashCode() {
            return hash;
        }

        @Override
        public boolean equals(Object o) {
            return this == o;
        }
    }

    public static void main(String[] args) throws Exception {
        long seed = Long.parseLong(args[1]);
        int count = Integer.parseInt(args[2]);
        if (args[0].equals("chm")) {
            chm(seed, count, false);
        } else if (args[0].equals("chm-orders")) {
            chm(seed, count, true);
        } else if (args[0].equals("number")) {
            number(seed, count);
        } else {
            throw new IllegalArgumentException(args[0]);
        }
    }

    /** The draws of one row; java.rs's test repeats them in this order. */
    static List<int[]> draw(Random r) {
        int files = 1 + r.nextInt(r.nextInt(4) == 0 ? 200 : 12);
        int mode = r.nextInt(4);
        int[] pool = new int[32];
        for (int i = 0; i < 32; i++) {
            pool[i] = r.nextInt();
        }
        int perFile = r.nextInt(3) == 0 ? 41 : 9;
        List<int[]> out = new ArrayList<>();
        for (int f = 0; f < files; f++) {
            int[] keys = new int[r.nextInt(perFile)];
            for (int k = 0; k < keys.length; k++) {
                int base = pool[r.nextInt(32)];
                switch (mode) {
                    case 0 -> keys[k] = base;
                    case 1 -> keys[k] = base + (r.nextInt(4) << 4);
                    case 2 -> keys[k] = base ^ (r.nextInt(8) << 6);
                    default -> keys[k] = r.nextInt();
                }
            }
            out.add(keys);
        }
        return out;
    }

    static void chm(long seed, int count, boolean orders) throws Exception {
        Random r = new Random(seed);
        Field tableField = ConcurrentHashMap.class.getDeclaredField("table");
        tableField.setAccessible(true);
        StringBuilder out = new StringBuilder();
        out.append("row\tkeys\tbins\tchecksum\n");
        for (int row = 0; row < count; row++) {
            List<int[]> files = draw(r);
            ConcurrentHashMap<Key, Integer> map = new ConcurrentHashMap<>(files.size());
            int index = 0;
            for (int[] keys : files) {
                Map<Key, Integer> one = new LinkedHashMap<>();
                for (int h : keys) {
                    one.put(new Key(h, index), index);
                    index++;
                }
                map.putAll(one);
            }
            boolean tree = false;
            Object[] table = (Object[]) tableField.get(map);
            if (table != null) {
                for (Object bin : table) {
                    if (bin != null && bin.getClass().getSimpleName().equals("TreeBin")) {
                        tree = true;
                    }
                }
            }
            long checksum = 0;
            StringBuilder order = new StringBuilder();
            for (Key key : map.keySet()) {
                checksum = checksum * 1000003L + key.index;
                order.append(order.length() == 0 ? "" : ",").append(key.index);
            }
            if (orders) {
                out.append(row).append('\t').append(files.size()).append('\t');
                for (int[] keys : files) {
                    out.append(java.util.Arrays.toString(keys).replace(" ", ""));
                }
                out.append('\t').append(order).append('\n');
                continue;
            }
            out.append(row).append('\t').append(index).append('\t')
                .append(tree ? "tree" : "list").append('\t').append(checksum).append('\n');
        }
        System.out.print(out);
    }

    static void number(long seed, int count) {
        List<Double> xs = new ArrayList<>();
        double[] fixed = {0.0, -0.0, -0.00001, -1003.10874, 0.00005, -0.00005, 0.00015, 0.00025,
            0.00035, 1.00005, 2.5, 0.5, 1.5, 12345.67895, 1e23, 1e22, 9.999999999999999e22, 1e-300,
            -1e-300, Double.MIN_VALUE, -Double.MIN_VALUE, Double.MAX_VALUE, -Double.MAX_VALUE,
            Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, 1234567.12345,
            999.99995, 999.99994, 999.99996, -999.99995, 0.99995, 0.00004999999999999999,
            28.615429, -17.34287, 31.068321, 1000.0, 1000000.0, 123.0, 0.1, 0.2, 0.3};
        for (double x : fixed) {
            xs.add(x);
        }
        for (int k = -200; k <= 200; k++) {
            xs.add(k / 20000d);
            xs.add(Double.parseDouble(k + ".00005"));
        }
        Random r = new Random(seed);
        while (xs.size() < count) {
            int kind = r.nextInt(8);
            double u = r.nextDouble();
            double x;
            if (kind < 2) {
                x = -2000 + 4000 * u;
            } else if (kind < 3) {
                x = (r.nextBoolean() ? -1 : 1) * StrictMath.pow(10d, -12 + 30 * u);
            } else if (kind < 5) {
                long n = r.nextInt(2_000_000) - 1_000_000L;
                x = Double.parseDouble(n / 10000 + "." + String.format("%04d", Math.abs(n % 10000)) + "5");
                if (n < 0 && n / 10000 == 0) {
                    x = -x;
                }
            } else if (kind < 6) {
                x = (u - 0.5) * 2e-4;
            } else if (kind < 7) {
                x = r.nextInt(20_000_000) - 10_000_000;
            } else {
                x = (r.nextInt(400_000) - 200_000) / 20000d;
            }
            xs.add(x);
        }
        NumberFormat format = NumberFormat.getInstance(Locale.US);
        format.setMaximumFractionDigits(4);
        StringBuilder out = new StringBuilder();
        out.append("bits\ttext\n");
        for (int i = 0; i < count; i++) {
            double x = xs.get(i);
            out.append(String.format("%016x", Double.doubleToRawLongBits(x))).append('\t')
                .append(format.format(x)).append('\n');
        }
        System.out.print(out);
    }
}
