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
//   java -Duser.language=en -Duser.country=US tests/data/JavaCrosscheck.java decimal2 3636 3000 \
//     > crates/core/src/java/decimal_format_two.tsv
//   java tests/data/JavaCrosscheck.java barcodes 3636 400 > crates/core/src/illumina/matcher/barcode_order.tsv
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
//
// decimal2: the same columns for new DecimalFormat("#.##") (CollectIlluminaBasecallingMetrics'
// MEAN_PCT and SD_PCT cells), java::number_format::tests::decimal_format_two_jvm.
//
// barcodes: the iteration order of BarcodeExtractor's HashSet<ByteString> (new HashSet<>(n),
// hash 31 * h + byte over every segment's bytes), illumina::matcher::tests::matcher_jvm_order_rows.
// Each row draws n, the segment lengths and the bases from java.util.Random as the Rust test
// repeats them; columns: row, n, `tree` when a bin of the final table is a TreeNode else
// `list`, and a checksum of the order (c = c * 1000003 + index over the indices of the drawn
// barcodes kept, long arithmetic). A first row `fixed` holds the 13 barcodes of
// ExtractIlluminaBarcodesTest in their order.
import java.text.DecimalFormat;
import java.util.HashSet;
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
        } else if (args[0].equals("decimal2")) {
            decimal2(seed, count);
        } else if (args[0].equals("barcodes")) {
            barcodes(seed, count);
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

    static void decimal2(long seed, int count) {
        List<Double> xs = new ArrayList<>();
        double[] fixed = {0.0, -0.0, 0.5, -0.5, 0.005, 0.015, 0.025, 0.035, 0.045, 0.125, 0.375,
            1.005, 2.675, 66.66666666666667, 83.33333333333334, 35.35533905932738, 47.14045207910317,
            14.285714285714285, 100.0, 93.15, 33.333333333333336, 99.995, 99.99499999999999,
            -0.001, -0.004, -0.005, -0.006, 1e-300, 1e22, 123456789.125, Double.NaN,
            Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.MIN_VALUE, 0.1, 0.2, 0.3};
        for (double x : fixed) {
            xs.add(x);
        }
        for (int k = -400; k <= 400; k++) {
            xs.add(k / 200d);
            xs.add(k / 2000d);
            xs.add(Double.parseDouble((k / 100) + "." + String.format("%02d", Math.abs(k % 100)) + "5"));
        }
        Random r = new Random(seed);
        while (xs.size() < count) {
            int kind = r.nextInt(5);
            double u = r.nextDouble();
            double x;
            if (kind == 0) {
                x = 100 * u;
            } else if (kind == 1) {
                int clusters = 1 + r.nextInt(1000);
                x = 100.0 * r.nextInt(clusters + 1) / clusters;
            } else if (kind == 2) {
                x = r.nextInt(100_000) / 1000d;
            } else if (kind == 3) {
                x = (r.nextBoolean() ? -1 : 1) * StrictMath.pow(10d, -6 + 12 * u);
            } else {
                x = Math.sqrt(r.nextInt(1_000_000)) / (1 + r.nextInt(100));
            }
            xs.add(x);
        }
        DecimalFormat format = new DecimalFormat("#.##");
        StringBuilder out = new StringBuilder();
        out.append("bits\ttext\n");
        for (int i = 0; i < count; i++) {
            double x = xs.get(i);
            out.append(String.format("%016x", Double.doubleToRawLongBits(x))).append('\t')
                .append(format.format(x)).append('\n');
        }
        System.out.print(out);
    }

    static final class ByteString {
        final byte[][] bytes;
        final int hash;
        final int index;

        ByteString(byte[][] bytes, int index) {
            this.bytes = bytes;
            this.index = index;
            int h = 0;
            for (byte[] bs : bytes) {
                for (byte b : bs) {
                    h = 31 * h + b;
                }
            }
            this.hash = h;
        }

        @Override
        public int hashCode() {
            return hash;
        }

        @Override
        public boolean equals(Object o) {
            ByteString that = (ByteString) o;
            if (hash != that.hash || bytes.length != that.bytes.length) {
                return false;
            }
            for (int i = 0; i < bytes.length; i++) {
                if (!java.util.Arrays.equals(bytes[i], that.bytes[i])) {
                    return false;
                }
            }
            return true;
        }
    }

    static void barcodes(long seed, int count) throws Exception {
        Random r = new Random(seed);
        Field tableField = java.util.HashMap.class.getDeclaredField("table");
        Field mapField = HashSet.class.getDeclaredField("map");
        tableField.setAccessible(true);
        mapField.setAccessible(true);
        String alphabet = "ACGTN";
        StringBuilder out = new StringBuilder();
        out.append("row\tbarcodes\tbins\torder\n");
        String[] fixed = {"CAACTCTC", "CAACTCTG", "ACAGGTAT", "GACCGTTG", "ATTATCAA", "TGCTGCTG",
            "AACAATGG", "TGTAATCA", "GCCGTCGA", "GTCCACAG", "TTGTCTAT", "GTGGAGAC", "TTGCAAAT"};
        HashSet<ByteString> test = new HashSet<>(fixed.length);
        for (int i = 0; i < fixed.length; i++) {
            test.add(new ByteString(new byte[][] {fixed[i].getBytes("US-ASCII")}, i));
        }
        StringBuilder names = new StringBuilder();
        for (ByteString b : test) {
            names.append(names.length() == 0 ? "" : ",").append(fixed[b.index]);
        }
        out.append("fixed\t").append(String.join(",", fixed)).append("\tlist\t").append(names).append('\n');
        for (int row = 0; row < count; row++) {
            int n = 1 + r.nextInt(r.nextInt(4) == 0 ? 200 : 40);
            int segments = 1 + r.nextInt(3);
            int[] lengths = new int[segments];
            for (int s = 0; s < segments; s++) {
                lengths[s] = 1 + r.nextInt(r.nextBoolean() ? 3 : 10);
            }
            List<ByteString> drawn = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                byte[][] bytes = new byte[segments][];
                for (int s = 0; s < segments; s++) {
                    bytes[s] = new byte[lengths[s]];
                    for (int k = 0; k < lengths[s]; k++) {
                        bytes[s][k] = (byte) alphabet.charAt(r.nextInt(5));
                    }
                }
                drawn.add(new ByteString(bytes, i));
            }
            HashSet<ByteString> set = new HashSet<>(n);
            set.addAll(drawn);
            boolean tree = false;
            Object[] table = (Object[]) tableField.get(mapField.get(set));
            if (table != null) {
                for (Object bin : table) {
                    if (bin != null && bin.getClass().getSimpleName().equals("TreeNode")) {
                        tree = true;
                    }
                }
            }
            long checksum = 0;
            for (ByteString b : set) {
                checksum = checksum * 1000003L + b.index;
            }
            out.append(row).append('\t').append(n).append('\t').append(tree ? "tree" : "list")
                .append('\t').append(checksum).append('\n');
        }
        System.out.print(out);
    }
}
