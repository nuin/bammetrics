import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

/**
 * Runs many Picard command lines in one JVM, for the seed sweeps of
 * test_downsample_sam.py and the seeded cases of the fingerprint tools: each
 * line of the file named first is a Picard class and its arguments, separated
 * by tabs. A class name with a dot is fully qualified
 * (picard.fingerprint.CheckFingerprint); one without is a class of
 * picard.sam (DownsampleSam). Prints the
 * exit code of each line, one per line, to standard output; Picard's own
 * log goes to standard error. Run as
 * `java -cp picard.jar tests/concordance/PicardBatch.java [--reset-fingerprint-random] LINES`,
 * under the Picard queue lock (picard_lock.held).
 *
 * `FingerprintChecker.random` is a private static final java.util.Random(42), so in one JVM
 * every fingerprint line after the first continues the stream the one before left. With
 * --reset-fingerprint-random it is set back to seed 42 before each line whose class starts
 * with picard.fingerprint., so each line draws as a single Picard run does.
 */
public class PicardBatch {
    /** Printed on standard error before each line's run with the line's index, so
     * run_picard.picard_batch_logs can give each line its own log. */
    static final String MARK = "##PicardBatch line ";

    public static void main(String[] args) throws Exception {
        boolean reset = false;
        String file = null;
        for (String arg : args) {
            if (arg.equals("--reset-fingerprint-random")) {
                reset = true;
            } else {
                file = arg;
            }
        }
        List<String> lines = Files.readAllLines(Path.of(file));
        int index = 0;
        for (String line : lines) {
            if (line.isEmpty()) {
                continue;
            }
            System.err.println(MARK + index++);
            System.err.flush();
            String[] fields = line.split("\t");
            String[] rest = java.util.Arrays.copyOfRange(fields, 1, fields.length);
            String name = fields[0].contains(".") ? fields[0] : "picard.sam." + fields[0];
            if (reset && name.startsWith("picard.fingerprint.")) {
                java.lang.reflect.Field random =
                    Class.forName("picard.fingerprint.FingerprintChecker")
                        .getDeclaredField("random");
                random.setAccessible(true);
                ((java.util.Random) random.get(null)).setSeed(42);
            }
            Class<?> tool = Class.forName(name);
            picard.cmdline.CommandLineProgram program =
                (picard.cmdline.CommandLineProgram) tool.getDeclaredConstructor().newInstance();
            int code;
            try {
                code = program.instanceMain(rest);
            } catch (Throwable error) {
                System.err.println(error);
                code = 1;
            }
            System.out.println(code);
            System.out.flush();
        }
    }
}
