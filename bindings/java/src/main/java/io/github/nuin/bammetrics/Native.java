package io.github.nuin.bammetrics;

import java.io.IOException;
import java.io.InputStream;
import java.io.UncheckedIOException;
import java.lang.foreign.Arena;
import java.lang.foreign.SymbolLookup;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.Locale;

/** Finds the library inside the jar, copies it to a temporary file and opens it. */
final class Native {
    private Native() {}

    /** The resource directory of a platform: {@code macos-aarch64}, {@code linux-x86_64}, ... */
    static String platform(String osName, String osArch) {
        String os = osName.toLowerCase(Locale.ROOT);
        String arch = osArch.toLowerCase(Locale.ROOT);
        String o = os.contains("mac") || os.contains("darwin") ? "macos" : os.contains("linux") ? "linux" : os.replace(' ', '_');
        String a = (arch.equals("aarch64") || arch.equals("arm64")) ? "aarch64"
                : (arch.equals("amd64") || arch.equals("x86_64")) ? "x86_64" : arch;
        return o + "-" + a;
    }

    static String platform() {
        return platform(System.getProperty("os.name"), System.getProperty("os.arch"));
    }

    static String fileName(String platform) {
        return platform.startsWith("macos") ? "libbammetrics.dylib" : "libbammetrics.so";
    }

    static SymbolLookup open() {
        return open(platform());
    }

    static SymbolLookup open(String platform) {
        String file = fileName(platform);
        String resource = "/META-INF/native/" + platform + "/" + file;
        try (InputStream in = Native.class.getResourceAsStream(resource)) {
            if (in == null) {
                throw new UnsatisfiedLinkError("bammetrics: this jar has no library for " + platform + " (" + resource
                        + "); supported: macos-aarch64, macos-x86_64, linux-aarch64, linux-x86_64 with glibc");
            }
            Path dir = Files.createTempDirectory("bammetrics-");
            Path lib = dir.resolve(file);
            Files.copy(in, lib, StandardCopyOption.REPLACE_EXISTING);
            lib.toFile().deleteOnExit();
            dir.toFile().deleteOnExit();
            return SymbolLookup.libraryLookup(lib, Arena.global());
        } catch (IOException e) {
            throw new UncheckedIOException(e);
        }
    }
}
