package io.github.nuin.bammetrics;

/** A reply with {@code ok} false, thrown by {@link Reply#orThrow()}. */
public final class BammetricsException extends RuntimeException {
    private final String kind;
    private final int exitCode;

    BammetricsException(String kind, String message, int exitCode) {
        super(message);
        this.kind = kind;
        this.exitCode = exitCode;
    }

    /** The {@code error.kind} of the reply, for example {@code usage} or {@code cancelled}. */
    public String kind() { return kind; }

    /** The command's exit code: 2 for a usage error, 130 after a cancel. */
    public int exitCode() { return exitCode; }
}
