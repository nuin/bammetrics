package io.github.nuin.bammetrics;

import java.util.Map;

/**
 * One reply of the library (schema {@code bammetrics.embed/1}): the raw JSON text and the members every
 * reply has.
 *
 * @param json the reply as the library wrote it
 * @param ok false when the call failed
 * @param exitCode the exit code of the equivalent command line
 * @param errorKind {@code error.kind}, or null when {@code ok}
 * @param errorMessage {@code error.message}, or null when {@code ok}
 */
public record Reply(String json, boolean ok, int exitCode, String errorKind, String errorMessage) {

    static Reply parse(String json) {
        if (json == null) {
            throw new IllegalStateException("bammetrics returned no reply");
        }
        Map<String, Object> root = asObject(Json.parse(json));
        boolean ok = Boolean.TRUE.equals(root.get("ok"));
        int exit = root.get("exit_code") instanceof Number n ? n.intValue() : ok ? 0 : 1;
        String kind = null;
        String message = null;
        if (root.get("error") instanceof Map<?, ?> e) {
            kind = e.get("kind") instanceof String s ? s : null;
            message = e.get("message") instanceof String s ? s : null;
        }
        return new Reply(json, ok, exit, kind, message);
    }

    @SuppressWarnings("unchecked")
    private static Map<String, Object> asObject(Object v) {
        if (v instanceof Map<?, ?> m) {
            return (Map<String, Object>) m;
        }
        throw new IllegalStateException("bammetrics reply is not a JSON object");
    }

    /** The reply parsed: a Map of String to Map, List, String, Long, Double, Boolean or null. */
    public Map<String, Object> value() {
        return asObject(Json.parse(json));
    }

    /** This reply when {@code ok}, else a {@link BammetricsException}. */
    public Reply orThrow() {
        if (!ok) {
            throw new BammetricsException(errorKind, errorMessage, exitCode);
        }
        return this;
    }
}
