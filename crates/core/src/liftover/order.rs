//! The iteration order of a `HashSet<Chain>`, which decides the order of
//! the below-threshold log lines, of the `diagnosticLiftover` lines and
//! which missing target `validateToSequences` names first.

/// Indices of chains, given by their `Chain.hashCode` in the order they
/// were added to a `HashSet` (no two equal), in the set's iteration order.
/// A bin of more than 8 chains in a table of 64 slots or more turns into a
/// tree in Java, whose order this does not model; such hashes (equal low
/// bits in 9 distinct chains over one query) keep the list order of the
/// bin.
pub(super) fn hash_set_order(hashes: &[i32]) -> Vec<usize> {
    crate::java::hash_map_order_checked(hashes)
        .unwrap_or_else(|| crate::java::hash_map_order_by_hash(hashes))
}
