use super::*;

/// FNV-1a over the ties as little-endian bytes, as
/// `sort_vcf::tests::fingerprint` takes it.
fn fingerprint(ties: &[u64]) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325u64;
    for byte in ties.iter().flat_map(|t| t.to_le_bytes()) {
        hash = (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3);
    }
    hash
}

/// The tie key of each of `records` records of one key, in push order.
fn ties_of_one_key(run: usize, records: usize, parallelism: usize) -> Vec<u64> {
    let mut order: RunOrder<(u32, i32), usize> = RunOrder::new(run, parallelism);
    let mut ties = vec![u64::MAX; records];
    for i in 0..records {
        for (tie, at) in order.push((0, 7), i).unwrap_or_default() {
            ties[at] = tie;
        }
    }
    for (tie, at) in order.finish() {
        ties[at] = tie;
    }
    ties
}

/// The tie keys `sort_vcf`'s `Pushing` gave 20,000 records of one place
/// at parallelism 4 before the run order moved here
/// (`sort_vcf::tests::pushed_ties_of_one_place_are_pinned`).
#[test]
fn run_order_equals_sort_vcf_pushing() {
    let short = ties_of_one_key(8_000, 20_000, 4);
    assert!(short.iter().enumerate().all(|(i, t)| i as u64 == *t));
    assert_eq!(fingerprint(&short), 0x3329_1c75_e5db_baa5);
    let long = ties_of_one_key(20_000, 20_000, 4);
    assert_eq!(
        long.iter()
            .enumerate()
            .filter(|(i, t)| *i as u64 != **t)
            .count(),
        10_000
    );
    assert_eq!(fingerprint(&long), 0x8e48_8d9c_dd8d_c225);
}

/// One thread: every run is TimSort, stable, and nothing is held.
#[test]
fn run_order_stable_at_parallelism_one() {
    let mut order: RunOrder<u8, usize> = RunOrder::new(1_000_000, 1);
    assert!(order.direct());
    for i in 0..30_000 {
        let released = order.push((i % 3) as u8, i).expect("released at once");
        assert_eq!(released, vec![(i as u64, i)]);
        assert_eq!(order.held(), 0);
    }
    assert!(order.finish().is_empty());
}

/// Runs of at most 8,192 records hold nothing at any parallelism.
#[test]
fn short_runs_hold_nothing() {
    let mut order: RunOrder<u8, usize> = RunOrder::new(HELD_RUN, 19);
    assert!(order.direct());
    assert_eq!(order.push(1, 0), Some(vec![(0, 0)]));
    let order: RunOrder<u8, usize> = RunOrder::new(HELD_RUN + 1, 19);
    assert!(!order.direct());
}

/// Held runs release whole, the last run at `finish`; a sort by (key,
/// tie) gives each run in `parallelSort`'s order and the runs merged ties
/// to the earlier run. Keys sort by the comparator given.
#[test]
fn held_runs_release_in_parallel_sort_order() {
    let reversed = |a: &u32, b: &u32| b.cmp(a);
    let mut order = RunOrder::with_comparator(10_000, 3, reversed);
    let keys: Vec<u32> = (0..25_000u32).map(|i| (i * 7919) % 13).collect();
    let mut got = Vec::new();
    for (i, &k) in keys.iter().enumerate() {
        match order.push(k, i) {
            Some(released) => {
                assert!((i + 1) % 10_000 == 0, "a run closes at {i}");
                assert_eq!(released.len(), 10_000);
                got.extend(released);
            }
            None => assert!(order.held() > 0),
        }
    }
    let last = order.finish();
    assert_eq!(last.len(), 5_000);
    got.extend(last);
    got.sort_by(|a, b| reversed(&keys[a.1], &keys[b.1]).then(a.0.cmp(&b.0)));
    let got: Vec<usize> = got.into_iter().map(|(_, i)| i).collect();
    let mut expected: Vec<(u32, usize, usize)> = Vec::new();
    for (r, chunk) in keys.chunks(10_000).enumerate() {
        let sorted = crate::java_parallel_sort::order(chunk, 3, |a, b| reversed(a, b));
        for (at, &i) in sorted.iter().enumerate() {
            expected.push((chunk[i as usize], r * 10_000 + at, r * 10_000 + i as usize));
        }
    }
    expected.sort_by(|a, b| reversed(&a.0, &b.0).then(a.1.cmp(&b.1)));
    let expected: Vec<usize> = expected.into_iter().map(|e| e.2).collect();
    assert_eq!(got, expected);
}

/// `RunKeys` alone: the caller holds the records.
#[test]
fn run_keys_say_where_each_record_goes() {
    let mut keys = RunKeys::new(3, 1, |a: &i32, b: &i32| a.cmp(b));
    assert_eq!(keys.push(5), Push::Now(0));
    assert_eq!(keys.push(5), Push::Now(1));
    assert_eq!(keys.finish(), None);
    let mut keys = RunKeys::new(9_000, 2, |a: &i32, b: &i32| a.cmp(b));
    assert!(!keys.direct());
    for _ in 0..8_999 {
        assert_eq!(keys.push(1), Push::Held);
    }
    let Push::Closed(closed) = keys.push(1) else {
        panic!("the run of 9,000 closes");
    };
    assert_eq!(closed.len(), 9_000);
    assert_eq!(keys.waiting(), 0);
    keys.push(2);
    let rest = keys.finish().expect("one record waits");
    assert_eq!(rest.ties().collect::<Vec<_>>(), [9_000]);
    assert_eq!(keys.pushed(), 9_001);
}
