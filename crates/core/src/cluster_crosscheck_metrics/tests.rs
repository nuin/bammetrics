use super::*;

/// A row of `left`, `right` and `lod` (Picard text, empty for null), the
/// other 16 cells null but `RESULT` and `DATA_TYPE`.
fn row(left: &str, right: &str, lod: &str) -> Vec<Value> {
    let text = |t: &str| {
        if t.is_empty() {
            Value::Null
        } else {
            Value::Str(t.to_owned())
        }
    };
    let mut cells = vec![Value::Null; FIELDS.len()];
    cells[LEFT] = text(left);
    cells[RIGHT] = text(right);
    cells[2] = Value::Str("INCONCLUSIVE".to_owned());
    cells[3] = Value::Str("SAMPLE".to_owned());
    cells[LOD] = if lod.is_empty() {
        Value::Null
    } else {
        Value::Float(crate::java::parse_double(lod).expect("a double"))
    };
    cells
}

/// The rows of `a-b` edges at LOD 1.
fn edges(text: &str) -> Vec<Vec<Value>> {
    text.split_whitespace()
        .map(|pair| {
            let (a, b) = pair.split_once('-').expect("a-b");
            row(a, b, "1")
        })
        .collect()
}

/// The cluster ids in output order.
fn ids(out: &[Clustered]) -> Vec<i32> {
    let mut ids: Vec<i32> = Vec::new();
    for row in out {
        if ids.last() != Some(&row.cluster) {
            ids.push(row.cluster);
        }
    }
    ids
}

/// A committed fixture's rows.
fn fixture(name: &str) -> Vec<Vec<Value>> {
    let path = format!(
        "{}/../../tests/data/fingerprint/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).expect("fixture");
    crosscheck_rows(&path, &text).expect("rows")
}

/// `(CLUSTER, LEFT, RIGHT, LOD_SCORE)` as written.
fn printed(out: &[Clustered]) -> Vec<(i32, String, String, String)> {
    out.iter()
        .map(|r| {
            (
                r.cluster,
                r.cells[LEFT].picard_text(),
                r.cells[RIGHT].picard_text(),
                r.cells[LOD].picard_text(),
            )
        })
        .collect()
}

fn p(cluster: i32, left: &str, right: &str, lod: &str) -> (i32, String, String, String) {
    (cluster, left.to_owned(), right.to_owned(), lod.to_owned())
}

/// Picard printed `[26, 10, 29, 15]`: 26 and 10 share bin 10 of 16, and
/// `groupingBy` saw 10 first.
#[test]
fn wrap5_order() {
    let out = cluster(&fixture("cluster_wrap5.txt"), 0.0).expect("clusters");
    assert_eq!(ids(&out), [26, 10, 29, 15]);
}

#[test]
fn wrap6_order() {
    let rows = edges(
        "N31-N16 N2-N0 N9-N42 N37-N30 N23-N20 N1-N17 N31-N12 N26-N34 N34-N43 N6-N12 N36-N35 \
         N44-N16 N42-N39 N43-N5 N27-N21",
    );
    let out = cluster(&rows, 0.0).expect("clusters");
    assert_eq!(ids(&out), [0, 17, 2, 4, 22, 6, 8, 10, 13]);
}

/// The probe input of spec-Cluster section 8 (Picard's crosscheck of
/// `multi.vcf.gz` by SAMPLE, two LODs edited): `LEFT RIGHT LOD` without
/// the `P` of each sample.
const CHAIN3: &[&str] = &[
    "02 02 41.926022,02 01 -79.395057,02 04 -85.195036,02 03 5,02 06 -55.499003,",
    "02 05 -64.172219,02 08 -72.058055,02 07 -77.200277,02 09 -67.626173,",
    "02 11 -79.395057,02 00 -55.839876,02 10 -55.839876,01 02 -79.395057,01 01 44.682831,",
    "01 04 -77.52604,01 03 -77.263613,01 06 -73.672802,01 05 -81.769004,01 08 -64.014812,",
    "01 07 -79.154377,01 09 -74.287218,01 11 44.682831,01 00 -84.708256,01 10 -84.708256,",
    "04 02 -85.195036,04 01 -77.52604,04 04 38.199574,04 03 7.25,04 06 -62.660097,",
    "04 05 -62.947218,04 08 -55.889696,04 07 -61.170785,04 09 -65.18,04 11 -77.52604,",
    "04 00 -61.918559,04 10 -61.918559,03 02 -67.241665,03 01 -77.263613,",
    "03 04 -54.118544,03 03 38.567004,03 06 -67.628919,03 05 -63.166577,03 08 -65.633041,",
    "03 07 -71.195575,03 09 -62.869436,03 11 -77.263613,03 00 -74.077315,",
    "03 10 -74.077315,06 02 -55.499003,06 01 -73.672802,06 04 -62.660097,",
    "06 03 -67.628919,06 06 36.000605,06 05 -65.844702,06 08 -71.863614,06 07 -72.653869,",
    "06 09 -81.540942,06 11 -73.672802,06 00 -70.143751,06 10 -70.143751,",
    "05 02 -64.172219,05 01 -81.769004,05 04 -62.947218,05 03 -63.166577,",
    "05 06 -65.844702,05 05 -1,05 08 -66.235567,05 07 -67.864811,05 09 -72.740369,",
    "05 11 -81.769004,05 00 -57.966668,05 10 -57.966668,08 02 -72.058055,",
    "08 01 -64.014812,08 04 -55.889696,08 03 -65.633041,08 06 -71.863614,",
    "08 05 -66.235567,08 08 37.631931,08 07 -72.296907,08 09 -62.224165,08 11 -64.014812,",
    "08 00 -60.744576,08 10 -60.744576,07 02 -77.200277,07 01 -79.154377,",
    "07 04 -61.170785,07 03 -71.195575,07 06 -72.653869,07 05 -67.864811,",
    "07 08 -72.296907,07 07 45.129059,07 09 -67.479113,07 11 -79.154377,07 00 -71.443079,",
    "07 10 -71.443079,09 02 -67.626173,09 01 -74.287218,09 04 -65.18,09 03 -62.869436,",
    "09 06 -81.540942,09 05 -72.740369,09 08 -62.224165,09 07 -67.479113,09 09 38.635171,",
    "09 11 -74.287218,09 00 -66.830535,09 10 -66.830535,11 02 -79.395057,11 01 44.682831,",
    "11 04 -77.52604,11 03 -77.263613,11 06 -73.672802,11 05 -81.769004,11 08 -64.014812,",
    "11 07 -79.154377,11 09 -74.287218,11 11 44.682831,11 00 -84.708256,11 10 -84.708256,",
    "00 02 -55.839876,00 01 -84.708256,00 04 -61.918559,00 03 -74.077315,",
    "00 06 -70.143751,00 05 -57.966668,00 08 -60.744576,00 07 -71.443079,",
    "00 09 -66.830535,00 11 -84.708256,00 00 35.229466,00 10 35.229466,10 02 -55.839876,",
    "10 01 -84.708256,10 04 -61.918559,10 03 -74.077315,10 06 -70.143751,",
    "10 05 -57.966668,10 08 -60.744576,10 07 -71.443079,10 09 -66.830535,",
    "10 11 -84.708256,10 00 35.229466,10 10 35.229466",
];

#[test]
fn chain3_rows() {
    let rows: Vec<Vec<Value>> = CHAIN3
        .concat()
        .split(',')
        .map(|r| {
            let mut parts = r.split(' ');
            let mut next = || parts.next().expect("three cells");
            let (a, b, lod) = (next(), next(), next());
            row(&format!("P{a}"), &format!("P{b}"), lod)
        })
        .collect();
    assert_eq!(rows.len(), 144);
    let out = cluster(&rows, 0.0).expect("clusters");
    assert_eq!(ids(&out), [0, 2, 5, 6, 7, 8, 9]);
    let zero: Vec<_> = printed(&out)
        .into_iter()
        .filter(|r| r.0 == 0)
        .map(|r| (r.1, r.2))
        .collect();
    assert_eq!(zero.len(), 9);
    assert!(out.iter().any(|r| r.cluster == 0
        && r.size == 3
        && r.cells[LEFT] == Value::Str("P02".into())
        && r.cells[RIGHT] == Value::Str("P04".into())
        && r.cells[LOD].picard_text() == "-85.195036"));
    // P05's own row at -1 makes no node: P05 is in no cluster.
    assert!(
        !out.iter()
            .any(|r| r.cells[LEFT] == Value::Str("P05".into()))
    );
    let sizes: Vec<(i32, i32)> = out.iter().map(|r| (r.cluster, r.size)).collect();
    assert!(sizes.contains(&(2, 2)) && sizes.contains(&(9, 2)) && sizes.contains(&(5, 1)));
}

/// Picard's output of `cluster_ties.txt`: the copied row and the two
/// spellings of 2.000001 printed once, the row at the threshold and the
/// NaN row out, infinities kept.
#[test]
fn ties_collapse() {
    let out = cluster(&fixture("cluster_ties.txt"), 0.0).expect("clusters");
    assert_eq!(
        printed(&out),
        [
            p(0, "A", "A", "3"),
            p(1, "C", "C", "?"),
            p(2, "D", "E", "1"),
            p(2, "F", "F", "0"),
            p(2, "E", "F", "100"),
            p(2, "D", "D", "-?"),
            p(5, "G", "G", "2.000001"),
        ]
    );
}

/// Empty group values are one null node (probe `names`).
#[test]
fn names_null_node() {
    let out = cluster(&fixture("cluster_names.txt"), 0.0).expect("clusters");
    assert_eq!(
        printed(&out),
        [
            p(0, "\u{c4}", "\u{c4}", "2"),
            p(1, "", "x", "5"),
            p(1, "x", "x", "-1"),
            p(1, "", "", "4"),
        ]
    );
    assert!(out[1].cells[LEFT] == Value::Null && out[1].size == 2);
}

#[test]
fn self_row_cluster_of_one() {
    let out = cluster(&[row("A", "A", "1"), row("B", "B", "-1")], 0.0).expect("clusters");
    assert_eq!(printed(&out), [p(0, "A", "A", "1")]);
    assert_eq!(out[0].size, 1);
}

#[test]
fn nan_threshold_empty() {
    let threshold = crate::java::parse_double("NaN").expect("NaN");
    let out = cluster(&fixture("cluster_wrap5.txt"), threshold).expect("clusters");
    assert!(out.is_empty());
    let mut text = Vec::new();
    let file = MetricsOutput::from_rows(&out, None);
    file.write(file.headers("ClusterCrosscheckMetrics"), &mut text)
        .expect("written");
    let text = String::from_utf8(text).expect("text");
    assert!(text.ends_with("\n\n\n"), "{text:?}");
    assert!(!text.contains("METRICS CLASS"));
}

#[test]
fn infinity_passes() {
    let threshold = crate::java::parse_double("-Infinity").expect("-Infinity");
    let out = cluster(
        &[row("A", "B", "-1000"), row("C", "C", "Infinity")],
        threshold,
    )
    .expect("clusters");
    assert_eq!(out.len(), 2);
    let out = cluster(&[row("A", "B", "-Infinity")], threshold).expect("clusters");
    assert!(out.is_empty(), "-Infinity is not above -Infinity");
}

/// A `ClusteredCrosscheckMetric` input is read as its 19 inherited fields;
/// its `CLUSTER` and `CLUSTER_SIZE` are computed again.
#[test]
fn clustered_input_copies() {
    let out = cluster(&fixture("cluster_clustered_in.txt"), 0.0).expect("clusters");
    assert_eq!(
        printed(&out),
        [
            p(0, "P00", "P00", "30"),
            p(0, "P00", "P01", "4.5"),
            p(2, "P03", "P03", "28")
        ]
    );
    assert_eq!(out[0].size, 2);
    assert_eq!(out[2].size, 1);
}

/// `MetricBase.hashCode` over the 21 fields as written: null cells add 0,
/// an infinite LOD hashes as `?`.
#[test]
fn metric_hash_formats_cells() {
    let mut cells = row("A", "B", "1.0000000");
    cells[8] = Value::Int(3);
    let r = Clustered {
        cluster: 2,
        size: 7,
        cells,
    };
    let fields = [
        "2",
        "7",
        "A",
        "B",
        "INCONCLUSIVE",
        "SAMPLE",
        "1",
        "",
        "",
        "",
        "3",
    ];
    let mut expected = 0i32;
    for f in fields.iter().chain(std::iter::repeat_n(&"", 10)) {
        expected = expected.wrapping_mul(31).wrapping_add(string_hash_code(f));
    }
    assert_eq!(metric_hash(&r), expected);
    let infinite = Clustered {
        cells: row("A", "B", "Infinity"),
        ..r.clone()
    };
    let question = Clustered {
        cells: {
            let mut c = row("A", "B", "1");
            c[LOD] = Value::Float(f64::NAN);
            c
        },
        ..r
    };
    assert_eq!(metric_hash(&infinite), metric_hash(&question));
    let class = crate::picard_classes::metric_class(
        match crate::picard_classes::load_class(CLUSTERED_CLASS) {
            crate::picard_classes::Lookup::Found(found) => found,
            _ => panic!("class"),
        },
    )
    .expect("fields");
    let names: Vec<&str> = class.fields.iter().map(|f| f.name).collect();
    assert_eq!(names, Clustered::COLUMNS);
}

/// Nine group values with one `String.hashCode` past 64 slots fill a bin
/// that Java turns into a tree.
#[test]
fn tree_bin_refused() {
    // "Aa" and "BB" share a hash; their concatenations of 8 share one too.
    let words: Vec<String> = (0..300u32)
        .map(|n| {
            (0..9)
                .map(|bit| if n >> bit & 1 == 1 { "Aa" } else { "BB" })
                .collect()
        })
        .collect();
    let mut rows: Vec<Vec<Value>> = (0..80)
        .map(|i| row(&format!("u{i}"), &format!("u{i}"), "1"))
        .collect();
    rows.extend(words.iter().map(|w| row(w, w, "1")));
    let error = cluster(&rows, 0.0).expect_err("a tree bin");
    assert!(error.to_string().contains("HashMap bin"), "{error}");
}

#[test]
fn null_lod_and_other_class_sentences() {
    let path = format!(
        "{}/../../tests/data/fingerprint/cluster_null_lod.txt",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).expect("fixture");
    let error = crosscheck_rows("in.txt", &text).expect_err("a null LOD");
    assert_eq!(
        error.to_string(),
        "Row 3 of in.txt has no LOD_SCORE: Picard 3.5.0 fails with a NullPointerException"
    );
    let path = format!(
        "{}/../../tests/data/fingerprint/cluster_other_class.txt",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).expect("fixture");
    assert_eq!(
        crosscheck_rows("in.txt", &text)
            .expect_err("a class cast")
            .to_string(),
        "in.txt holds picard.analysis.InsertSizeMetrics rows, not \
         picard.fingerprint.CrosscheckMetric: Picard 3.5.0 fails with a ClassCastException"
    );
    let path = path.replace("other_class", "other_empty");
    let text = std::fs::read_to_string(&path).expect("fixture");
    assert!(
        crosscheck_rows("in.txt", &text)
            .expect("no rows")
            .is_empty()
    );
}

/// 2,000 groups of one sample, a chain of 2,000 groups and a hub linked to
/// each of them: neighbour, root and cluster id lookups are each constant
/// time. Measured at 95 ms in a debug build; the bound is 10
/// times that.
#[test]
fn many_groups_cluster_in_linear_time() {
    const N: usize = 2_000;
    let mut rows: Vec<Vec<Value>> = Vec::new();
    for i in 0..N {
        rows.push(row(&format!("G{i}"), &format!("G{i}"), "10"));
    }
    for i in 0..N - 1 {
        rows.push(row(&format!("C{i}"), &format!("C{}", i + 1), "10"));
    }
    for i in 0..N {
        rows.push(row("HUB", &format!("C{i}"), "10"));
    }
    let started = std::time::Instant::now();
    let out = cluster(&rows, 0.0).unwrap();
    let elapsed = started.elapsed();
    assert_eq!(out.len(), N + (N - 1) + N);
    let clusters: std::collections::HashSet<i32> = out.iter().map(|r| r.cluster).collect();
    assert_eq!(clusters.len(), N + 1);
    assert_eq!(
        out.iter().map(|r| r.size).max(),
        Some(i32::try_from(N + 1).unwrap())
    );
    assert!(
        elapsed < std::time::Duration::from_millis(1_000),
        "{elapsed:?}"
    );
}
