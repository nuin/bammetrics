//! Picard 3.5.0 `ClusterCrosscheckMetrics`: the rows of a
//! `CrosscheckFingerprints` metrics file grouped into clusters of group
//! values that match.
//!
//! Every row whose `LOD_SCORE` is above `LOD_THRESHOLD` links its two group
//! values (`GraphUtils.Graph`: nodes in first-seen order, left before
//! right); the clusters are the connected components by Picard's
//! union-find (`cluster[find(j)] = find(i)` for each neighbour `j` of node
//! `i`), and `CLUSTER` is the root's node index, never renumbered. Every
//! input row whose two group values lie in one cluster is written, above
//! the threshold or not, with `CLUSTER` and `CLUSTER_SIZE`.
//!
//! The order is Java's: clusters in the order of three `HashMap`s (the
//! group values by `String.hashCode` in node order, `groupingBy` of the
//! cluster ids with `computeIfAbsent`, then `toMap`), and the rows of a
//! cluster in the order of a `HashSet` by `MetricBase.hashCode` (each of
//! the 21 fields formatted as written, `31 * h + hash`), where rows that
//! print alike collapse to the first. A tree bin in any of these is
//! refused (docs/07 D445).
//!
//! The input is read as htsjdk's `MetricsFile.read` reads it, with its
//! messages ([`crate::compare_metrics`]'s reader). Two failures of Picard's
//! own code get sentences: a row with no `LOD_SCORE` (Picard's
//! `NullPointerException`) and rows of another class (its
//! `ClassCastException`); another class with no row writes the empty file,
//! as Picard does. Without `OUTPUT` Picard clusters and then fails with a
//! `NullPointerException`: bammetrics refuses it before the read.

use std::collections::{HashMap, HashSet};

use crate::check_fingerprint::assert_readable;
use crate::compare_metrics::reader::read_doc;
use crate::compare_metrics::{JavaFile, check_writable, read_text};
use crate::crosscheck_fingerprints::{self, tree_bin};
use crate::error::{Error, Result};
use crate::java::{compute_if_absent_order, hash_map_order_checked, string_hash_code};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::registry::{Invocation, Opt, Tool};

/// The class Picard reads.
const CROSSCHECK_CLASS: &str = "picard.fingerprint.CrosscheckMetric";
/// The class Picard writes, a subclass of [`CROSSCHECK_CLASS`].
const CLUSTERED_CLASS: &str = "picard.fingerprint.ClusteredCrosscheckMetric";

/// The `CrosscheckMetric` columns, in its `getFields` order.
const FIELDS: &[&str] = <crosscheck_fingerprints::Row as MetricRow>::COLUMNS;
/// `LOD_SCORE` in [`FIELDS`].
const LOD: usize = 4;
const LEFT: usize = 0;
const RIGHT: usize = 1;

pub const TOOL: Tool = Tool {
    name: "ClusterCrosscheckMetrics",
    summary: "the rows of a CrosscheckFingerprints metrics file whose two groups fall in one \
              cluster, the clusters the connected groups of the pairs with LOD_SCORE above \
              LOD_THRESHOLD: one ClusteredCrosscheckMetric row per such input row, with CLUSTER \
              (the cluster's id) and CLUSTER_SIZE (its groups).",
    options: &[
        crate::registry::STRINGENCY_NO_RECORDS,
        Opt::path(
            &["INPUT", "I"],
            "The CrosscheckFingerprints metrics file to cluster.",
        )
        .required(),
        Opt::output(&["OUTPUT", "O"])
            .with_help("The ClusteredCrosscheckMetric file; required (Picard fails without it)."),
        Opt::float(
            &["LOD_THRESHOLD", "LOD"],
            "Pairs with LOD_SCORE above this link their groups into one cluster (default 0.0).",
        ),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        crate::registry::REFERENCE_NOT_DECODED,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// One `ClusteredCrosscheckMetric` row.
#[derive(Clone, Debug, PartialEq)]
pub struct Clustered {
    pub cluster: i32,
    pub size: i32,
    /// The 19 `CrosscheckMetric` fields of the input row, in [`FIELDS`]
    /// order, typed as read.
    pub cells: Vec<Value>,
}

impl Clustered {
    /// Every field as `FormatUtil.format` writes it, `None` for a null.
    fn formatted(&self) -> Vec<Option<String>> {
        [
            Value::Int(self.cluster.into()),
            Value::Int(self.size.into()),
        ]
        .iter()
        .chain(&self.cells)
        .map(|value| match value {
            Value::Null => None,
            other => Some(other.picard_text()),
        })
        .collect()
    }
}

impl MetricRow for Clustered {
    const CLASS: &'static str = CLUSTERED_CLASS;
    const COLUMNS: &'static [&'static str] = &[
        "CLUSTER",
        "CLUSTER_SIZE",
        "LEFT_GROUP_VALUE",
        "RIGHT_GROUP_VALUE",
        "RESULT",
        "DATA_TYPE",
        "LOD_SCORE",
        "LOD_SCORE_TUMOR_NORMAL",
        "LOD_SCORE_NORMAL_TUMOR",
        "LEFT_RUN_BARCODE",
        "LEFT_LANE",
        "LEFT_MOLECULAR_BARCODE_SEQUENCE",
        "LEFT_LIBRARY",
        "LEFT_SAMPLE",
        "LEFT_FILE",
        "RIGHT_RUN_BARCODE",
        "RIGHT_LANE",
        "RIGHT_MOLECULAR_BARCODE_SEQUENCE",
        "RIGHT_LIBRARY",
        "RIGHT_SAMPLE",
        "RIGHT_FILE",
    ];

    fn values(&self) -> Vec<Value> {
        let mut values = vec![
            Value::Int(self.cluster.into()),
            Value::Int(self.size.into()),
        ];
        values.extend(self.cells.iter().cloned());
        values
    }
}

/// `MetricBase.hashCode`: each field formatted as written (a null as no
/// text), `31 * h + String.hashCode`, in `getFields` order.
pub fn metric_hash(row: &Clustered) -> i32 {
    row.formatted().iter().fold(0i32, |h, cell| {
        h.wrapping_mul(31)
            .wrapping_add(cell.as_deref().map_or(0, string_hash_code))
    })
}

/// A group value: a string, or null for an empty cell.
fn group(value: &Value) -> Option<String> {
    match value {
        Value::Null => None,
        other => Some(other.picard_text()),
    }
}

/// `String.hashCode`, 0 for null.
fn group_hash(value: &Option<String>) -> i32 {
    value.as_deref().map_or(0, string_hash_code)
}

/// `GraphUtils.Graph`: nodes in first-seen order, neighbour lists without
/// repeats.
#[derive(Default)]
struct Graph {
    index: HashMap<Option<String>, usize>,
    nodes: Vec<Option<String>>,
    neighbours: Vec<Vec<usize>>,
    /// Each node's neighbours as a set, beside the ordered list.
    neighbour_sets: Vec<HashSet<usize>>,
}

impl Graph {
    fn add_node(&mut self, value: &Option<String>) -> usize {
        if let Some(&at) = self.index.get(value) {
            return at;
        }
        self.nodes.push(value.clone());
        self.neighbours.push(Vec::new());
        self.neighbour_sets.push(HashSet::new());
        self.index.insert(value.clone(), self.nodes.len() - 1);
        self.nodes.len() - 1
    }

    fn add_neighbour(&mut self, from: usize, to: usize) {
        if self.neighbour_sets[from].insert(to) {
            self.neighbours[from].push(to);
        }
    }

    /// `addEdge`: both nodes, then each the other's neighbour.
    fn add_edge(&mut self, left: &Option<String>, right: &Option<String>) {
        let a = self.add_node(left);
        let b = self.add_node(right);
        self.add_neighbour(a, b);
        self.add_neighbour(b, a);
    }
}

/// The root of `node` in `parent`, each node on the way then pointed at
/// the root. The root is the one Picard's `find` gives: only paths shorten.
fn find(parent: &mut [usize], node: usize) -> usize {
    let mut root = node;
    while parent[root] != root {
        root = parent[root];
    }
    let mut at = node;
    while parent[at] != root {
        let next = parent[at];
        parent[at] = root;
        at = next;
    }
    root
}

/// `clusterMetrics`: `rows` hold the 19 `CrosscheckMetric` fields each.
/// A row without `LOD_SCORE` fails, as Picard's filter does.
pub fn cluster(rows: &[Vec<Value>], threshold: f64) -> Result<Vec<Clustered>> {
    let mut graph = Graph::default();
    let mut row_groups = Vec::with_capacity(rows.len());
    for (n, row) in rows.iter().enumerate() {
        let lod = match &row[LOD] {
            Value::Null => {
                return Err(Error::Metric(format!(
                    "row {} has no LOD_SCORE: Picard 3.5.0 fails with a NullPointerException",
                    n + 1
                )));
            }
            value => value.as_float().unwrap_or(f64::NAN),
        };
        let (left, right) = (group(&row[LEFT]), group(&row[RIGHT]));
        if lod > threshold {
            graph.add_edge(&left, &right);
        }
        row_groups.push((left, right));
    }
    let Graph {
        index,
        nodes,
        neighbours,
        ..
    } = graph;
    let count = nodes.len();
    let mut parent: Vec<usize> = (0..count).collect();
    for (i, list) in neighbours.iter().enumerate() {
        for &j in list {
            let (r1, r2) = (find(&mut parent, j), find(&mut parent, i));
            if r1 != r2 {
                parent[r1] = r2;
            }
        }
    }
    let root: Vec<usize> = (0..count).map(|i| find(&mut parent, i)).collect();
    let mut size = vec![0i32; count];
    for &r in &root {
        size[r] += 1;
    }
    // Map 1: `toMap` over the nodes, keyed by group value.
    let node_hashes: Vec<i32> = nodes.iter().map(group_hash).collect();
    let m1 = hash_map_order_checked(&node_hashes).ok_or_else(|| tree_bin("group values"))?;
    // Map 2: `groupingBy` the cluster id, a new id first in its bin.
    let mut ids: Vec<usize> = Vec::new();
    let mut seen_ids: HashSet<usize> = HashSet::new();
    for &node in &m1 {
        if seen_ids.insert(root[node]) {
            ids.push(root[node]);
        }
    }
    let id_hashes = |list: &[usize]| -> Vec<i32> {
        list.iter()
            .map(|&id| i32::try_from(id).unwrap_or(i32::MAX))
            .collect()
    };
    let m2 = compute_if_absent_order(&id_hashes(&ids)).ok_or_else(|| tree_bin("clusters"))?;
    let ids: Vec<usize> = m2.into_iter().map(|i| ids[i]).collect();
    // Map 3: `toMap` over map 2's entries.
    let m3 = hash_map_order_checked(&id_hashes(&ids)).ok_or_else(|| tree_bin("clusters"))?;
    // The rows of each cluster in input order: both groups in its set.
    let mut members: HashMap<usize, Vec<usize>> = HashMap::new();
    for (n, (left, right)) in row_groups.iter().enumerate() {
        let (Some(&a), Some(&b)) = (index.get(left), index.get(right)) else {
            continue;
        };
        if root[a] == root[b] {
            members.entry(root[a]).or_default().push(n);
        }
    }
    let mut out = Vec::new();
    for i in m3 {
        let id = ids[i];
        let mut kept: Vec<Clustered> = Vec::new();
        let mut seen: HashSet<Vec<Option<String>>> = HashSet::new();
        for &n in members.get(&id).map_or(&[][..], Vec::as_slice) {
            let row = Clustered {
                cluster: i32::try_from(id).unwrap_or(i32::MAX),
                size: size[id],
                cells: rows[n].clone(),
            };
            // `HashSet.add`: a row equal to one held is dropped.
            if seen.insert(row.formatted()) {
                kept.push(row);
            }
        }
        let hashes: Vec<i32> = kept.iter().map(metric_hash).collect();
        let order =
            hash_map_order_checked(&hashes).ok_or_else(|| tree_bin("rows of one cluster"))?;
        let mut slots: Vec<Option<Clustered>> = kept.into_iter().map(Some).collect();
        out.extend(order.into_iter().filter_map(|k| slots[k].take()));
    }
    Ok(out)
}

/// The 19 `CrosscheckMetric` fields of each row of a file read as
/// `class`, or why Picard fails on it.
fn crosscheck_rows(input: &str, text: &str) -> Result<Vec<Vec<Value>>> {
    let doc = read_doc(text).map_err(Error::Metric)?;
    let Some(class) = doc.class else {
        return Ok(Vec::new());
    };
    if doc.rows.is_empty() {
        return Ok(Vec::new());
    }
    if class.name != CROSSCHECK_CLASS && class.name != CLUSTERED_CLASS {
        return Err(Error::Metric(format!(
            "{input} holds {} rows, not {CROSSCHECK_CLASS}: Picard 3.5.0 fails with a \
             ClassCastException",
            class.name
        )));
    }
    let slots: Vec<usize> = FIELDS
        .iter()
        .map(|name| class.field(name).expect("a CrosscheckMetric field"))
        .collect();
    let rows: Vec<Vec<Value>> = doc
        .rows
        .iter()
        .map(|row| slots.iter().map(|&s| row[s].value()).collect())
        .collect();
    if let Some(n) = rows.iter().position(|row| row[LOD] == Value::Null) {
        return Err(Error::Metric(format!(
            "Row {} of {input} has no LOD_SCORE: Picard 3.5.0 fails with a NullPointerException",
            n + 1
        )));
    }
    Ok(rows)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let input = inv.get("INPUT").unwrap_or_default().to_owned();
    let threshold = match inv.get("LOD_THRESHOLD") {
        None => 0.0,
        Some(text) => crate::java::parse_double(text).map_err(|_| {
            Error::Usage(format!(
                "ERROR: Problem constructing Double from the string '{text}'."
            ))
        })?,
    };
    assert_readable(std::path::Path::new(&input))?;
    // `OUTPUT=null` clears the option, as leaving it out does.
    let Some(output) = inv.output.as_ref().filter(|p| p.as_os_str() != "null") else {
        return Err(Error::Usage(
            "ClusterCrosscheckMetrics needs OUTPUT: Picard 3.5.0 reads and clusters, then \
             fails with a NullPointerException"
                .to_owned(),
        ));
    };
    check_writable(&output.to_string_lossy())?;
    let text = read_text(&JavaFile::new(&input))?;
    let rows = crosscheck_rows(&input, &text)?;
    let clustered = cluster(&rows, threshold)?;
    Ok(ToolOutput::file(MetricsOutput::from_rows(&clustered, None)))
}

#[cfg(test)]
mod tests;
