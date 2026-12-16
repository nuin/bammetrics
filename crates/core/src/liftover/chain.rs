//! `Chain.loadChains`, `Chain.validate`, `Chain.equals` and
//! `Chain.hashCode` of htsjdk 5.0.0, and the `OverlapDetector<Chain>` the
//! chains are kept in.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use super::order;
use crate::error::{Error, Result};
use crate::interval_ops::Interval;
use crate::interval_ops::ops::OverlapTree;
use crate::java;
use crate::text_input::{LineReader, split_java_space};

/// The longest line a chain file may hold.
pub const MAX_LINE_BYTES: usize = 64 << 20;

/// `Chain.ContinuousBlock`: `size` bases from `from_start` (0-based) map to
/// `to_start` on the chain's target strand.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Block {
    pub from_start: i32,
    pub to_start: i32,
    pub size: i32,
}

impl Block {
    /// `getFromEnd`, in `int` arithmetic.
    pub fn from_end(&self) -> i32 {
        self.from_start.wrapping_add(self.size)
    }

    /// `getToEnd`, in `int` arithmetic.
    pub fn to_end(&self) -> i32 {
        self.to_start.wrapping_add(self.size)
    }

    /// `ContinuousBlock.hashCode`.
    fn java_hash(&self) -> i32 {
        self.from_start
            .wrapping_mul(31)
            .wrapping_add(self.to_start)
            .wrapping_mul(31)
            .wrapping_add(self.size)
    }
}

/// One chain of the file: its header fields (the from strand, field 5,
/// is not kept: htsjdk ignores it) and its blocks.
#[derive(Clone, Debug)]
pub struct Chain {
    pub score: f64,
    pub from_name: String,
    pub from_size: i32,
    pub from_start: i32,
    pub from_end: i32,
    pub to_name: String,
    pub to_size: i32,
    pub to_negative: bool,
    pub to_start: i32,
    pub to_end: i32,
    pub id: i32,
    blocks: Vec<Block>,
    /// Every block size at least 0 and the block ends in order, so the
    /// blocks that can meet a query start at a binary-searched index.
    ordered: bool,
}

impl Chain {
    pub fn blocks(&self) -> &[Block] {
        &self.blocks
    }

    /// The blocks may be binary searched by their ends.
    pub fn ordered(&self) -> bool {
        self.ordered
    }

    /// The chain's from-interval, 1-based and closed: `chain.interval`.
    pub fn from_interval(&self) -> (i32, i32) {
        (self.from_start.wrapping_add(1), self.from_end)
    }

    /// `Chain.hashCode`.
    pub fn java_hash(&self) -> i32 {
        let bits = if self.score != 0.0 {
            java_double_bits(self.score)
        } else {
            0
        };
        let (start, end) = self.from_interval();
        let interval = java::string_hash_code(&self.from_name)
            .wrapping_mul(31)
            .wrapping_add(start)
            .wrapping_mul(31)
            .wrapping_add(end);
        let blocks = self
            .blocks
            .iter()
            .fold(1i32, |h, b| h.wrapping_mul(31).wrapping_add(b.java_hash()));
        [
            interval,
            java::string_hash_code(&self.from_name),
            self.from_size,
            self.from_start,
            self.from_end,
            java::string_hash_code(&self.to_name),
            self.to_size,
            i32::from(self.to_negative),
            self.to_start,
            self.to_end,
            self.id,
            blocks,
        ]
        .into_iter()
        .fold((bits ^ (bits >> 32)) as i32, |h, v| {
            h.wrapping_mul(31).wrapping_add(v)
        })
    }

    /// `Chain.equals`: every field (the score by `Double.compare`) and the
    /// block list.
    pub fn java_eq(&self, other: &Chain) -> bool {
        self.from_end == other.from_end
            && self.from_start == other.from_start
            && self.from_size == other.from_size
            && self.id == other.id
            && java_double_bits(self.score) == java_double_bits(other.score)
            && self.to_end == other.to_end
            && self.to_start == other.to_start
            && self.to_negative == other.to_negative
            && self.to_size == other.to_size
            && self.blocks == other.blocks
            && self.from_name == other.from_name
            && self.to_name == other.to_name
    }

    /// `Chain.validate`, in its order and with its messages.
    fn validate(&self) -> std::result::Result<(), String> {
        let id = self.id;
        let positive = |name: &str, value: i32| {
            if value <= 0 {
                Err(format!("{name} is not positive: {value} for chain {id}"))
            } else {
                Ok(())
            }
        };
        let non_negative = |name: &str, value: i32| {
            if value < 0 {
                Err(format!("{name} is negative: {value} for chain {id}"))
            } else {
                Ok(())
            }
        };
        positive("fromSequenceSize", self.from_size)?;
        non_negative("fromChainStart", self.from_start)?;
        non_negative("fromChainEnd", self.from_end)?;
        positive("toSequenceSize", self.to_size)?;
        non_negative("toChainStart", self.to_start)?;
        non_negative("toChainEnd", self.to_end)?;
        let from_length = self.from_end.wrapping_sub(self.from_start);
        positive("from length", from_length)?;
        let to_length = self.to_end.wrapping_sub(self.to_start);
        positive("to length", to_length)?;
        if from_length > self.from_size {
            return Err(format!(
                "From chain length ({from_length}) < from sequence length ({}) for chain {id}",
                self.from_size
            ));
        }
        if to_length > self.to_size {
            return Err(format!(
                "To chain length ({to_length}) < to sequence length ({}) for chain {id}",
                self.to_size
            ));
        }
        if self.from_name.is_empty() {
            return Err(format!("Chain {id}has empty from sequence name."));
        }
        if self.to_name.is_empty() {
            return Err(format!("Chain {id}has empty to sequence name."));
        }
        let (Some(first), Some(last)) = (self.blocks.first(), self.blocks.last()) else {
            return Err(format!("Chain {id} has empty block list."));
        };
        if first.from_start != self.from_start {
            return Err(format!(
                "First block from start != chain from start for chain {id}"
            ));
        }
        if first.to_start != self.to_start {
            return Err(format!(
                "First block to start != chain to start for chain {id}"
            ));
        }
        if last.from_end() != self.from_end {
            return Err(format!(
                "Last block from end != chain from end for chain {id}"
            ));
        }
        if last.to_end() != self.to_end {
            return Err(format!("Last block to end < chain to end for chain {id}"));
        }
        for (i, pair) in self.blocks.windows(2).enumerate() {
            if pair[1].from_start < pair[0].from_end() {
                return Err(format!(
                    "Continuous block {} from starts before previous block ends for chain {id}",
                    i + 1
                ));
            }
            if pair[1].to_start < pair[0].to_end() {
                return Err(format!(
                    "Continuous block {} to starts before previous block ends for chain {id}",
                    i + 1
                ));
            }
        }
        Ok(())
    }
}

/// `Double.doubleToLongBits`: every NaN as the canonical one.
fn java_double_bits(value: f64) -> u64 {
    if value.is_nan() {
        0x7ff8_0000_0000_0000
    } else {
        value.to_bits()
    }
}

/// One node of htsjdk's interval tree: the chains whose from-intervals
/// are equal, deduplicated by `Chain.equals`, in `HashSet` order.
#[derive(Debug)]
struct Node {
    contig: usize,
    start: i32,
    end: i32,
    chains: Vec<usize>,
}

/// The chains of a file, as `OverlapDetector<Chain>` holds them.
pub struct ChainSet {
    /// Every chain read, in file order (an equal chain read again is kept
    /// here but in no node).
    chains: Vec<Chain>,
    /// From-contig names in the order they were first read.
    names: Vec<String>,
    contigs: HashMap<String, usize>,
    /// Nodes in `(contig, start, end)` order.
    nodes: Vec<Node>,
    tree: OverlapTree,
}

impl ChainSet {
    /// `Chain.loadChains(file)`: gunzipped when the file name ends `.gz`,
    /// `.gzip` or `.bfq` (`IOUtil.openFileForReading`); messages name the
    /// path as given.
    pub fn read(path: &Path) -> Result<ChainSet> {
        let file = File::open(path).map_err(|source| Error::Input {
            path: path.to_path_buf(),
            source,
        })?;
        let source = path.display().to_string();
        if has_gzip_extension(path) {
            let reader = crate::gzip::GzipReader::new(BufReader::new(file));
            Self::parse_from(BufReader::new(reader), &source, path)
        } else {
            Self::parse_from(BufReader::new(file), &source, path)
        }
    }

    /// The chains of `reader`; `source` is the name messages give.
    pub fn parse(reader: impl BufRead, source: &str) -> Result<ChainSet> {
        Self::parse_from(reader, source, Path::new(source))
    }

    fn parse_from(reader: impl BufRead, source: &str, path: &Path) -> Result<ChainSet> {
        let mut lines = LineReader::new(reader, MAX_LINE_BYTES);
        let mut chains = Vec::new();
        while let Some(chain) = load_chain(&mut lines, source, path)? {
            chains.push(chain);
        }
        Ok(Self::index(chains))
    }

    /// The chains as `addLhs` files them.
    fn index(chains: Vec<Chain>) -> ChainSet {
        let mut names: Vec<String> = Vec::new();
        let mut contigs: HashMap<String, usize> = HashMap::new();
        let mut keyed: BTreeMap<(usize, i32, i32), Vec<usize>> = BTreeMap::new();
        for (i, chain) in chains.iter().enumerate() {
            let contig = *contigs.entry(chain.from_name.clone()).or_insert_with(|| {
                names.push(chain.from_name.clone());
                names.len() - 1
            });
            let (start, end) = chain.from_interval();
            if start > end {
                continue;
            }
            let node = keyed.entry((contig, start, end)).or_default();
            if !node.iter().any(|&j| chains[j].java_eq(chain)) {
                node.push(i);
            }
        }
        let nodes: Vec<Node> = keyed
            .into_iter()
            .map(|((contig, start, end), members)| {
                let hashes: Vec<i32> = members.iter().map(|&i| chains[i].java_hash()).collect();
                let chains = order::hash_set_order(&hashes)
                    .into_iter()
                    .map(|k| members[k])
                    .collect();
                Node {
                    contig,
                    start,
                    end,
                    chains,
                }
            })
            .collect();
        let intervals: Vec<Interval> = nodes
            .iter()
            .map(|n| Interval::new(n.contig, n.start, n.end))
            .collect();
        let tree = OverlapTree::new(&intervals, names.len());
        ChainSet {
            chains,
            names,
            contigs,
            nodes,
            tree,
        }
    }

    /// The distinct chains read (two equal chains count once).
    pub fn len(&self) -> usize {
        self.nodes.iter().map(|n| n.chains.len()).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// Chain `i` of [`Self::overlaps`] or [`Self::all`].
    pub fn chain(&self, i: usize) -> &Chain {
        &self.chains[i]
    }

    /// `getOverlaps(contig:start-end)`: the chains whose from-interval
    /// shares a base with the 1-based closed query, in the order of the
    /// `HashSet<Chain>` htsjdk returns.
    pub fn overlaps(&self, contig: &str, start: i32, end: i32) -> Vec<usize> {
        let Some(&index) = self.contigs.get(contig) else {
            return Vec::new();
        };
        let mut hits = Vec::new();
        self.tree.for_each_overlap(index, start, end, |node| {
            hits.extend_from_slice(&self.nodes[node].chains);
        });
        self.in_hash_set_order(hits)
    }

    /// `getAll()`: every distinct chain, walked from-contig by from-contig
    /// in `HashMap` order and node by node, gathered in a `HashSet`.
    pub fn all(&self) -> Vec<usize> {
        let names: Vec<&str> = self.names.iter().map(String::as_str).collect();
        let mut walked = Vec::new();
        for contig in java::hash_map_order(&names) {
            for node in self.nodes.iter().filter(|n| n.contig == contig) {
                walked.extend_from_slice(&node.chains);
            }
        }
        self.in_hash_set_order(walked)
    }

    fn in_hash_set_order(&self, inserted: Vec<usize>) -> Vec<usize> {
        let hashes: Vec<i32> = inserted
            .iter()
            .map(|&i| self.chains[i].java_hash())
            .collect();
        order::hash_set_order(&hashes)
            .into_iter()
            .map(|k| inserted[k])
            .collect()
    }

    /// `validateToSequences`: the first chain of [`Self::all`] whose
    /// target `has` lacks fails.
    pub fn validate_to_sequences(&self, has: impl Fn(&str) -> bool) -> Result<()> {
        for i in self.all() {
            let name = &self.chains[i].to_name;
            if !has(name) {
                return Err(Error::Metric(format!(
                    "Sequence {name} from chain file is not found in sequence dictionary."
                )));
            }
        }
        Ok(())
    }

    /// `getContigMap`: each from-contig with the target contigs of its
    /// chains.
    pub fn contig_map(&self) -> BTreeMap<&str, Vec<&str>> {
        let mut map: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
        for i in self.all() {
            let chain = &self.chains[i];
            let targets = map.entry(chain.from_name.as_str()).or_default();
            if !targets.contains(&chain.to_name.as_str()) {
                targets.push(chain.to_name.as_str());
            }
        }
        map
    }
}

/// `IOUtil.hasGzipFileExtension`: the file name ends `.gz`, `.gzip` or
/// `.bfq`.
fn has_gzip_extension(path: &Path) -> bool {
    path.file_name()
        .map(|name| name.to_string_lossy())
        .is_some_and(|name| [".gz", ".gzip", ".bfq"].iter().any(|e| name.ends_with(e)))
}

/// `throwChainFileParseException`.
fn parse_error(message: &str, source: &str, line: u64) -> Error {
    Error::Metric(format!("{message} in chain file {source} at line {line}"))
}

fn next_line(lines: &mut LineReader<impl BufRead>, path: &Path) -> Result<Option<String>> {
    lines.next_line().map_err(|source| Error::Input {
        path: path.to_path_buf(),
        source,
    })
}

/// `Integer.parseInt`, its failure the raw `NumberFormatException`.
fn block_int(text: &str) -> Result<i32> {
    java::parse_integer(text, 32)
        .map(|n| n as i32)
        .map_err(|message| Error::Metric(format!("java.lang.NumberFormatException: {message}")))
}

/// `Chain.loadChain`: the next chain, validated, or `None` at the end.
fn load_chain(
    lines: &mut LineReader<impl BufRead>,
    source: &str,
    path: &Path,
) -> Result<Option<Chain>> {
    let header = loop {
        match next_line(lines, path)? {
            None => return Ok(None),
            Some(line) if line.starts_with('#') => {}
            Some(line) => break line,
        }
    };
    let fields = split_java_space(&header);
    if fields.len() != 13 {
        return Err(parse_error(
            "chain line has wrong number of fields",
            source,
            lines.line_number(),
        ));
    }
    if fields[0] != "chain" {
        return Err(parse_error(
            "chain line does not start with 'chain'",
            source,
            lines.line_number(),
        ));
    }
    let int = |i: usize| java::parse_integer(fields[i], 32).map(|n| n as i32);
    let parsed = (|| -> std::result::Result<Chain, String> {
        Ok(Chain {
            score: java::parse_double(fields[1])?,
            from_name: fields[2].to_owned(),
            from_size: int(3)?,
            from_start: int(5)?,
            from_end: int(6)?,
            to_name: fields[7].to_owned(),
            to_size: int(8)?,
            to_negative: fields[9] == "-",
            to_start: int(10)?,
            to_end: int(11)?,
            id: int(12)?,
            blocks: Vec::new(),
            ordered: true,
        })
    })();
    let mut chain =
        parsed.map_err(|_| parse_error("Invalid field", source, lines.line_number()))?;
    let mut from = chain.from_start;
    let mut to = chain.to_start;
    let mut terminal = false;
    loop {
        let line = match next_line(lines, path)? {
            Some(line) if !line.is_empty() => line,
            _ => {
                if !terminal {
                    return Err(parse_error(
                        "Reached end of chain without seeing terminal block",
                        source,
                        lines.line_number(),
                    ));
                }
                break;
            }
        };
        if terminal {
            return Err(parse_error(
                "Terminal block seen before end of chain",
                source,
                lines.line_number(),
            ));
        }
        let fields = split_java_space(&line);
        match fields.len() {
            1 => terminal = true,
            3 => {}
            _ => {
                return Err(parse_error(
                    "Block line has unexpected number of fields",
                    source,
                    lines.line_number(),
                ));
            }
        }
        let size = block_int(fields[0])?;
        chain.blocks.push(Block {
            from_start: from,
            to_start: to,
            size,
        });
        if !terminal {
            from = from.wrapping_add(block_int(fields[1])?.wrapping_add(size));
            to = to.wrapping_add(block_int(fields[2])?.wrapping_add(size));
        }
    }
    chain.validate().map_err(Error::Metric)?;
    chain.ordered = chain
        .blocks
        .iter()
        .all(|b| b.size >= 0 && b.from_start.checked_add(b.size).is_some())
        && chain
            .blocks
            .windows(2)
            .all(|pair| pair[0].from_end() <= pair[1].from_end());
    Ok(Some(chain))
}
