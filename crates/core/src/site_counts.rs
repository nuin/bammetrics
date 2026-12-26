//! Shared common-SNP site sets, single-pass BAM/SAM/CRAM site pileup, and
//! portable `SiteCounts` sketches (`bammetrics.sketch/1`) for waves W43 and W44.
//!
//! Shipped site sets (`GRCh37`, `GRCh38`) contain `(CHROM, POS, REF, ALT, AF)`
//! only — no genotypes and no sample data (docs/07 D386, `docs/data_sources.md`).

use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};

use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::{bam, sam};

use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::pass::{self, Accumulator, Limits};
use crate::registry::Invocation;

/// Embedded GRCh37 common biallelic autosomal SNP site list.
pub const EMBEDDED_GRCH37: &str = include_str!("../data/sites_grch37.tsv");
/// Embedded GRCh38 common biallelic autosomal SNP site list.
pub const EMBEDDED_GRCH38: &str = include_str!("../data/sites_grch38.tsv");

/// Sketch format magic line.
pub const SKETCH_MAGIC: &str = "# bammetrics.sketch/1";
/// Maximum sites loaded from a site list or sketch file (hostile-input cap).
pub const MAX_SITES: usize = 500_000;
/// Default sequencing error rate used when computing site genotype likelihoods.
pub const DEFAULT_SEQ_ERROR: f64 = 0.005;

/// One common biallelic SNP site.
#[derive(Clone, Debug, PartialEq)]
pub struct Site {
    pub chrom: String,
    pub pos: i64,
    pub ref_base: u8,
    pub alt_base: u8,
    pub af: f64,
}

/// Counts observed at one site in a single sample.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub ref_count: u32,
    pub alt_count: u32,
    pub other_count: u32,
}

impl Counts {
    pub fn depth(self) -> u32 {
        self.ref_count + self.alt_count + self.other_count
    }

    pub fn ref_alt_depth(self) -> u32 {
        self.ref_count + self.alt_count
    }
}

/// Called hard genotype at a biallelic site.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HardGt {
    NoCall,
    HomRef,
    Het,
    HomAlt,
}

impl HardGt {
    pub fn code(self) -> i8 {
        match self {
            HardGt::NoCall => -1,
            HardGt::HomRef => 0,
            HardGt::Het => 1,
            HardGt::HomAlt => 2,
        }
    }

    pub fn from_code(code: i8) -> Option<Self> {
        match code {
            -1 => Some(HardGt::NoCall),
            0 => Some(HardGt::HomRef),
            1 => Some(HardGt::Het),
            2 => Some(HardGt::HomAlt),
            _ => None,
        }
    }
}

/// Calls a hard genotype via binomial log-likelihoods (`G in {0, 1, 2}`).
pub fn call_genotype(counts: Counts, min_depth: u32, error: f64) -> HardGt {
    if counts.ref_alt_depth() < min_depth {
        return HardGt::NoCall;
    }
    let r = f64::from(counts.ref_count);
    let a = f64::from(counts.alt_count);
    let e = error.clamp(1e-6, 0.25);
    let ll0 = r * (1.0 - e).ln() + a * e.ln();
    let ll1 = (r + a) * 0.5_f64.ln();
    let ll2 = r * e.ln() + a * (1.0 - e).ln();
    if ll0 >= ll1 && ll0 >= ll2 {
        HardGt::HomRef
    } else if ll1 >= ll0 && ll1 >= ll2 {
        HardGt::Het
    } else {
        HardGt::HomAlt
    }
}

/// One site plus observed counts and called genotype in a [`SiteSketch`].
#[derive(Clone, Debug)]
pub struct SketchEntry {
    pub site: Site,
    pub counts: Counts,
    pub gt: HardGt,
}

/// Portable single-sample `SiteCounts` sketch (`bammetrics.sketch/1`).
#[derive(Clone, Debug)]
pub struct SiteSketch {
    pub sample: String,
    pub build: String,
    pub entries: Vec<SketchEntry>,
}

impl SiteSketch {
    pub fn write_atomic(&self, path: &Path) -> Result<()> {
        let atomic = AtomicFile::new(path);
        let mut f = atomic.create().map_err(|source| Error::Output {
            path: path.to_path_buf(),
            source,
        })?;
        let out_err = |source| Error::Output {
            path: path.to_path_buf(),
            source,
        };
        writeln!(f, "{SKETCH_MAGIC}").map_err(out_err)?;
        writeln!(f, "# SAMPLE={}", self.sample).map_err(out_err)?;
        writeln!(f, "# BUILD={}", self.build).map_err(out_err)?;
        writeln!(f, "# SITES={}", self.entries.len()).map_err(out_err)?;
        writeln!(
            f,
            "CHROM\tPOS\tREF\tALT\tAF\tREF_COUNT\tALT_COUNT\tOTHER_COUNT\tGT"
        )
        .map_err(out_err)?;
        for e in &self.entries {
            writeln!(
                f,
                "{}\t{}\t{}\t{}\t{:.5}\t{}\t{}\t{}\t{}",
                e.site.chrom,
                e.site.pos,
                e.site.ref_base as char,
                e.site.alt_base as char,
                e.site.af,
                e.counts.ref_count,
                e.counts.alt_count,
                e.counts.other_count,
                e.gt.code(),
            )
            .map_err(out_err)?;
        }
        drop(f);
        atomic.commit().map_err(out_err)?;
        Ok(())
    }

    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path).map_err(|source| Error::Input {
            path: path.to_path_buf(),
            source,
        })?;
        let mut lines = text.lines();
        let first = lines.next().unwrap_or_default().trim_end_matches('\r');
        if first != SKETCH_MAGIC {
            return Err(Error::Metric(format!(
                "{}: not a bammetrics sketch (expected {SKETCH_MAGIC})",
                path.display()
            )));
        }
        let mut sample = path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("unknown")
            .to_owned();
        let mut build = "CUSTOM".to_owned();
        let mut entries = Vec::new();
        for (idx, raw) in lines.enumerate() {
            let line = raw.trim_end_matches('\r');
            if line.is_empty() {
                continue;
            }
            if let Some(rest) = line.strip_prefix("# SAMPLE=") {
                sample = rest.to_owned();
                continue;
            }
            if let Some(rest) = line.strip_prefix("# BUILD=") {
                build = rest.to_owned();
                continue;
            }
            if line.starts_with('#') || line.starts_with("CHROM\t") {
                continue;
            }
            if entries.len() >= MAX_SITES {
                return Err(Error::Metric(format!(
                    "{}: sketch exceeds {MAX_SITES} site cap",
                    path.display()
                )));
            }
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 9 {
                return Err(Error::Metric(format!(
                    "{}:{}: expected 9 tab-separated columns",
                    path.display(),
                    idx + 2
                )));
            }
            let pos: i64 = fields[1].parse().map_err(|_| {
                Error::Metric(format!("{}:{}: invalid POS", path.display(), idx + 2))
            })?;
            let ref_base = parse_single_base(fields[2]).ok_or_else(|| {
                Error::Metric(format!("{}:{}: invalid REF", path.display(), idx + 2))
            })?;
            let alt_base = parse_single_base(fields[3]).ok_or_else(|| {
                Error::Metric(format!("{}:{}: invalid ALT", path.display(), idx + 2))
            })?;
            let af: f64 = fields[4].parse().map_err(|_| {
                Error::Metric(format!("{}:{}: invalid AF", path.display(), idx + 2))
            })?;
            let ref_count: u32 = fields[5].parse().map_err(|_| {
                Error::Metric(format!("{}:{}: invalid REF_COUNT", path.display(), idx + 2))
            })?;
            let alt_count: u32 = fields[6].parse().map_err(|_| {
                Error::Metric(format!("{}:{}: invalid ALT_COUNT", path.display(), idx + 2))
            })?;
            let other_count: u32 = fields[7].parse().map_err(|_| {
                Error::Metric(format!(
                    "{}:{}: invalid OTHER_COUNT",
                    path.display(),
                    idx + 2
                ))
            })?;
            let gt_code: i8 = fields[8].parse().map_err(|_| {
                Error::Metric(format!("{}:{}: invalid GT", path.display(), idx + 2))
            })?;
            let gt = HardGt::from_code(gt_code).ok_or_else(|| {
                Error::Metric(format!(
                    "{}:{}: invalid GT code {gt_code}",
                    path.display(),
                    idx + 2
                ))
            })?;
            entries.push(SketchEntry {
                site: Site {
                    chrom: fields[0].to_owned(),
                    pos,
                    ref_base,
                    alt_base,
                    af,
                },
                counts: Counts {
                    ref_count,
                    alt_count,
                    other_count,
                },
                gt,
            });
        }
        Ok(Self {
            sample,
            build,
            entries,
        })
    }
}

fn parse_single_base(s: &str) -> Option<u8> {
    let b = s.as_bytes();
    if b.len() != 1 {
        return None;
    }
    let up = b[0].to_ascii_uppercase();
    matches!(up, b'A' | b'C' | b'G' | b'T').then_some(up)
}

/// Parses a TSV site list (`CHROM POS REF ALT AF`).
pub fn parse_site_list_tsv(text: &str, label: &str) -> Result<Vec<Site>> {
    let mut sites = Vec::new();
    for (idx, raw) in text.lines().enumerate() {
        let line = raw.trim_end_matches('\r');
        if line.is_empty() || line.starts_with('#') || line.starts_with("CHROM\t") {
            continue;
        }
        if sites.len() >= MAX_SITES {
            return Err(Error::Metric(format!(
                "{label}: site list exceeds {MAX_SITES} site cap"
            )));
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 5 {
            return Err(Error::Metric(format!(
                "{label}:{}: expected 5 tab-separated columns (CHROM POS REF ALT AF)",
                idx + 1
            )));
        }
        let pos: i64 = fields[1]
            .parse()
            .map_err(|_| Error::Metric(format!("{label}:{}: invalid POS", idx + 1)))?;
        let ref_base = parse_single_base(fields[2])
            .ok_or_else(|| Error::Metric(format!("{label}:{}: invalid REF", idx + 1)))?;
        let alt_base = parse_single_base(fields[3])
            .ok_or_else(|| Error::Metric(format!("{label}:{}: invalid ALT", idx + 1)))?;
        let af: f64 = fields[4]
            .parse()
            .map_err(|_| Error::Metric(format!("{label}:{}: invalid AF", idx + 1)))?;
        if !af.is_finite() || !(0.0..=1.0).contains(&af) {
            return Err(Error::Metric(format!(
                "{label}:{}: AF={af} outside 0..1",
                idx + 1
            )));
        }
        sites.push(Site {
            chrom: fields[0].to_owned(),
            pos,
            ref_base,
            alt_base,
            af: af.clamp(1e-4, 1.0 - 1e-4),
        });
    }
    Ok(sites)
}

/// Loads a site list from a user path (TSV) or selects an embedded GRCh37/GRCh38
/// list matching the BAM header's contig naming (`chr1` -> GRCh38, `1` -> GRCh37).
pub fn load_sites(
    sites_path: Option<&Path>,
    build_opt: Option<&str>,
    header: &sam::Header,
) -> Result<(String, Vec<Site>)> {
    if let Some(p) = sites_path {
        let text = std::fs::read_to_string(p).map_err(|source| Error::Input {
            path: p.to_path_buf(),
            source,
        })?;
        let sites = parse_site_list_tsv(&text, &p.display().to_string())?;
        let build = build_opt.unwrap_or("CUSTOM").to_owned();
        return Ok((build, sites));
    }
    let build = match build_opt {
        Some(b)
            if b.eq_ignore_ascii_case("GRCh37")
                || b.eq_ignore_ascii_case("b37")
                || b.eq_ignore_ascii_case("hg19") =>
        {
            "GRCh37"
        }
        Some(b) if b.eq_ignore_ascii_case("GRCh38") || b.eq_ignore_ascii_case("hg38") => "GRCh38",
        Some(other) => {
            return Err(Error::Usage(format!(
                "BUILD={other}: expected GRCh37 or GRCh38 (or provide SITES=FILE)"
            )));
        }
        None => {
            let has_chr = header
                .reference_sequences()
                .keys()
                .any(|k| k.as_slice() == b"chr1" || k.as_slice() == b"chr20");
            if has_chr { "GRCh38" } else { "GRCh37" }
        }
    };
    let text = if build == "GRCh38" {
        EMBEDDED_GRCH38
    } else {
        EMBEDDED_GRCH37
    };
    Ok((build.to_owned(), parse_site_list_tsv(text, build)?))
}

/// Extracts the sample name from `@RG SM`, or `"unknown"` when absent.
pub fn sample_name(header: &sam::Header, override_name: Option<&str>) -> String {
    if let Some(s) = override_name {
        return s.to_owned();
    }
    for (_, rg) in header.read_groups() {
        if let Some(sm) = rg.other_fields().get(b"SM")
            && !sm.is_empty()
        {
            return String::from_utf8_lossy(sm.as_ref()).into_owned();
        }
    }
    "unknown".to_owned()
}

struct SiteTarget {
    pos: i64,
    ref_base: u8,
    alt_base: u8,
    site_idx: usize,
}

struct PileupAcc {
    min_mq: u8,
    min_bq: u8,
    by_tid: Vec<Vec<SiteTarget>>,
    counts: Vec<Counts>,
}

impl PileupAcc {
    fn new(header: &sam::Header, sites: &[Site], min_mq: u8, min_bq: u8) -> Self {
        let n_refs = header.reference_sequences().len();
        let mut name_to_tid: HashMap<&[u8], usize> = HashMap::with_capacity(n_refs);
        for (tid, (name, _)) in header.reference_sequences().iter().enumerate() {
            name_to_tid.insert(name.as_slice(), tid);
        }
        let mut by_tid: Vec<Vec<SiteTarget>> = (0..n_refs).map(|_| Vec::new()).collect();
        for (site_idx, s) in sites.iter().enumerate() {
            let tid = name_to_tid.get(s.chrom.as_bytes()).copied().or_else(|| {
                // Allow chr-prefix tolerance when user supplies GRCh37/GRCh38 mismatch.
                if let Some(stripped) = s.chrom.strip_prefix("chr") {
                    name_to_tid.get(stripped.as_bytes()).copied()
                } else {
                    let prefixed = format!("chr{}", s.chrom);
                    name_to_tid.get(prefixed.as_bytes()).copied()
                }
            });
            if let Some(tid) = tid {
                by_tid[tid].push(SiteTarget {
                    pos: s.pos,
                    ref_base: s.ref_base,
                    alt_base: s.alt_base,
                    site_idx,
                });
            }
        }
        for list in &mut by_tid {
            list.sort_unstable_by_key(|t| t.pos);
        }
        Self {
            min_mq,
            min_bq,
            by_tid,
            counts: vec![Counts::default(); sites.len()],
        }
    }
}

impl Accumulator for PileupAcc {
    type Output = Vec<Counts>;

    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        let flags = record.flags();
        if flags.is_unmapped()
            || flags.is_secondary()
            || flags.is_supplementary()
            || flags.is_duplicate()
            || flags.is_qc_fail()
        {
            return Ok(());
        }
        let mq = record.mapping_quality().map_or(255, u8::from);
        if mq < self.min_mq {
            return Ok(());
        }
        let Some(Ok(tid)) = record.reference_sequence_id() else {
            return Ok(());
        };
        let Some(targets) = self.by_tid.get(tid) else {
            return Ok(());
        };
        if targets.is_empty() {
            return Ok(());
        }
        let Some(Ok(start_pos)) = record.alignment_start() else {
            return Ok(());
        };
        let start = start_pos.get() as i64;
        // Quick binary search to first target >= start.
        let first_idx = targets.partition_point(|t| t.pos < start);
        if first_idx >= targets.len() {
            return Ok(());
        }

        let seq = record.sequence();
        let quals = record.quality_scores();
        let seq_len = seq.len();
        let mut ref_pos = start;
        let mut read_pos = 0usize;
        let mut cur_t = first_idx;

        for op_res in record.cigar().iter() {
            let op = op_res?;
            let len = op.len();
            match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    let seg_end = ref_pos + len as i64 - 1;
                    while cur_t < targets.len() && targets[cur_t].pos <= seg_end {
                        let t = &targets[cur_t];
                        if t.pos >= ref_pos {
                            let q_off = read_pos + (t.pos - ref_pos) as usize;
                            if q_off < seq_len {
                                let bq = quals.as_ref().get(q_off).copied().unwrap_or(0xFF);
                                let qual_ok = if bq == 0xFF {
                                    self.min_bq == 0
                                } else {
                                    bq >= self.min_bq
                                };
                                if qual_ok && let Some(base) = seq.get(q_off) {
                                    let b = base.to_ascii_uppercase();
                                    let c = &mut self.counts[t.site_idx];
                                    if b == t.ref_base {
                                        c.ref_count = c.ref_count.saturating_add(1);
                                    } else if b == t.alt_base {
                                        c.alt_count = c.alt_count.saturating_add(1);
                                    } else if b != b'N' {
                                        c.other_count = c.other_count.saturating_add(1);
                                    }
                                }
                            }
                        }
                        cur_t += 1;
                    }
                    ref_pos += len as i64;
                    read_pos += len;
                }
                Kind::Insertion | Kind::SoftClip => {
                    read_pos += len;
                }
                Kind::Deletion | Kind::Skip => {
                    ref_pos += len as i64;
                    while cur_t < targets.len() && targets[cur_t].pos < ref_pos {
                        cur_t += 1;
                    }
                }
                Kind::HardClip | Kind::Pad => {}
            }
            if cur_t >= targets.len() {
                break;
            }
        }
        Ok(())
    }

    fn finish(self) -> Result<Vec<Counts>> {
        Ok(self.counts)
    }
}

/// The site options `CollectIdentityMetrics` and
/// `CollectContaminationMetrics` share, parsed without the header, so a
/// chain judges them before its first read (`tap_options`).
pub struct SiteOptions {
    sites: Option<PathBuf>,
    build: Option<String>,
    sample_name: Option<String>,
    min_mq: u8,
    min_bq: u8,
    pub min_depth: u32,
}

impl SiteOptions {
    /// `SITES`, `BUILD`, `SAMPLE_NAME`, `MIN_MAPPING_Q`, `MIN_BASE_Q` and
    /// `MIN_DEPTH` (at least 1).
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let min_depth_raw: i64 = inv.parse("MIN_DEPTH", 5)?;
        let min_depth = u32::try_from(min_depth_raw)
            .ok()
            .filter(|&d| d >= 1)
            .ok_or_else(|| {
                Error::Usage(format!("MIN_DEPTH={min_depth_raw}: must be at least 1"))
            })?;
        Ok(Self {
            sites: inv.get("SITES").map(PathBuf::from),
            build: inv.get("BUILD").map(str::to_owned),
            sample_name: inv.get("SAMPLE_NAME").map(str::to_owned),
            min_mq: quality(inv, "MIN_MAPPING_Q")?,
            min_bq: quality(inv, "MIN_BASE_Q")?,
            min_depth,
        })
    }

    /// The accumulator over the sites these options name, for `header`.
    pub fn accumulator(&self, header: &sam::Header) -> Result<SketchAcc> {
        SketchAcc::new(
            header,
            self.sites.as_deref(),
            self.build.as_deref(),
            self.sample_name.as_deref(),
            self.min_mq,
            self.min_bq,
            self.min_depth,
        )
    }
}

/// A quality option from 0 to 255 (default 20).
fn quality(inv: &Invocation, key: &str) -> Result<u8> {
    let v: i64 = inv.parse(key, 20)?;
    u8::try_from(v).map_err(|_| Error::Usage(format!("{key}={v}: expected 0 to 255")))
}

/// Single-pass [`Accumulator`] producing a [`SiteSketch`] for both standalone
/// runs and chain taps.
pub struct SketchAcc {
    sample: String,
    build: String,
    sites: Vec<Site>,
    min_depth: u32,
    pileup: PileupAcc,
}

impl SketchAcc {
    pub fn new(
        header: &sam::Header,
        sites_path: Option<&Path>,
        build_opt: Option<&str>,
        sample_override: Option<&str>,
        min_mq: u8,
        min_bq: u8,
        min_depth: u32,
    ) -> Result<Self> {
        let (build, sites) = load_sites(sites_path, build_opt, header)?;
        let sample = sample_name(header, sample_override);
        let pileup = PileupAcc::new(header, &sites, min_mq, min_bq);
        Ok(Self {
            sample,
            build,
            sites,
            min_depth,
            pileup,
        })
    }
}

impl Accumulator for SketchAcc {
    type Output = SiteSketch;

    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        self.pileup.accept(record)
    }

    fn finish(self) -> Result<SiteSketch> {
        let counts = self.pileup.finish()?;
        let entries = self
            .sites
            .into_iter()
            .zip(counts)
            .map(|(site, c)| {
                let gt = call_genotype(c, self.min_depth, DEFAULT_SEQ_ERROR);
                SketchEntry {
                    site,
                    counts: c,
                    gt,
                }
            })
            .collect();
        Ok(SiteSketch {
            sample: self.sample,
            build: self.build,
            entries,
        })
    }
}

/// Runs a single-pass pileup over a BAM, SAM, or CRAM at `sites` and builds a
/// [`SiteSketch`].
#[allow(clippy::too_many_arguments)]
pub fn collect_sketch(
    input: &Path,
    reference: Option<&Path>,
    sites_path: Option<&Path>,
    build_opt: Option<&str>,
    sample_override: Option<&str>,
    min_mq: u8,
    min_bq: u8,
    min_depth: u32,
) -> Result<SiteSketch> {
    pass::run_limited(
        input,
        reference,
        pass::default_threads(),
        Limits::default(),
        |header| {
            SketchAcc::new(
                header,
                sites_path,
                build_opt,
                sample_override,
                min_mq,
                min_bq,
                min_depth,
            )
        },
    )
}

/// Pairwise identity & relatedness statistics between two [`SiteSketch`]es.
#[derive(Clone, Copy, Debug, Default)]
pub struct PairwiseStats {
    pub shared_sites: u64,
    pub ibs0: u64,
    pub ibs1: u64,
    pub ibs2: u64,
    pub n_het_a: u64,
    pub n_het_b: u64,
    pub shared_hets: u64,
    pub lod_same_vs_unrelated: f64,
    /// KING-robust kinship coefficient (Manichaikul et al. 2010):
    /// `(N_het_both - 2 * N_IBS0) / (N_het_a + N_het_b)`.
    pub relatedness: f64,
}

impl PairwiseStats {
    pub fn concordance_rate(self) -> f64 {
        if self.shared_sites == 0 {
            0.0
        } else {
            (self.ibs2 as f64) / (self.shared_sites as f64)
        }
    }
}

/// Computes pairwise IBS0/IBS1/IBS2, log10 identity LOD (same individual vs
/// unrelated), and KING-robust relatedness coefficient across shared covered
/// sites of two sketches.
pub fn compare_sketches(a: &SiteSketch, b: &SiteSketch, min_depth: u32) -> PairwiseStats {
    let mut b_map: HashMap<(&str, i64), &SketchEntry> = HashMap::with_capacity(b.entries.len());
    for e in &b.entries {
        if e.gt != HardGt::NoCall && e.counts.ref_alt_depth() >= min_depth {
            b_map.insert((&e.site.chrom, e.site.pos), e);
        }
    }
    let mut st = PairwiseStats::default();
    let e_err = DEFAULT_SEQ_ERROR;
    for ea in &a.entries {
        if ea.gt == HardGt::NoCall || ea.counts.ref_alt_depth() < min_depth {
            continue;
        }
        let Some(eb) = b_map.get(&(ea.site.chrom.as_str(), ea.site.pos)) else {
            continue;
        };
        st.shared_sites += 1;
        let ga = ea.gt.code();
        let gb = eb.gt.code();
        let diff = (ga - gb).abs();
        match diff {
            0 => st.ibs2 += 1,
            1 => st.ibs1 += 1,
            _ => st.ibs0 += 1,
        }
        if ga == 1 {
            st.n_het_a += 1;
        }
        if gb == 1 {
            st.n_het_b += 1;
        }
        if ga == 1 && gb == 1 {
            st.shared_hets += 1;
        }

        // Log10 likelihood ratio: P(Da, Db | same individual) / P(Da | pop) P(Db | pop).
        let f = ea.site.af.clamp(1e-4, 1.0 - 1e-4);
        let priors = [(1.0 - f) * (1.0 - f), 2.0 * f * (1.0 - f), f * f];
        let ll_a = site_log_liks(ea.counts, e_err);
        let ll_b = site_log_liks(eb.counts, e_err);
        let l_same = log_sum_exp3([
            priors[0].ln() + ll_a[0] + ll_b[0],
            priors[1].ln() + ll_a[1] + ll_b[1],
            priors[2].ln() + ll_a[2] + ll_b[2],
        ]);
        let l_a = log_sum_exp3([
            priors[0].ln() + ll_a[0],
            priors[1].ln() + ll_a[1],
            priors[2].ln() + ll_a[2],
        ]);
        let l_b = log_sum_exp3([
            priors[0].ln() + ll_b[0],
            priors[1].ln() + ll_b[1],
            priors[2].ln() + ll_b[2],
        ]);
        st.lod_same_vs_unrelated += (l_same - (l_a + l_b)) / std::f64::consts::LN_10;
    }
    let denom = (st.n_het_a + st.n_het_b) as f64;
    if denom > 0.0 {
        // KING-robust kinship * 2 gives relatedness (~1.0 self/MZ, ~0.5 parent/sib, ~0.0 unrelated).
        let kinship = (st.shared_hets as f64 - 2.0 * st.ibs0 as f64) / denom;
        st.relatedness = 2.0 * kinship;
    }
    st
}

fn site_log_liks(c: Counts, e: f64) -> [f64; 3] {
    let r = f64::from(c.ref_count);
    let a = f64::from(c.alt_count);
    [
        r * (1.0 - e).ln() + a * e.ln(),
        (r + a) * 0.5_f64.ln(),
        r * e.ln() + a * (1.0 - e).ln(),
    ]
}

pub(crate) fn log_sum_exp3(v: [f64; 3]) -> f64 {
    let m = v[0].max(v[1]).max(v[2]);
    if !m.is_finite() {
        return m;
    }
    m + ((v[0] - m).exp() + (v[1] - m).exp() + (v[2] - m).exp()).ln()
}
