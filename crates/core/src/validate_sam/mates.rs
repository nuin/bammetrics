//! The pair checks of `SamFileValidator` (htsjdk 5.0.0, lines 563 to 581,
//! 264 to 293 and 754 to 1035): `PairEndInfo`, the two pair maps and the
//! sweep of `validateUnmatchedPairs` (ruling R24).
//!
//! A paired primary record looks for a waiting record of its name; none, it
//! waits itself (`put`), else the two are checked (`validate_mates`) and
//! the name leaves the map, so a third record of the name waits again. The
//! map is `InMemoryPairEndInfoMap` (one `HashMap` by name) for any header
//! order but `SO:coordinate`, and htsjdk's `CoordinateSortedPairInfoMap`
//! for that one: one `HashMap` in memory for the reference last asked for,
//! every other reference's waiting records appended to a file of its own in
//! a [`TempDir`]. Asking for another reference writes the map in memory to
//! its file in the map's order and loads the other file in file order into
//! the same map, which keeps its table. A spilled `MC:Z:` comes back as no
//! `MC`, as the codec writes `null` as an empty string.
//!
//! At the end the in-memory map's names are `MATE_NOT_FOUND` in Java
//! `HashMap` order. The coordinate map is first walked as htsjdk's iterator
//! walks it, reference indices in the order of a `HashSet<Integer>` copied
//! from the on-disk counts and given the reference in memory, each
//! reference's map loaded then iterated, into a fresh in-memory map: a name
//! met there is a pair whose ends were filed under different references,
//! checked then. The iterator loads the next reference as it hands out the
//! last entry of one, before the validator sees that entry.
//!
//! A bin of 9 names in a table of 64 slots or more is a tree in Java, whose
//! order [`JavaHashMap`] does not model. The maps take such a name anyway
//! (`put_unordered`): which names wait, which pairs meet and which checks
//! fail do not depend on the order, so a `SUMMARY` histogram and a run with
//! no pair error stay Picard's. Once a map has held a tree bin, a line the
//! report would write from the sweep, or a crash there, is
//! [`Failure::TreeBin`].

#[cfg(test)]
mod tests;

use std::collections::VecDeque;
use std::fs::{File, OpenOptions};
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::PathBuf;

use super::Failure;
use super::reader::Crash;
use super::report::{Report, Stop};
use super::rules::record::{
    FIRST, MATE_REVERSE, MATE_UNMAPPED, PAIRED, SECONDARY, SUPPLEMENTARY, UNMAPPED,
};
use super::rules::{RecordView, RefIndex, cigar};
use super::types::{Type, ValidationError};
use crate::java::{JavaHashMap, TreeBin, hash_set_copy_capacity, integer_hash_set_order};
use crate::spill::TempDir;

/// `SAMFlag.READ_REVERSE_STRAND`.
const REVERSE: u16 = 0x10;

/// The longest text `DataOutputStream.writeUTF` writes.
const MAX_UTF: usize = 65535;

/// Spill files kept open at once; more are closed and reopened to append.
const MAX_OPEN_FILES: usize = 64;

/// The validator's sentence when a pending-mate map would hold a tree bin.
pub const TREE_BIN: &str = "the pending mates fill a HashMap bin past 8 names, which Picard \
                            3.5.0 iterates as a tree; the VERBOSE lines of unmatched pairs \
                            follow that order, which bammetrics does not model (MODE=SUMMARY \
                            counts them)";

impl From<TreeBin> for Failure {
    fn from(_: TreeBin) -> Self {
        Failure::TreeBin
    }
}

fn crash(message: impl Into<String>) -> Crash {
    Crash {
        message: message.into(),
        in_loop: false,
        swallowable: false,
    }
}

/// `PairEndInfo`: what the check of a pair needs of one end.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PairEndInfo {
    read_start: i32,
    read_ref: i32,
    mate_start: i32,
    mate_ref: i32,
    record: u64,
    /// `getCigarString`, then the `MC` text.
    texts: Box<[u8]>,
    /// Where the `MC` text starts in `texts`; `u32::MAX` for none.
    mc_at: u32,
    /// [`REVERSE`], [`UNMAPPED`], [`MATE_REVERSE`], [`MATE_UNMAPPED`],
    /// [`FIRST`] as the record's flag has them.
    flags: u16,
}

/// `getReferenceIndex` of a view: -1 for `*` and for a name the dictionary
/// lacks.
pub fn index_of(reference: &RefIndex) -> i32 {
    match reference {
        RefIndex::Known(index) => *index,
        _ => -1,
    }
}

/// The length `writeUTF` writes for chars given as bytes: NUL and chars from
/// U+0080 take two bytes.
fn utf_length(text: &[u8]) -> usize {
    text.iter()
        .map(|&b| if b == 0 || b >= 0x80 { 2 } else { 1 })
        .sum()
}

impl PairEndInfo {
    /// `new PairEndInfo(record, recordNumber)`: the CIGAR decoded for its
    /// text (`getCigarString`), `mc` the `MC` text.
    pub fn new(r: &impl RecordView, mc: Option<&[u8]>, record: u64) -> Result<Self, Crash> {
        let cigar_text = cigar::cigar_text(&r.cigar()?);
        Ok(Self::from_parts(
            r.pos(),
            index_of(&r.ref_index()),
            r.mate_pos(),
            index_of(&r.mate_ref_index()),
            record,
            &cigar_text,
            mc,
            r.flag() & (REVERSE | UNMAPPED | MATE_REVERSE | MATE_UNMAPPED | FIRST),
        ))
    }

    #[allow(clippy::too_many_arguments)]
    fn from_parts(
        read_start: i32,
        read_ref: i32,
        mate_start: i32,
        mate_ref: i32,
        record: u64,
        cigar_text: &[u8],
        mc: Option<&[u8]>,
        flags: u16,
    ) -> Self {
        let mut texts = cigar_text.to_vec();
        let mc_at = match mc {
            Some(mc) => {
                let at = texts.len() as u32;
                texts.extend_from_slice(mc);
                at
            }
            None => u32::MAX,
        };
        Self {
            read_start,
            read_ref,
            mate_start,
            mate_ref,
            record,
            texts: texts.into_boxed_slice(),
            mc_at,
            flags,
        }
    }

    fn cigar_text(&self) -> &[u8] {
        let end = if self.mc_at == u32::MAX {
            self.texts.len()
        } else {
            self.mc_at as usize
        };
        &self.texts[..end]
    }

    fn mc(&self) -> Option<&[u8]> {
        (self.mc_at != u32::MAX).then(|| &self.texts[self.mc_at as usize..])
    }

    fn has(&self, bit: u16) -> bool {
        self.flags & bit != 0
    }

    /// `readReferenceIndex`.
    pub fn read_ref(&self) -> i32 {
        self.read_ref
    }

    /// `mateReferenceIndex`.
    pub fn mate_ref(&self) -> i32 {
        self.mate_ref
    }

    /// Whether the codec can write it: `writeUTF` throws past 65,535 bytes.
    fn encodable(&self, name: &[u8]) -> bool {
        utf_length(name) <= MAX_UTF
            && utf_length(self.cigar_text()) <= MAX_UTF
            && self.mc().is_none_or(|mc| utf_length(mc) <= MAX_UTF)
    }

    /// The codec's `encode`, in a form of its own: the name, the fields,
    /// the two texts; no `MC` and an empty one alike.
    fn encode(&self, name: &[u8], out: &mut impl Write) -> io::Result<()> {
        let cigar_text = self.cigar_text();
        let mc = self.mc().unwrap_or_default();
        out.write_all(&(name.len() as u32).to_le_bytes())?;
        out.write_all(name)?;
        for field in [
            self.read_start,
            self.read_ref,
            self.mate_start,
            self.mate_ref,
        ] {
            out.write_all(&field.to_le_bytes())?;
        }
        out.write_all(&self.record.to_le_bytes())?;
        out.write_all(&self.flags.to_le_bytes())?;
        out.write_all(&(cigar_text.len() as u32).to_le_bytes())?;
        out.write_all(cigar_text)?;
        out.write_all(&(mc.len() as u32).to_le_bytes())?;
        out.write_all(mc)
    }

    /// The codec's `decode`: an empty `MC` text is none.
    fn decode(input: &mut impl Read) -> io::Result<(Box<[u8]>, Self)> {
        fn bytes(input: &mut impl Read) -> io::Result<Vec<u8>> {
            let mut len = [0u8; 4];
            input.read_exact(&mut len)?;
            let mut out = vec![0u8; u32::from_le_bytes(len) as usize];
            input.read_exact(&mut out)?;
            Ok(out)
        }
        fn int(input: &mut impl Read) -> io::Result<i32> {
            let mut b = [0u8; 4];
            input.read_exact(&mut b)?;
            Ok(i32::from_le_bytes(b))
        }
        let name = bytes(input)?;
        let [read_start, read_ref, mate_start, mate_ref] =
            [int(input)?, int(input)?, int(input)?, int(input)?];
        let mut record = [0u8; 8];
        input.read_exact(&mut record)?;
        let mut flags = [0u8; 2];
        input.read_exact(&mut flags)?;
        let cigar_text = bytes(input)?;
        let mc = bytes(input)?;
        let info = Self::from_parts(
            read_start,
            read_ref,
            mate_start,
            mate_ref,
            u64::from_le_bytes(record),
            &cigar_text,
            (!mc.is_empty()).then_some(mc.as_slice()),
            u16::from_le_bytes(flags),
        );
        Ok((name.into_boxed_slice(), info))
    }
}

/// `PairEndInfo.validateMates` on the end stored first (`stored`): its
/// fields against `current`'s, `current`'s against `stored`'s, then the same
/// end. Each error carries its first end's record number.
pub fn validate_mates(
    stored: &PairEndInfo,
    current: &PairEndInfo,
    name: &[u8],
) -> Vec<ValidationError> {
    let mut errors = Vec::new();
    for (end1, end2) in [(stored, current), (current, stored)] {
        let mut check = |wrong: bool, kind: Type, message: &str| {
            if wrong {
                errors.push(
                    ValidationError::new(kind, message)
                        .named(name.to_vec())
                        .at(end1.record),
                );
            }
        };
        check(
            end1.mate_start != end2.read_start,
            Type::MISMATCH_MATE_ALIGNMENT_START,
            "Mate alignment does not match alignment start of mate",
        );
        check(
            end1.has(MATE_REVERSE) != end2.has(REVERSE),
            Type::MISMATCH_FLAG_MATE_NEG_STRAND,
            "Mate negative strand flag does not match read negative strand flag of mate",
        );
        check(
            end1.mate_ref != end2.read_ref,
            Type::MISMATCH_MATE_REF_INDEX,
            "Mate reference index (MRNM) does not match reference index of mate",
        );
        check(
            end1.has(MATE_UNMAPPED) != end2.has(UNMAPPED),
            Type::MISMATCH_FLAG_MATE_UNMAPPED,
            "Mate unmapped flag does not match read unmapped flag of mate",
        );
        check(
            end1.mc().is_some_and(|mc| mc != end2.cigar_text()),
            Type::MISMATCH_MATE_CIGAR_STRING,
            "Mate CIGAR string does not match CIGAR string of mate",
        );
    }
    if stored.has(FIRST) == current.has(FIRST) {
        let which = if stored.has(FIRST) { "first" } else { "second" };
        errors.push(
            ValidationError::new(
                Type::MATES_ARE_SAME_END,
                format!("Both mates are marked as {which} of pair"),
            )
            .named(name.to_vec())
            .at(stored.record),
        );
    }
    errors
}

/// Whether `validateMateFields` looks at a record: paired, neither
/// secondary nor supplementary.
pub fn takes_part(flag: u16) -> bool {
    flag & PAIRED != 0 && flag & (SECONDARY | SUPPLEMENTARY) == 0
}

type Names = JavaHashMap<Box<[u8]>, PairEndInfo>;

/// One reference's waiting records, in its map's order.
type Entries = VecDeque<(Box<[u8]>, PairEndInfo)>;

/// The pair map of the header's sort order.
pub enum PairMap<'d> {
    /// `InMemoryPairEndInfoMap`.
    InMemory(Names),
    /// `CoordinateSortedPairInfoMap`.
    Coordinate(Box<Cspi<'d>>),
}

impl<'d> PairMap<'d> {
    /// The map of a `SO:coordinate` header when `coordinate`, else the one in
    /// memory; `dir` takes the coordinate map's files.
    pub fn new(coordinate: bool, dir: &'d TempDir) -> Self {
        if coordinate {
            PairMap::Coordinate(Box::new(Cspi::new(dir)))
        } else {
            PairMap::InMemory(Names::new())
        }
    }

    /// `remove(referenceIndex, name)`.
    pub fn remove(&mut self, ref_index: i32, name: &[u8]) -> Result<Option<PairEndInfo>, Failure> {
        match self {
            PairMap::InMemory(map) => Ok(map.remove(name)),
            PairMap::Coordinate(map) => map.remove(ref_index, name),
        }
    }

    /// `put(mateReferenceIndex, name, info)`.
    pub fn put(
        &mut self,
        mate_ref_index: i32,
        name: &[u8],
        info: PairEndInfo,
    ) -> Result<(), Failure> {
        match self {
            PairMap::InMemory(map) => {
                map.put_unordered(name.into(), info);
                Ok(())
            }
            PairMap::Coordinate(map) => map.put(mate_ref_index, name, info),
        }
    }

    /// `validateUnmatchedPairs`: pairs met in the coordinate map's walk, then
    /// one `MATE_NOT_FOUND` per name left, in `HashMap` order.
    pub fn sweep(self, report: &mut Report) -> Result<Option<Stop>, Failure> {
        let (left, guessed) = match self {
            PairMap::InMemory(map) => {
                let guessed = map.left_model();
                (map, guessed)
            }
            PairMap::Coordinate(map) => match map.sweep(report)? {
                Swept::Left(left, guessed) => (left, guessed),
                Swept::Stopped(stop) => return Ok(Some(stop)),
            },
        };
        for (name, _) in left.order() {
            let error =
                ValidationError::new(Type::MATE_NOT_FOUND, "Mate not found for paired read")
                    .named(name.to_vec());
            if let Some(stop) = add_in_order(report, error, guessed)? {
                return Ok(Some(stop));
            }
        }
        Ok(None)
    }
}

/// [`Report::add`] of an error the sweep finds in map order: a line the
/// report would write from a map whose order is `guessed` is a
/// [`Failure::TreeBin`].
fn add_in_order(
    report: &mut Report,
    error: ValidationError,
    guessed: bool,
) -> Result<Option<Stop>, Failure> {
    if guessed && report.writes(error.kind) {
        return Err(Failure::TreeBin);
    }
    Ok(report.add(error)?)
}

enum Swept {
    /// The names left, and whether their order is a guess.
    Left(Names, bool),
    Stopped(Stop),
}

/// One reference's file.
struct SpillFile {
    path: PathBuf,
    writer: Option<BufWriter<File>>,
}

/// htsjdk's `CoordinateSortedPairInfoMap` with `SamFileValidator`'s codec.
pub struct Cspi<'d> {
    dir: &'d TempDir,
    /// `sequenceIndexOfMapInRam`; `None` before the first `remove`.
    in_ram: Option<i32>,
    /// `mapInRam`, one map for the whole run.
    ram: Names,
    /// `sizeOfMapOnDisk`.
    on_disk: JavaHashMap<i32, u64>,
    files: std::collections::HashMap<i32, SpillFile>,
    open: usize,
    /// Spill files written, for the report.
    pub spilled: u64,
}

fn spill_error(_: impl std::fmt::Debug) -> Crash {
    crash("Error spilling PairInfo to disk")
}

fn load_error(_: impl std::fmt::Debug) -> Crash {
    crash("Error loading new map from disk.")
}

impl<'d> Cspi<'d> {
    fn new(dir: &'d TempDir) -> Self {
        Self {
            dir,
            in_ram: None,
            ram: Names::new(),
            on_disk: JavaHashMap::new(),
            files: std::collections::HashMap::new(),
            open: 0,
            spilled: 0,
        }
    }

    /// The appender of `index`'s file, made or reopened.
    fn writer(&mut self, index: i32) -> Result<&mut BufWriter<File>, Crash> {
        if !self.files.get(&index).is_some_and(|f| f.writer.is_some()) {
            if self.open >= MAX_OPEN_FILES {
                for file in self.files.values_mut() {
                    if let Some(mut writer) = file.writer.take() {
                        writer.flush().map_err(spill_error)?;
                    }
                }
                self.open = 0;
            }
            let writer = match self.files.get(&index) {
                Some(file) => OpenOptions::new()
                    .append(true)
                    .open(&file.path)
                    .map_err(spill_error)?,
                None => {
                    let (path, file) = self.dir.create_file("cspi").map_err(spill_error)?;
                    self.spilled += 1;
                    self.files.insert(index, SpillFile { path, writer: None });
                    file
                }
            };
            self.files.get_mut(&index).expect("the file").writer = Some(BufWriter::new(writer));
            self.open += 1;
        }
        Ok(self
            .files
            .get_mut(&index)
            .and_then(|f| f.writer.as_mut())
            .expect("an open writer"))
    }

    /// Append one entry to `index`'s file.
    fn append(&mut self, index: i32, name: &[u8], info: &PairEndInfo) -> Result<(), Crash> {
        if !info.encodable(name) {
            return Err(crash("Error spilling PairInfo to disk"));
        }
        let writer = self.writer(index)?;
        info.encode(name, writer).map_err(spill_error)
    }

    /// `ensureSequenceLoaded`.
    fn ensure_loaded(&mut self, index: i32) -> Result<(), Failure> {
        if self.in_ram == Some(index) {
            return Ok(());
        }
        if let Some(current) = self.in_ram
            && !self.ram.is_empty()
        {
            let entries = self.ram.drain_ordered();
            let count = entries.len() as u64;
            for (name, info) in &entries {
                self.append(current, name, info)?;
            }
            self.on_disk.put(current, count)?;
        }
        self.in_ram = Some(index);
        let count = self.on_disk.remove(&index);
        let Some(mut file) = self.files.remove(&index) else {
            return Ok(());
        };
        if let Some(mut writer) = file.writer.take() {
            writer.flush().map_err(load_error)?;
            self.open -= 1;
        }
        let mut input = BufReader::new(File::open(&file.path).map_err(load_error)?);
        for _ in 0..count.unwrap_or(0) {
            let (name, info) = PairEndInfo::decode(&mut input)
                .map_err(|_| crash("Error reading PairInfo from disk"))?;
            if self.ram.contains_key(&name) {
                // Which duplicate comes first follows the map's order.
                if self.ram.left_model() {
                    return Err(Failure::TreeBin);
                }
                return Err(Failure::Crash(crash(format!(
                    "Value was put into PairInfoMap more than once.  {index}: {}",
                    super::rules::latin1(&name)
                ))));
            }
            self.ram.put_unordered(name, info);
        }
        drop(input);
        self.dir.remove(&file.path);
        Ok(())
    }

    fn remove(&mut self, index: i32, name: &[u8]) -> Result<Option<PairEndInfo>, Failure> {
        self.ensure_loaded(index)?;
        Ok(self.ram.remove(name))
    }

    fn put(&mut self, index: i32, name: &[u8], info: PairEndInfo) -> Result<(), Failure> {
        if self.in_ram == Some(index) {
            if self.ram.contains_key(name) {
                return Err(Failure::Crash(crash(format!(
                    "Putting value into PairInfoMap that already existed. {index}: {}",
                    super::rules::latin1(name)
                ))));
            }
            self.ram.put_unordered(name.into(), info);
            return Ok(());
        }
        self.append(index, name, &info)?;
        // A count already there keeps its place in `sizeOfMapOnDisk`.
        let count = self.on_disk.get(&index).copied().unwrap_or(0);
        self.on_disk.put(index, count + 1)?;
        Ok(())
    }

    /// The next reference's entries in its map's order, loading references
    /// until one has entries; `spill_check` holds whether the entries just
    /// handed out could be written, which the first load writes.
    fn advance(
        &mut self,
        indices: &mut std::vec::IntoIter<i32>,
        spill_check: &mut bool,
    ) -> Result<Entries, Failure> {
        for index in indices.by_ref() {
            if !std::mem::replace(spill_check, true) {
                if self.ram.left_model() {
                    return Err(Failure::TreeBin);
                }
                return Err(Failure::Crash(crash("Error spilling PairInfo to disk")));
            }
            self.ensure_loaded(index)?;
            if !self.ram.is_empty() {
                let entries = self.ram.drain_ordered();
                *spill_check = entries.iter().all(|(name, info)| info.encodable(name));
                return Ok(entries.into());
            }
        }
        Ok(VecDeque::new())
    }

    /// The iterator of `validateUnmatchedPairs` over this map.
    fn sweep(mut self, report: &mut Report) -> Result<Swept, Failure> {
        let mut indices: Vec<i32> = self.on_disk.order().into_iter().map(|(k, _)| *k).collect();
        let initial = hash_set_copy_capacity(indices.len());
        indices.extend(self.in_ram);
        let mut indices = integer_hash_set_order(&indices, initial)?.into_iter();
        let mut spill_check = true;
        let mut current = self.advance(&mut indices, &mut spill_check)?;
        let mut fresh = Names::new();
        while let Some((name, info)) = current.pop_front() {
            if current.is_empty() {
                current = self.advance(&mut indices, &mut spill_check)?;
            }
            let guessed = self.ram.left_model() || fresh.left_model();
            match fresh.remove(&*name) {
                Some(stored) => {
                    for error in validate_mates(&stored, &info, &name) {
                        if let Some(stop) = add_in_order(report, error, guessed)? {
                            return Ok(Swept::Stopped(stop));
                        }
                    }
                }
                None => {
                    fresh.put_unordered(name, info);
                }
            }
        }
        let guessed = self.ram.left_model() || fresh.left_model();
        Ok(Swept::Left(fresh, guessed))
    }
}
