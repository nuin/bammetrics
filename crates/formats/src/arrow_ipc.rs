//! Zero-dependency Apache Arrow IPC Stream writer and reader (V5 FlatBuffers)
//! for typed [`Table`] values (docs/07 wave W46).
//!
//! Maps each glossary [`Ty`] directly to its Arrow primitive type:
//! - [`Ty::Int`]   -> Arrow `Int64` (nullable, validity bitmap + 64-bit LE ints)
//! - [`Ty::Float`] -> Arrow `Float64` (`FloatingPoint::DOUBLE`, nullable)
//! - [`Ty::Str`]   -> Arrow `Utf8` (nullable, validity bitmap + 32-bit LE offsets + UTF-8 bytes)
//!
//! Emits a standard Arrow IPC stream (`0xFFFFFFFF` continuation, `Schema`
//! message, `RecordBatch` message, `0xFFFFFFFF 0x00000000` EOS marker) readable
//! by `pyarrow.ipc.open_stream`, `polars.read_ipc_stream`, and [`read`].

use bammetrics_core::metric::Value;

use crate::error::{Error, Result};
use crate::table::{Table, Ty};

const CONTINUATION: u32 = 0xFFFF_FFFF;
const METADATA_V5: i16 = 4; // MetadataVersion::V5
const HEADER_SCHEMA: u8 = 1; // MessageHeader::Schema
const HEADER_RECORD_BATCH: u8 = 3; // MessageHeader::RecordBatch
const TYPE_INT: u8 = 2; // Type::Int
const TYPE_FLOATING_POINT: u8 = 3; // Type::FloatingPoint
const TYPE_UTF8: u8 = 5; // Type::Utf8
const PRECISION_DOUBLE: i16 = 2; // Precision::DOUBLE

/// Minimal back-to-front FlatBuffer builder (little-endian, spec-compliant).
struct FbBuilder {
    buf: Vec<u8>,
}

impl FbBuilder {
    fn new() -> Self {
        Self {
            buf: Vec::with_capacity(512),
        }
    }

    fn pos(&self) -> usize {
        self.buf.len()
    }

    fn pad(&mut self, align: usize) {
        let rem = self.buf.len() % align;
        if rem != 0 {
            self.buf.resize(self.buf.len() + (align - rem), 0);
        }
    }

    fn push_u8(&mut self, v: u8) {
        self.buf.push(v);
    }

    fn push_i16(&mut self, v: i16) {
        self.pad(2);
        // Stored reversed; final buffer is flipped? No — write backwards cleanly
        // by pushing bytes in reverse order and reversing at finish!
        let b = v.to_le_bytes();
        self.buf.push(b[1]);
        self.buf.push(b[0]);
    }

    fn push_u16(&mut self, v: u16) {
        self.pad(2);
        let b = v.to_le_bytes();
        self.buf.push(b[1]);
        self.buf.push(b[0]);
    }

    fn push_i32(&mut self, v: i32) {
        self.pad(4);
        let b = v.to_le_bytes();
        self.buf.extend_from_slice(&[b[3], b[2], b[1], b[0]]);
    }

    fn push_u32(&mut self, v: u32) {
        self.pad(4);
        let b = v.to_le_bytes();
        self.buf.extend_from_slice(&[b[3], b[2], b[1], b[0]]);
    }

    fn push_i64(&mut self, v: i64) {
        self.pad(8);
        let b = v.to_le_bytes();
        self.buf
            .extend_from_slice(&[b[7], b[6], b[5], b[4], b[3], b[2], b[1], b[0]]);
    }

    /// Writes a uoffset relative to the position where the offset itself lives.
    fn push_uoffset(&mut self, target: usize) {
        self.pad(4);
        let here = self.pos() + 4;
        let rel = (here - target) as u32;
        self.push_u32(rel);
    }

    fn create_string(&mut self, s: &str) -> usize {
        let total = 4 + s.len() + 1;
        let pad = (4 - ((self.buf.len() + total) % 4)) % 4;
        self.buf.resize(self.buf.len() + pad, 0);
        self.push_u8(0); // NUL terminator
        for &b in s.as_bytes().iter().rev() {
            self.push_u8(b);
        }
        self.push_u32(s.len() as u32);
        self.pos()
    }

    fn create_offset_vector(&mut self, offsets: &[usize]) -> usize {
        self.pad(4);
        for &off in offsets.iter().rev() {
            self.push_uoffset(off);
        }
        self.push_u32(offsets.len() as u32);
        self.pos()
    }

    /// Writes a vector of 16-byte structs (`FieldNode { length: i64, null_count: i64 }`
    /// or `Buffer { offset: i64, length: i64 }`).
    fn create_pair_i64_vector(&mut self, pairs: &[(i64, i64)]) -> usize {
        self.pad(8);
        for &(a, b) in pairs.iter().rev() {
            self.push_i64(b);
            self.push_i64(a);
        }
        self.push_u32(pairs.len() as u32);
        self.pos()
    }

    fn finish(mut self, root: usize) -> Vec<u8> {
        self.pad(8);
        self.push_uoffset(root);
        self.buf.reverse();
        self.buf
    }
}

#[derive(Clone, Copy)]
enum FbField {
    I64(i64),
    I32(i32),
    I16(i16),
    U8(u8),
    Bool(bool),
    Offset(usize),
}

impl FbBuilder {
    /// Clean FlatBuffer table builder tracking exact object byte size.
    fn table(&mut self, num_slots: usize, fields: &[(usize, FbField)]) -> usize {
        self.pad(8);
        let body_bottom = self.pos();
        let mut slot_pos = vec![0usize; num_slots];

        // Write 8-byte fields first, then 4-byte, then 2-byte, then 1-byte.
        for &(slot, field) in fields {
            if let FbField::I64(v) = field {
                self.push_i64(v);
                slot_pos[slot] = self.pos();
            }
        }
        for &(slot, field) in fields {
            match field {
                FbField::I32(v) => {
                    self.push_i32(v);
                    slot_pos[slot] = self.pos();
                }
                FbField::Offset(t) => {
                    self.push_uoffset(t);
                    slot_pos[slot] = self.pos();
                }
                _ => {}
            }
        }
        for &(slot, field) in fields {
            if let FbField::I16(v) = field {
                self.push_i16(v);
                slot_pos[slot] = self.pos();
            }
        }
        for &(slot, field) in fields {
            match field {
                FbField::U8(v) => {
                    self.push_u8(v);
                    slot_pos[slot] = self.pos();
                }
                FbField::Bool(v) => {
                    self.push_u8(u8::from(v));
                    slot_pos[slot] = self.pos();
                }
                _ => {}
            }
        }

        self.pad(4);
        let table_start = self.pos() + 4;
        let object_size = (table_start - body_bottom) as u16;
        // Reserve 4 bytes for soffset_t to vtable (which will sit right after table_start).
        // Because we write back-to-front, vtable is placed at a HIGHER `self.pos()`,
        // so in final forward byte order vtable sits BEFORE table_start, meaning
        // `soffset = table_forward_pos - vtable_forward_pos = vtable_pos - table_start` (> 0).
        let vtable_bytes = 4 + 2 * num_slots;
        let vtable_pos = table_start + vtable_bytes;
        let soffset = (vtable_pos - table_start) as i32;
        self.push_i32(soffset);
        debug_assert_eq!(self.pos(), table_start);

        // Write vtable back-to-front: slots (last..0), object_size, vtable_size.
        for slot in (0..num_slots).rev() {
            let off = if slot_pos[slot] == 0 {
                0u16
            } else {
                (table_start - slot_pos[slot]) as u16
            };
            self.push_u16(off);
        }
        self.push_u16(object_size);
        self.push_u16(vtable_bytes as u16);
        debug_assert_eq!(self.pos(), vtable_pos);

        table_start
    }
}

fn push_ipc_message(out: &mut Vec<u8>, metadata: &[u8], body: &[u8]) {
    let pad_meta = (8 - (metadata.len() % 8)) % 8;
    let meta_len = (metadata.len() + pad_meta) as i32;
    out.extend_from_slice(&CONTINUATION.to_le_bytes());
    out.extend_from_slice(&meta_len.to_le_bytes());
    out.extend_from_slice(metadata);
    out.resize(out.len() + pad_meta, 0);
    out.extend_from_slice(body);
}

fn build_schema_message(table: &Table) -> Vec<u8> {
    let mut fb = FbBuilder::new();
    let empty_children = fb.create_offset_vector(&[]);

    // Table class stored in Schema custom_metadata KeyValue { key: "bammetrics.class", value: table.class }.
    let k_off = fb.create_string("bammetrics.class");
    let v_off = fb.create_string(&table.class);
    let kv = fb.table(
        2,
        &[(0, FbField::Offset(k_off)), (1, FbField::Offset(v_off))],
    );
    let custom_meta = fb.create_offset_vector(&[kv]);

    let mut field_offsets = Vec::with_capacity(table.columns.len());
    for (col_name, col_ty) in &table.columns {
        let name_off = fb.create_string(col_name);
        let (type_type, type_off) = match col_ty {
            Ty::Int => {
                // Int { bitWidth: i32 (slot 0), is_signed: bool (slot 1) }
                let t = fb.table(2, &[(0, FbField::I32(64)), (1, FbField::Bool(true))]);
                (TYPE_INT, t)
            }
            Ty::Float => {
                // FloatingPoint { precision: i16 (slot 0) }
                let t = fb.table(1, &[(0, FbField::I16(PRECISION_DOUBLE))]);
                (TYPE_FLOATING_POINT, t)
            }
            Ty::Str => {
                // Utf8 {}
                let t = fb.table(0, &[]);
                (TYPE_UTF8, t)
            }
        };
        // Field: 0:name, 1:nullable, 2:type_type, 3:type, 4:dictionary, 5:children, 6:custom_metadata
        let f = fb.table(
            7,
            &[
                (0, FbField::Offset(name_off)),
                (1, FbField::Bool(true)),
                (2, FbField::U8(type_type)),
                (3, FbField::Offset(type_off)),
                (5, FbField::Offset(empty_children)),
            ],
        );
        field_offsets.push(f);
    }
    let fields_vec = fb.create_offset_vector(&field_offsets);
    // Schema: 0:endianness (0=Little), 1:fields, 2:custom_metadata, 3:features
    let schema = fb.table(
        4,
        &[
            (0, FbField::I16(0)),
            (1, FbField::Offset(fields_vec)),
            (2, FbField::Offset(custom_meta)),
        ],
    );
    // Message: 0:version, 1:header_type, 2:header, 3:bodyLength, 4:custom_metadata
    let msg = fb.table(
        5,
        &[
            (0, FbField::I16(METADATA_V5)),
            (1, FbField::U8(HEADER_SCHEMA)),
            (2, FbField::Offset(schema)),
            (3, FbField::I64(0)),
        ],
    );
    fb.finish(msg)
}

fn pad_to_8(buf: &mut Vec<u8>) {
    let rem = buf.len() % 8;
    if rem != 0 {
        buf.resize(buf.len() + (8 - rem), 0);
    }
}

fn encode_int_col(
    table: &Table,
    col_idx: usize,
    body: &mut Vec<u8>,
    nodes: &mut Vec<(i64, i64)>,
    buffers: &mut Vec<(i64, i64)>,
) {
    let n_rows = table.rows.len();
    let mut validity = vec![0u8; n_rows.div_ceil(8)];
    let mut data = Vec::with_capacity(n_rows * 8);
    let mut null_count = 0i64;
    for (row_idx, row) in table.rows.iter().enumerate() {
        match row.get(col_idx) {
            Some(Value::Int(v)) => {
                validity[row_idx / 8] |= 1 << (row_idx % 8);
                data.extend_from_slice(&v.to_le_bytes());
            }
            _ => {
                null_count += 1;
                data.extend_from_slice(&0i64.to_le_bytes());
            }
        }
    }
    nodes.push((n_rows as i64, null_count));
    push_buf(body, buffers, &validity);
    push_buf(body, buffers, &data);
}

fn encode_float_col(
    table: &Table,
    col_idx: usize,
    body: &mut Vec<u8>,
    nodes: &mut Vec<(i64, i64)>,
    buffers: &mut Vec<(i64, i64)>,
) {
    let n_rows = table.rows.len();
    let mut validity = vec![0u8; n_rows.div_ceil(8)];
    let mut data = Vec::with_capacity(n_rows * 8);
    let mut null_count = 0i64;
    for (row_idx, row) in table.rows.iter().enumerate() {
        match row.get(col_idx) {
            Some(Value::Float(v)) => {
                validity[row_idx / 8] |= 1 << (row_idx % 8);
                data.extend_from_slice(&v.to_le_bytes());
            }
            Some(Value::Int(v)) => {
                validity[row_idx / 8] |= 1 << (row_idx % 8);
                data.extend_from_slice(&(*v as f64).to_le_bytes());
            }
            _ => {
                null_count += 1;
                data.extend_from_slice(&0.0f64.to_le_bytes());
            }
        }
    }
    nodes.push((n_rows as i64, null_count));
    push_buf(body, buffers, &validity);
    push_buf(body, buffers, &data);
}

fn encode_str_col(
    table: &Table,
    col_idx: usize,
    body: &mut Vec<u8>,
    nodes: &mut Vec<(i64, i64)>,
    buffers: &mut Vec<(i64, i64)>,
) {
    let n_rows = table.rows.len();
    let mut validity = vec![0u8; n_rows.div_ceil(8)];
    let mut offsets = Vec::with_capacity((n_rows + 1) * 4);
    let mut str_bytes = Vec::new();
    let mut null_count = 0i64;
    offsets.extend_from_slice(&0i32.to_le_bytes());
    for (row_idx, row) in table.rows.iter().enumerate() {
        match row.get(col_idx) {
            Some(Value::Str(s)) => {
                validity[row_idx / 8] |= 1 << (row_idx % 8);
                str_bytes.extend_from_slice(s.as_bytes());
            }
            Some(Value::Int(v)) => {
                validity[row_idx / 8] |= 1 << (row_idx % 8);
                str_bytes.extend_from_slice(v.to_string().as_bytes());
            }
            Some(Value::Float(v)) => {
                validity[row_idx / 8] |= 1 << (row_idx % 8);
                str_bytes.extend_from_slice(v.to_string().as_bytes());
            }
            _ => {
                null_count += 1;
            }
        }
        offsets.extend_from_slice(&(str_bytes.len() as i32).to_le_bytes());
    }
    nodes.push((n_rows as i64, null_count));
    push_buf(body, buffers, &validity);
    push_buf(body, buffers, &offsets);
    push_buf(body, buffers, &str_bytes);
}

fn push_buf(body: &mut Vec<u8>, buffers: &mut Vec<(i64, i64)>, slice: &[u8]) {
    let off = body.len() as i64;
    body.extend_from_slice(slice);
    buffers.push((off, slice.len() as i64));
    pad_to_8(body);
}

fn build_batch_message(table: &Table) -> (Vec<u8>, Vec<u8>) {
    let n_rows = table.rows.len();
    let mut body = Vec::new();
    let mut nodes: Vec<(i64, i64)> = Vec::with_capacity(table.columns.len());
    let mut buffers: Vec<(i64, i64)> = Vec::new();

    for (col_idx, (_, col_ty)) in table.columns.iter().enumerate() {
        match col_ty {
            Ty::Int => encode_int_col(table, col_idx, &mut body, &mut nodes, &mut buffers),
            Ty::Float => encode_float_col(table, col_idx, &mut body, &mut nodes, &mut buffers),
            Ty::Str => encode_str_col(table, col_idx, &mut body, &mut nodes, &mut buffers),
        }
    }

    let mut fb = FbBuilder::new();
    let nodes_vec = fb.create_pair_i64_vector(&nodes);
    let bufs_vec = fb.create_pair_i64_vector(&buffers);
    let batch = fb.table(
        4,
        &[
            (0, FbField::I64(n_rows as i64)),
            (1, FbField::Offset(nodes_vec)),
            (2, FbField::Offset(bufs_vec)),
        ],
    );
    let msg = fb.table(
        5,
        &[
            (0, FbField::I16(METADATA_V5)),
            (1, FbField::U8(HEADER_RECORD_BATCH)),
            (2, FbField::Offset(batch)),
            (3, FbField::I64(body.len() as i64)),
        ],
    );
    (fb.finish(msg), body)
}

/// Encodes `table` as a standard Apache Arrow IPC stream (V5).
pub fn write(table: &Table) -> Vec<u8> {
    let mut out = Vec::new();
    let schema_fb = build_schema_message(table);
    push_ipc_message(&mut out, &schema_fb, &[]);
    let (batch_fb, body) = build_batch_message(table);
    push_ipc_message(&mut out, &batch_fb, &body);
    // EOS marker: 0xFFFFFFFF followed by 0i32.
    out.extend_from_slice(&CONTINUATION.to_le_bytes());
    out.extend_from_slice(&0i32.to_le_bytes());
    out
}

fn read_le_u32(slice: &[u8], off: usize) -> Result<u32> {
    let b: [u8; 4] = slice
        .get(off..off + 4)
        .and_then(|s| s.try_into().ok())
        .ok_or_else(|| Error::Document("truncated Arrow u32".to_owned()))?;
    Ok(u32::from_le_bytes(b))
}

fn read_le_i32(slice: &[u8], off: usize) -> Result<i32> {
    let b: [u8; 4] = slice
        .get(off..off + 4)
        .and_then(|s| s.try_into().ok())
        .ok_or_else(|| Error::Document("truncated Arrow i32".to_owned()))?;
    Ok(i32::from_le_bytes(b))
}

fn read_le_i64(slice: &[u8], off: usize) -> Result<i64> {
    let b: [u8; 8] = slice
        .get(off..off + 8)
        .and_then(|s| s.try_into().ok())
        .ok_or_else(|| Error::Document("truncated Arrow i64".to_owned()))?;
    Ok(i64::from_le_bytes(b))
}

fn read_le_f64(slice: &[u8], off: usize) -> Result<f64> {
    let b: [u8; 8] = slice
        .get(off..off + 8)
        .and_then(|s| s.try_into().ok())
        .ok_or_else(|| Error::Document("truncated Arrow f64".to_owned()))?;
    Ok(f64::from_le_bytes(b))
}

struct FbReader<'a>(&'a [u8]);

impl<'a> FbReader<'a> {
    fn u16(&self, pos: usize) -> Result<u16> {
        let b = self
            .0
            .get(pos..pos + 2)
            .ok_or_else(|| Error::Document("truncated Arrow FlatBuffer u16".to_owned()))?;
        Ok(u16::from_le_bytes([b[0], b[1]]))
    }

    fn i32(&self, pos: usize) -> Result<i32> {
        let b = self
            .0
            .get(pos..pos + 4)
            .ok_or_else(|| Error::Document("truncated Arrow FlatBuffer i32".to_owned()))?;
        Ok(i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    fn u32(&self, pos: usize) -> Result<u32> {
        let b = self
            .0
            .get(pos..pos + 4)
            .ok_or_else(|| Error::Document("truncated Arrow FlatBuffer u32".to_owned()))?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    fn i64(&self, pos: usize) -> Result<i64> {
        let b = self
            .0
            .get(pos..pos + 8)
            .ok_or_else(|| Error::Document("truncated Arrow FlatBuffer i64".to_owned()))?;
        Ok(i64::from_le_bytes([
            b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7],
        ]))
    }

    fn root(&self) -> Result<usize> {
        Ok(self.u32(0)? as usize)
    }

    fn field_pos(&self, table: usize, slot: usize) -> Result<Option<usize>> {
        let soff = self.i32(table)?;
        let vtable = (table as isize - soff as isize) as usize;
        let vlen = self.u16(vtable)? as usize;
        let entry = 4 + 2 * slot;
        if entry + 2 > vlen {
            return Ok(None);
        }
        let off = self.u16(vtable + entry)? as usize;
        if off == 0 {
            Ok(None)
        } else {
            Ok(Some(table + off))
        }
    }

    fn deref(&self, pos: usize) -> Result<usize> {
        Ok(pos + self.u32(pos)? as usize)
    }

    fn string(&self, pos: usize) -> Result<String> {
        let start = self.deref(pos)?;
        let len = self.u32(start)? as usize;
        let slice = self
            .0
            .get(start + 4..start + 4 + len)
            .ok_or_else(|| Error::Document("truncated Arrow FlatBuffer string".to_owned()))?;
        String::from_utf8(slice.to_vec())
            .map_err(|e| Error::Document(format!("invalid UTF-8 in Arrow string: {e}")))
    }

    fn offset_vec(&self, pos: usize) -> Result<Vec<usize>> {
        let start = self.deref(pos)?;
        let len = self.u32(start)? as usize;
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let elem_pos = start + 4 + i * 4;
            out.push(self.deref(elem_pos)?);
        }
        Ok(out)
    }

    fn pair_i64_vec(&self, pos: usize) -> Result<Vec<(i64, i64)>> {
        let start = self.deref(pos)?;
        let len = self.u32(start)? as usize;
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let base = start + 4 + i * 16;
            out.push((self.i64(base)?, self.i64(base + 8)?));
        }
        Ok(out)
    }
}

/// Decodes an Arrow IPC stream produced by [`write`] back into a [`Table`].
pub fn read(bytes: &[u8]) -> Result<Table> {
    let mut cursor = 0usize;
    let next_msg = |cur: &mut usize| -> Result<Option<(&[u8], &[u8])>> {
        if *cur + 8 > bytes.len() {
            return Err(Error::Document("truncated Arrow IPC stream".to_owned()));
        }
        let marker = read_le_u32(bytes, *cur)?;
        if marker != CONTINUATION {
            return Err(Error::Document(format!(
                "expected Arrow IPC continuation 0xFFFFFFFF, got {marker:#x}"
            )));
        }
        let meta_len = read_le_i32(bytes, *cur + 4)?;
        *cur += 8;
        if meta_len == 0 {
            return Ok(None);
        }
        if meta_len < 0 || *cur + meta_len as usize > bytes.len() {
            return Err(Error::Document(
                "invalid Arrow IPC metadata length".to_owned(),
            ));
        }
        let meta = &bytes[*cur..*cur + meta_len as usize];
        *cur += meta_len as usize;
        let fb = FbReader(meta);
        let root = fb.root()?;
        let body_len = match fb.field_pos(root, 3)? {
            Some(p) => fb.i64(p)? as usize,
            None => 0,
        };
        if *cur + body_len > bytes.len() {
            return Err(Error::Document("truncated Arrow IPC body".to_owned()));
        }
        let body = &bytes[*cur..*cur + body_len];
        *cur += body_len;
        Ok(Some((meta, body)))
    };

    let mut table_class = String::new();
    let mut columns: Vec<(String, Ty)> = Vec::new();
    let mut rows: Vec<Vec<Value>> = Vec::new();

    while let Some((meta, body)) = next_msg(&mut cursor)? {
        let fb = FbReader(meta);
        let root = fb.root()?;
        let header_type = match fb.field_pos(root, 1)? {
            Some(p) => *meta
                .get(p)
                .ok_or_else(|| Error::Document("missing header_type".to_owned()))?,
            None => 0,
        };
        let header_pos = fb
            .field_pos(root, 2)?
            .ok_or_else(|| Error::Document("missing Message header".to_owned()))?;
        let header = fb.deref(header_pos)?;

        if header_type == HEADER_SCHEMA {
            if let Some(cm_pos) = fb.field_pos(header, 2)? {
                for kv in fb.offset_vec(cm_pos)? {
                    if let (Some(kp), Some(vp)) = (fb.field_pos(kv, 0)?, fb.field_pos(kv, 1)?)
                        && fb.string(kp)? == "bammetrics.class"
                    {
                        table_class = fb.string(vp)?;
                    }
                }
            }
            if let Some(fields_pos) = fb.field_pos(header, 1)? {
                for f in fb.offset_vec(fields_pos)? {
                    let name = match fb.field_pos(f, 0)? {
                        Some(p) => fb.string(p)?,
                        None => String::new(),
                    };
                    let ty_code = match fb.field_pos(f, 2)? {
                        Some(p) => *meta
                            .get(p)
                            .ok_or_else(|| Error::Document("missing field type".to_owned()))?,
                        None => TYPE_UTF8,
                    };
                    let ty = match ty_code {
                        TYPE_INT => Ty::Int,
                        TYPE_FLOATING_POINT => Ty::Float,
                        TYPE_UTF8 => Ty::Str,
                        other => {
                            return Err(Error::Document(format!("unsupported Arrow type {other}")));
                        }
                    };
                    columns.push((name, ty));
                }
            }
        } else if header_type == HEADER_RECORD_BATCH {
            let n_rows = match fb.field_pos(header, 0)? {
                Some(p) => fb.i64(p)? as usize,
                None => 0,
            };
            let bufs_pos = fb
                .field_pos(header, 2)?
                .ok_or_else(|| Error::Document("missing RecordBatch buffers".to_owned()))?;
            let buffers = fb.pair_i64_vec(bufs_pos)?;
            let mut batch_rows = vec![Vec::with_capacity(columns.len()); n_rows];
            let mut b_idx = 0usize;
            for (_, col_ty) in &columns {
                let (v_off, v_len) = *buffers
                    .get(b_idx)
                    .ok_or_else(|| Error::Document("missing validity buffer".to_owned()))?;
                b_idx += 1;
                let validity = body
                    .get(v_off as usize..(v_off + v_len) as usize)
                    .ok_or_else(|| Error::Document("validity buffer out of range".to_owned()))?;
                let is_valid = |r: usize| -> bool {
                    validity
                        .get(r / 8)
                        .is_some_and(|byte| (byte & (1 << (r % 8))) != 0)
                };
                match col_ty {
                    Ty::Int => {
                        let (d_off, d_len) = *buffers
                            .get(b_idx)
                            .ok_or_else(|| Error::Document("missing int buffer".to_owned()))?;
                        b_idx += 1;
                        let data = body
                            .get(d_off as usize..(d_off + d_len) as usize)
                            .ok_or_else(|| Error::Document("int buffer out of range".to_owned()))?;
                        for (r, row) in batch_rows.iter_mut().enumerate() {
                            if is_valid(r) {
                                row.push(Value::Int(read_le_i64(data, r * 8)?));
                            } else {
                                row.push(Value::Null);
                            }
                        }
                    }
                    Ty::Float => {
                        let (d_off, d_len) = *buffers
                            .get(b_idx)
                            .ok_or_else(|| Error::Document("missing float buffer".to_owned()))?;
                        b_idx += 1;
                        let data = body
                            .get(d_off as usize..(d_off + d_len) as usize)
                            .ok_or_else(|| {
                                Error::Document("float buffer out of range".to_owned())
                            })?;
                        for (r, row) in batch_rows.iter_mut().enumerate() {
                            if is_valid(r) {
                                row.push(Value::Float(read_le_f64(data, r * 8)?));
                            } else {
                                row.push(Value::Null);
                            }
                        }
                    }
                    Ty::Str => {
                        let (o_off, o_len) = *buffers
                            .get(b_idx)
                            .ok_or_else(|| Error::Document("missing utf8 offsets".to_owned()))?;
                        let (s_off, s_len) = *buffers
                            .get(b_idx + 1)
                            .ok_or_else(|| Error::Document("missing utf8 data".to_owned()))?;
                        b_idx += 2;
                        let offs = body
                            .get(o_off as usize..(o_off + o_len) as usize)
                            .ok_or_else(|| {
                                Error::Document("utf8 offsets out of range".to_owned())
                            })?;
                        let data = body
                            .get(s_off as usize..(s_off + s_len) as usize)
                            .ok_or_else(|| Error::Document("utf8 data out of range".to_owned()))?;
                        for (r, row) in batch_rows.iter_mut().enumerate() {
                            if is_valid(r) {
                                let s0 = read_le_i32(offs, r * 4)? as usize;
                                let s1 = read_le_i32(offs, (r + 1) * 4)? as usize;
                                let slice = data.get(s0..s1).ok_or_else(|| {
                                    Error::Document("utf8 string slice out of range".to_owned())
                                })?;
                                let s = std::str::from_utf8(slice)
                                    .map_err(|e| Error::Document(format!("utf8 decode: {e}")))?;
                                row.push(Value::Str(s.to_owned()));
                            } else {
                                row.push(Value::Null);
                            }
                        }
                    }
                }
            }
            rows.extend(batch_rows);
        }
    }

    Ok(Table {
        class: table_class,
        columns,
        rows,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arrow_ipc_round_trips_all_glossary_types_and_nulls() {
        let table = Table {
            class: "picard.analysis.InsertSizeMetrics".to_owned(),
            columns: vec![
                ("READ_PAIRS".to_owned(), Ty::Int),
                ("MEDIAN_INSERT_SIZE".to_owned(), Ty::Float),
                ("PAIR_ORIENTATION".to_owned(), Ty::Str),
            ],
            rows: vec![
                vec![
                    Value::Int(12345),
                    Value::Float(310.5),
                    Value::Str("FR".to_owned()),
                ],
                vec![Value::Null, Value::Float(f64::NAN), Value::Null],
                vec![
                    Value::Int(-7),
                    Value::Float(0.0),
                    Value::Str("TANDEM_αβ".to_owned()),
                ],
            ],
        };

        let bytes = write(&table);
        assert!(bytes.starts_with(&CONTINUATION.to_le_bytes()));
        assert!(bytes.ends_with(&[0xFF, 0xFF, 0xFF, 0xFF, 0, 0, 0, 0]));

        let back = read(&bytes).expect("arrow ipc decodes");
        assert_eq!(back.class, table.class);
        assert_eq!(back.columns, table.columns);
        assert_eq!(back.rows.len(), 3);
        assert_eq!(back.rows[0], table.rows[0]);
        assert_eq!(back.rows[1][0], Value::Null);
        assert!(matches!(back.rows[1][1], Value::Float(v) if v.is_nan()));
        assert_eq!(back.rows[1][2], Value::Null);
        assert_eq!(back.rows[2], table.rows[2]);
    }
}
