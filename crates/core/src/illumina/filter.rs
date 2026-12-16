//! `.filter` files (`FilterFileReader`): 4 zero bytes, u32 version 3, u32
//! cluster count, then one byte per cluster, 1 for a cluster that passed
//! filter and 0 for one that did not.

use std::path::Path;

use super::bytes::{Cursor, assert_total_elements, read_binary};
use super::{MAX_CLUSTER_FILE_BYTES, absolute, picard};
use crate::error::Result;

const HEADER_SIZE: u64 = 12;

/// Every value of a `.filter` file, after Picard's header and size checks.
pub fn read_filter(path: &Path) -> Result<Vec<bool>> {
    let raw = read_binary(path, HEADER_SIZE, MAX_CLUSTER_FILE_BYTES)?;
    let what = absolute(path);
    let mut header = Cursor::new(&raw[..HEADER_SIZE as usize], &what);
    for i in 0..4 {
        let b = header.i8()?;
        if b != 0 {
            return Err(picard(format!(
                "The first four bytes of a Filter File should be 0 but byte {i} was {b} in file {what}"
            )));
        }
    }
    let version = header.i32()?;
    if version != 3 {
        return Err(picard(format!(
            "Expected version is 3 but version found was {version} in file {what}"
        )));
    }
    let clusters = header.u32()?;
    assert_total_elements(path, raw.len() as u64, HEADER_SIZE, 1, clusters)?;
    let mut values = Vec::with_capacity(raw.len() - HEADER_SIZE as usize);
    for (k, &byte) in raw[HEADER_SIZE as usize..].iter().enumerate() {
        values.push(match byte {
            1 => true,
            0 => false,
            other => {
                return Err(picard(format!(
                    "Didn't recognize PF Byte ({}) for element ({}) in file({what})",
                    hex_byte(other as i8),
                    k + 1
                )));
            }
        });
    }
    Ok(values)
}

/// `Integer.toHexString(byte)` with Picard's `0x` or `0x0` in front: a byte
/// at or above 0x80 is sign-extended (`0xffffff80`).
fn hex_byte(byte: i8) -> String {
    let hex = format!("{:x}", i32::from(byte));
    if hex.len() < 2 {
        format!("0x0{hex}")
    } else {
        format!("0x{hex}")
    }
}
