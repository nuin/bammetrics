//! `BasecallsConverter.TILE_NUMBER_COMPARATOR`: a tile whose decimal text
//! is a prefix of the other's sorts after it (`10` after `100`), else the
//! texts compare as `String.compareTo`. It is not a total order on tiles of
//! mixed lengths, so lists sort through `timsort`, as `List.sort` does.

use std::cmp::Ordering;

use super::named;
use crate::error::Result;

/// `TILE_NUMBER_COMPARATOR` on the decimal texts `a` and `b`.
pub fn tile_number_compare(a: &str, b: &str) -> Ordering {
    if a.len() < b.len() {
        if b.starts_with(a) {
            return Ordering::Greater;
        }
    } else if b.len() < a.len() && a.starts_with(b) {
        return Ordering::Less;
    }
    a.cmp(b)
}

/// `tiles.sort(TILE_NUMBER_COMPARATOR)`.
pub fn sort_tiles(tiles: &mut [i32]) -> Result<()> {
    crate::timsort::sort_by(tiles, |a, b| {
        tile_number_compare(&a.to_string(), &b.to_string())
    })
    .map_err(|violation| named(format!("sorting tiles: {violation}")))
}
