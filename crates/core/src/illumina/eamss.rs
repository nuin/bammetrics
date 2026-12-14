//! `BclParser.runEamssForReadInPlace`: Illumina's EAMSS masking of the
//! degraded end of a read, with Picard's integer arithmetic. From the last
//! cycle back, a quality of 30 or more takes 2 from a tally and one under
//! 15 adds 1; when the highest tally (the earliest cycle on a tie) is at
//! least 1, every quality from that cycle to the end becomes 2, moved back
//! over a run of 10 or more `G` calls (one exception per 10 bases allowed).

/// The quality a masked cycle gets (`MASKING_QUALITY`).
pub const MASKING_QUALITY: u8 = 2;
const M2_GE_THRESHOLD: i32 = 30;
const S1_LT_THRESHOLD: i32 = 15;

/// EAMSS on one output read, in place.
pub fn eamss_in_place(bases: &[u8], qualities: &mut [u8]) {
    let mut tally: i32 = 0;
    let mut max_tally = i32::MIN;
    let mut index_of_max: i64 = -1;
    for i in (0..bases.len()).rev() {
        let quality = i32::from(qualities[i]);
        if quality >= M2_GE_THRESHOLD {
            tally -= 2;
        } else if quality < S1_LT_THRESHOLD {
            tally += 1;
        }
        if tally >= max_tally {
            index_of_max = i as i64;
            max_tally = tally;
        }
    }
    if max_tally < 1 {
        return;
    }
    let mut num_gs: i64 = 0;
    let mut exceptions: i64 = 0;
    let mut i = index_of_max;
    while i >= 0 {
        if bases[i as usize] == b'G' {
            num_gs += 1;
        } else {
            match skip_by(i, num_gs, exceptions, bases) {
                Some(skip) => {
                    exceptions += skip;
                    num_gs += skip;
                    i -= skip - 1;
                }
                None => break,
            }
        }
        i -= 1;
    }
    if num_gs >= 10 {
        index_of_max = (index_of_max + 1) - num_gs;
    }
    let start = usize::try_from(index_of_max).unwrap_or(0);
    for quality in qualities.iter_mut().skip(start) {
        *quality = MASKING_QUALITY;
    }
}

/// `skipBy`: how far back the next `G` lies within the exceptions a run of
/// this length allows.
fn skip_by(index: i64, num_gs: i64, prev_exceptions: i64, bases: &[u8]) -> Option<i64> {
    for backup in 1..=index {
        let limit = ((num_gs + backup) / 10).max(1);
        if prev_exceptions + backup > limit {
            break;
        }
        if bases[(index - backup) as usize] == b'G' {
            return Some(backup);
        }
    }
    None
}
