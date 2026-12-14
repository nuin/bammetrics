//! `FlowBasedKeyCodec.baseArrayToKey`: the run length of each flow of a
//! read's bases as stored (a reverse-strand read is not reversed).

use crate::error::{Error, Result};

/// The key of `bases` under `flow_order`: one entry per flow, the bases the
/// flow reads. An `N` matches every flow base. A flow whose base does not
/// match adds 0; more than one flow order period of zeros in a row fails
/// with Picard's `periodGuard` text. The key ends at the flow that reads the
/// last base, so its last entry is never 0. An empty flow order fails as
/// Java's `%` by zero does.
///
/// The key stops at `max_len + 1` entries and returns `Ok(None)` past
/// `max_len`: a key may reach bases times the period, so a long flow order
/// and a long read would otherwise allocate without a cap.
pub fn base_array_to_key(
    bases: &[u8],
    flow_order: &[u8],
    max_len: usize,
) -> Result<Option<Vec<i32>>> {
    let period = flow_order.len();
    let mut key = Vec::new();
    let mut loc = 0;
    let mut flow = 0usize;
    let mut guard = 0usize;
    while loc < bases.len() {
        if period == 0 {
            return Err(Error::Metric(
                "java.lang.ArithmeticException: / by zero".to_owned(),
            ));
        }
        let flow_base = flow_order[flow % period];
        if bases[loc] != flow_base && bases[loc] != b'N' {
            key.push(0);
            guard += 1;
            if guard > period {
                return Err(Error::Metric(format!(
                    "picard.PicardException: baseArrayToKey periodGuard tripped, on {}, \
                     flowOrder: {} This probably indicates the presence of a base (value) in \
                     the sequence that is not included in the provided flow order",
                    String::from_utf8_lossy(bases),
                    String::from_utf8_lossy(flow_order)
                )));
            }
        } else {
            let mut count = 0;
            while loc < bases.len() && (bases[loc] == flow_base || bases[loc] == b'N') {
                loc += 1;
                count += 1;
            }
            key.push(count);
            guard = 0;
        }
        if key.len() > max_len {
            return Ok(None);
        }
        flow += 1;
    }
    Ok(Some(key))
}
