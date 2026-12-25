//! Going round the chart's events, asked directly.

use super::*;

/// **An arc from an event back to it goes once round**: over every event and every slab. One that
/// ends at another passes what is between, its ends included.
#[test]
fn an_arc_from_an_event_to_itself_goes_once_round() {
    for n in 1..5 {
        for at in 0..n {
            for e in 0..n {
                assert!(passes([at, at], e, n, false), "{at}, {e} of {n}");
                assert!(passes([at, at], e, n, true), "{at}, slab {e} of {n}");
            }
        }
    }
    let said = |ends, slab| [0, 1, 2, 3].map(|e| passes(ends, e, 4, slab));
    assert_eq!(said([1, 3], false), [false, true, true, true]);
    assert_eq!(said([1, 3], true), [false, true, true, false]);
    assert_eq!(said([3, 1], false), [true, true, false, true]);
    assert_eq!(said([3, 1], true), [true, false, false, true]);
}
