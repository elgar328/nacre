//! The star round a ruling on the lateral's material side (`lateral_ends`).
use super::*;

/// `(inside, chords, between, beyond)` and whether the lateral ends there, each written out from
/// the picture: the lateral ends exactly where a sector between its two halves, on its material
/// side, is not kept.
#[test]
fn the_lateral_ends_where_a_sector_on_its_material_side_is_gone() {
    let (kept, gone, none) = (Some(true), Some(false), None);
    type Row<'a> = (bool, usize, &'a [bool], [Option<bool>; 2], bool);
    let rows: [Row<'_>; 17] = [
        // Inside: nothing but chords, and the sectors beside the lateral are its own.
        (true, 0, &[], [none, none], false),
        (true, 1, &[], [none, none], false),
        (true, 2, &[true], [none, none], false),
        (true, 2, &[false], [none, none], true),
        (true, 3, &[true, false], [none, none], true),
        (true, 3, &[false, true], [none, none], true),
        // Outside, no tangent half: the outer halves the same way.
        (false, 1, &[], [none, none], false),
        (false, 2, &[true], [none, none], false),
        (false, 2, &[false], [none, none], true),
        // Outside, a tangent half: the sector beyond it lies between it and the outer halves.
        (false, 1, &[], [kept, none], false),
        (false, 1, &[], [gone, none], true),
        (false, 1, &[], [none, kept], false),
        (false, 1, &[], [none, gone], true),
        (false, 1, &[], [kept, kept], false),
        (false, 1, &[], [kept, gone], true),
        (false, 2, &[true], [gone, kept], true),
        (false, 2, &[true], [kept, kept], false),
    ];
    for (inside, chords, between, beyond, ends) in rows {
        assert_eq!(
            lateral_ends(inside, chords, between, beyond),
            Ok(ends),
            "inside {inside}, {chords} chords, between {between:?}, beyond {beyond:?}"
        );
    }
}
