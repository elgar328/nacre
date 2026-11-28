//! The star round a ruling on the lateral's material side (`lateral_ends`).
use super::*;

/// The refusal a test cell nobody wrote answers with: a cell the star should not read.
const UNREAD: RejectReason = RejectReason::CylinderStagesDisagree;

/// `lateral_ends` under `Fuse`, each chord cell `(k, ccw)` that `cells` lists kept or not, every
/// other cell refusing — so a row also states which cells the star reads.
fn ends(
    inside: bool,
    chords: usize,
    halves: [bool; 2],
    cells: &[(usize, bool, bool)],
) -> Result<(bool, [Option<bool>; 2]), RejectReason> {
    lateral_ends(inside, chords, halves, BoolKind::Fuse, |k, ccw| {
        cells
            .iter()
            .find(|&&(c, w, _)| (c, w) == (k, ccw))
            .map(|&(.., kept)| (kept, false))
            .ok_or(UNREAD)
    })
}

/// Each row written out from the picture: the lateral ends exactly where a sector between its two
/// halves, on its material side, is not kept; each sector is read off the chords beside it in the
/// order round the ruling, from their sides facing it, and a cell no sector needs is not read.
#[test]
fn the_lateral_ends_where_a_sector_on_its_material_side_is_gone() {
    let (t, f) = (true, false);
    let (none, plus, minus, both) = ([f, f], [t, f], [f, t], [t, t]);
    // The sectors beyond the halves: none, kept, gone.
    const N: [Option<bool>; 2] = [None, None];
    let (k, g) = (Some(true), Some(false));
    type Row<'a> = (
        bool,
        usize,
        [bool; 2],
        &'a [(usize, bool, bool)],
        bool,
        [Option<bool>; 2],
    );
    let rows: [Row<'_>; 21] = [
        // Inside: nothing but chords, and the sectors beside the lateral are its own, unread.
        (t, 0, none, &[], f, N),
        (t, 1, none, &[], f, N),
        (t, 2, none, &[(0, t, t), (1, f, t)], f, N),
        (t, 2, none, &[(0, t, f), (1, f, f)], t, N),
        (
            t,
            3,
            none,
            &[(0, t, t), (1, f, t), (1, t, f), (2, f, f)],
            t,
            N,
        ),
        (
            t,
            3,
            none,
            &[(0, t, f), (1, f, f), (1, t, t), (2, f, t)],
            t,
            N,
        ),
        // Outside, no tangent half: the outer halves the same way.
        (f, 1, none, &[], f, N),
        (f, 2, none, &[(0, t, t), (1, f, t)], f, N),
        (f, 2, none, &[(0, t, f), (1, f, f)], t, N),
        // Outside, a tangent half: the sector beyond it lies between it and the outer half next
        // to it round the ruling — the last chord's counter-clockwise side beyond `+τ`, the first
        // chord's clockwise side beyond `−τ`.
        (f, 1, plus, &[(0, t, t)], f, [k, None]),
        (f, 1, plus, &[(0, t, f)], t, [g, None]),
        (f, 1, minus, &[(0, f, t)], f, [None, k]),
        (f, 1, minus, &[(0, f, f)], t, [None, g]),
        (f, 1, both, &[(0, t, t), (0, f, t)], f, [k, k]),
        (f, 1, both, &[(0, t, t), (0, f, f)], t, [k, g]),
        (
            f,
            2,
            both,
            &[(0, t, t), (1, f, t), (1, t, f), (0, f, t)],
            t,
            [g, k],
        ),
        (
            f,
            2,
            both,
            &[(0, t, t), (1, f, t), (1, t, t), (0, f, t)],
            f,
            [k, k],
        ),
        // Which chord: beyond `+τ` the last, beyond `−τ` the first — the other ends' cells on
        // those sides are not read.
        (f, 2, plus, &[(0, t, t), (1, f, t), (1, t, f)], t, [g, None]),
        (f, 2, plus, &[(0, t, t), (1, f, t), (1, t, t)], f, [k, None]),
        (
            f,
            2,
            minus,
            &[(0, t, t), (1, f, t), (0, f, f)],
            t,
            [None, g],
        ),
        (
            f,
            2,
            minus,
            &[(0, t, t), (1, f, t), (0, f, t)],
            f,
            [None, k],
        ),
    ];
    for (inside, chords, halves, cells, end, beyond) in rows {
        assert_eq!(
            ends(inside, chords, halves, cells),
            Ok((end, beyond)),
            "inside {inside}, {chords} chords, halves {halves:?}, cells {cells:?}"
        );
    }
}

/// Two chords stating one sector differently are labels written disagreeing — compared as the
/// cells' bits, not as what the boolean keeps of them — and the cells are read in the order's turn,
/// the first refusal stopping it.
#[test]
fn two_chords_stating_one_sector_apart_are_refused_in_the_orders_turn() {
    let (t, f) = (true, false);
    // Both keep under `Fuse`, and still disagree.
    let bits = lateral_ends(t, 2, [f, f], BoolKind::Fuse, |k, _| {
        Ok(if k == 0 { (t, f) } else { (t, t) })
    });
    assert_eq!(bits, Err(RejectReason::LabelConflict));
    // A disagreement between the first two chords comes before a cell further round that cannot
    // be read, and before the sector beyond `+τ`, which the order reads last.
    let conflict = Err(RejectReason::LabelConflict);
    assert_eq!(ends(f, 3, [f, f], &[(0, t, t), (1, f, f)]), conflict);
    assert_eq!(ends(f, 2, [t, f], &[(0, t, t), (1, f, f)]), conflict);
    // A cell that cannot be read before a disagreement further round is that cell's refusal.
    assert_eq!(ends(f, 3, [f, f], &[(1, t, t), (2, f, f)]), Err(UNREAD));
}
