//! **How often a polygon was read where the class chart could not have read it** — one row per
//! [`super::plane_polygon_side`] reading whose chart ([`super::Chart2dRat`]) is missing or whose
//! point or corner leaves `Rat` in it, so a fixture can say it reaches the readings the plane's own
//! coordinates exist for.
//!
//! **An instrument, so the file lives in the test tree and the module does not.**
//! [`crate::combinatorics`] mounts it with `#[path]` as `polygon_probe`, which is what keeps
//! `super::` here meaning that module — the file's place in the tree does not change what it
//! belongs to.

use crate::ledger::Ledger;

/// One entry per polygon reading the class chart could not have formed.
pub(crate) static CHARTLESS: Ledger<()> = Ledger::new();

/// Record the reading of `p` against `corners` on the plane of normal `n` if its chart coordinates
/// cannot be formed.
pub(crate) fn note(
    n: &[nacre_exact::Rat; 3],
    p: &[nacre_exact::Rat; 3],
    corners: &[[nacre_exact::Rat; 3]],
) {
    let formed = super::Chart2dRat::of_normal(n).is_some_and(|chart| {
        core::iter::once(p)
            .chain(corners)
            .all(|x| chart.project(x).is_some())
    });
    if !formed {
        CHARTLESS.push(());
    }
}

/// This test's chartless polygon readings so far.
pub(crate) fn chartless_mine() -> usize {
    CHARTLESS.mine_len()
}
