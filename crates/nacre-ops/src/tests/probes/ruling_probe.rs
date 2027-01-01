//! **What a lateral's rulings actually came out as** — their pieces' kinds, whether each got a
//! label and whether that label agrees with the cells' content, and a graze's stated side.
//! These are intermediates no face count shows directly; a reader holds them against the
//! fixture's own geometry, which names *which* ruling went wrong where a result would only say
//! that one did.
//!
//! **An instrument, so the file lives in the test tree and the module does not.**
//! [`crate::arrangement`] mounts it with `#[path]` as `ruling_probe`, which is what keeps `super::`
//! here meaning that module — the file's place in the tree does not change what it belongs to.

use super::SegKind;
use crate::ledger::Ledger;

/// The sentence the ruling label's postcondition panics with — one spelling, so a commuting
/// oracle `KNOWN` entry can name the site by the same constant the `assert` prints.
pub(crate) const WRONG_SIDE: &str = "the ruling label took the wrong side of the wall";

/// One entry per ruling a cycle grazed, in emission order: the kinds of its pieces, beside
/// the cylinder's origin and the ruling's first and last station — so a reader can tell one of
/// its own fixtures from another (a panel's ruling is one graze, a chain's a transversal then a
/// graze).
pub(crate) static CARVED: Ledger<Carved> = Ledger::new();

#[derive(Clone, Debug)]
pub(crate) struct Carved {
    pub origin: [f64; 3],
    pub span: [f64; 2],
    pub kinds: Vec<SegKind>,
}

/// **The ruling label's postcondition, one entry per ruling piece**.
///
/// **A second, independent description of the side the derivation picked.**
/// [`super::ruling_interior_is_even`] derives it from `side · κ · frame_sign`; the check asks the *content*
/// instead — on the side of the surface the lateral's material lies (inside for a boss,
/// outside for a bore or a notch: `MergedRuling::orient`) its own solid has material, and on
/// the other side it does not.
/// The two share no step, so a disagreement is real. (`ArcLabels`' doc set its own side by
/// this same content rule, measured.)
///
/// `Some(true)` the two agree · `Some(false)` they contradict · `None` the content does not
/// distinguish, so the check is **blind** there and only the derivation speaks. A boss whose
/// own plate surrounds it is exactly such a case, which is why this is recorded rather than
/// asserted.
pub(crate) static SIDE_CHECK: Ledger<Option<bool>> = Ledger::new();

/// One entry per ruling piece: whether it got a label at all (a class without a world sense declines).
pub(crate) static LABELLED: Ledger<bool> = Ledger::new();

/// One entry per graze: the stated `body_above`, beside the **realized** stored normal of the
/// wall class it is stated against.
///
/// A flipped `body_above` is caught downstream too (the tests of the booleans it feeds fail); this
/// says which side was stated, against the fixture's own geometry: the buried half of the boss
/// lies at `y < 0` of the wall, so the face is on the stored-normal side exactly when that
/// normal points at `−y`.
/// Beside them the cylinder's origin and the run's stations, the fixture's identity.
pub(crate) static GRAZE_SIDE: Ledger<GrazeSide> = Ledger::new();

#[derive(Clone, Copy, Debug)]
pub(crate) struct GrazeSide {
    /// Whether the cycle whose run this is is an inner loop — a hole's face lies on one side of
    /// the wall, a panel's on the other, so a reader must say which it is asking about.
    pub inner: bool,
    pub body_above: bool,
    /// The realized stored normal's `y` component of the wall class.
    pub ny: f64,
    pub origin: [f64; 3],
    pub span: [f64; 2],
}

/// A station's height on its ruling as the fixtures read it — the axis parameter of the circle its
/// section is, `NaN` for a section that is no circle (an ellipse has no one height) or a point no
/// section places. The fixtures' own identity, read beside the entries above.
pub(crate) fn height<N: crate::planes::WorldNum>(
    jd: &crate::tolerant::Judge<'_, crate::planes::WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    n: crate::combinatorics::NodeId,
) -> f64 {
    crate::combinatorics::section_of(jd, def, n)
        .filter(|w| {
            crate::planes::class_carries_circle(&[0, 1, 2].map(|i| w[i].clone()), &def.dir())
        })
        .and_then(|w| crate::planes::axis_param_of_plane(&w, def))
        .map_or(f64::NAN, |t| t.to_f64())
}
