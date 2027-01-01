//! **The front door of the boolean.** Two live solids in, result solids out.
//!
//! This is the first stage, not the last: it validates, hands the operands to the arrangement
//! engine ([`crate::arrangement::boolean`]), and reports. The engine calls the **assembly**
//! ([`crate::assembly`]) when it has faces to build from, so the three read in the order they
//! run -- `boolean` -> `arrangement` -> `assembly`.

use crate::BoolError;
#[cfg(test)]
use crate::assembly::tess_census;
use crate::draft::BoolKind;
use nacre_exact::Mag;
use nacre_judge::Decision;
use nacre_judge::predicate::{Evidence, Notes, Site};
use nacre_store::Handle;
use nacre_topo::{Model, Solid};
/// Boolean of two live solids.
///
/// **Coverage:** solids bounded by planes and cylinders, in transverse, coplanar-contact,
/// coincident, contained and disjoint arrangements; coplanar faces of the result are merged, so a
/// result is a valid operand of the next boolean. Anything it cannot resolve is rejected with
/// [`BoolError`] — never a silent wrong answer.
///
/// A rejected boolean leaves the live solids as they were; cells it built before refusing stay in
/// the append-only arena ([`replay`](crate::replay) says what that means for a log).
// The honest-reject strategy (overview's DNA): all three kinds go through the single
// per-plane-class arrangement engine, which handles every case above in one path and cleans its
// own output. The result is computed in local structures and pushed only after every degeneracy
// check passes; the live-solid set is restored on a late refusal.
pub fn boolean(
    model: &mut Model,
    kind: BoolKind,
    a: Handle<Solid>,
    b: Handle<Solid>,
) -> Result<Vec<Handle<Solid>>, BoolError> {
    boolean_with_report(model, kind, a, b).map(|(solids, _)| solids)
}

/// [`boolean`], and **what the kernel had to assume to get there** — see [`BoolReport`].
// A parallel entry point rather than a wider return type: the report is wanted by roughly one
// caller in thirty, and changing `boolean`'s signature would rewrite every other one for nothing.
pub fn boolean_with_report(
    model: &mut Model,
    kind: BoolKind,
    a: Handle<Solid>,
    b: Handle<Solid>,
) -> Result<(Vec<Handle<Solid>>, BoolReport), BoolError> {
    if !model.is_live(a) || !model.is_live(b) {
        return Err(BoolError::InputNotLive);
    }
    // The arrangement engine (`arrangement`) is the sole boolean path: one per-plane-class 2D
    // arrangement handles transverse, coplanar-contact, coincident, contained and disjoint cases,
    // and cleans its own output (coplanar-face merge) so results are chainable.
    // It checks what it built and, on a refusal, leaves the live set as it found it.
    let (result, notes) = crate::arrangement::boolean(model, kind, a, b).map_err(surfacing)?;
    #[cfg(test)]
    tess_census::record(model);
    Ok((result, BoolReport::of(&notes)))
}

/// Record that `e` is leaving the kernel — the *surfaced* column of a test build's
/// `crate::reject_census`; a product build passes `e` through untouched.
///
/// Sits at the public entry points rather than at [`crate::reject`] because those are two different
/// populations: a guard raised in a count that is made again in the other number
/// (`arrangement::boolean`) is raised and not seen, and only what comes back here is something a
/// caller ever sees. `InputNotLive` is not a
/// [`RejectReason`](crate::RejectReason) — it is a caller mistake, not a guard — so it stays out of
/// the census.
fn surfacing(e: BoolError) -> BoolError {
    #[cfg(any(test, feature = "test-util"))]
    if let BoolError::Rejected { reason, .. } = e {
        crate::reject_census::surfaced(reason);
    }
    e
}

/// **What the boolean had to take on faith**, so a user can see it and act on it.
///
/// Rotated geometry often has no exact zero the kernel can reach: a plane through turned points
/// can meet another at coordinates no finite precision writes down, so "these two faces are the
/// same plane" may be *proved only to within a distance*. The kernel decides such a question by
/// proving the separation is below the coincidence limit — and then this says which questions
/// those were and how close the closest call came.
///
/// **It is a diagnosis, not a prompt.** Nothing here asks the user to choose; the choice was made
/// on evidence and the evidence is here. What it is *for* is noticing an unintended coincidence —
/// two features that met because a dimension made them meet — and going back to fix the design,
/// which is a thing only the author of the model can do.
#[derive(Clone, Debug, Default)]
pub struct BoolReport {
    /// **Planes taken as one plane on toleranced evidence — first, because everything else follows
    /// from them.** A merge decided here changes which planes exist before a single vertex is
    /// computed, so a surprise in this list explains surprises everywhere else.
    pub merges: Vec<Evidence>,
    /// How many questions were answered by a proved coincidence rather than a proved sign.
    pub coincidences: usize,
    /// The closest call: the coincidence with the **widest** bound, the one nearest to having
    /// been wrong. `None` when nothing was assumed at all — an axis-aligned model, typically,
    /// where every question has an exact answer.
    pub loosest: Option<Evidence>,
}

impl BoolReport {
    fn of(notes: &Notes) -> BoolReport {
        let all = notes.sorted();
        BoolReport {
            merges: all
                .iter()
                .filter(|e| matches!(e.site, Site::PlanesCoplanar { .. }))
                .copied()
                .collect(),
            coincidences: all
                .iter()
                .filter(|e| matches!(e.outcome, Decision::Coincident { .. }))
                .count(),
            // Widest by `Mag`'s order; a tie keeps the first in sorted order, so the answer does not
            // depend on the schedule.
            loosest: all
                .iter()
                .fold(None, |best: Option<(Evidence, Mag)>, e| {
                    match (e.outcome, best) {
                        (Decision::Coincident { within }, Some((_, b))) if !b.lt(within) => best,
                        (Decision::Coincident { within }, _) => Some((*e, within)),
                        _ => best,
                    }
                })
                .map(|(e, _)| e),
        }
    }
}

#[cfg(test)]
#[path = "tests/boolean.rs"]
mod tests;
