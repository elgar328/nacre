//! **The front door of the boolean.** Two live solids in, result solids out.
//!
//! This is the first stage, not the last: it validates, hands the operands to the arrangement
//! engine ([`crate::arrangement::boolean`]), and reports. The engine calls the **assembly**
//! ([`crate::assembly`]) when it has faces to build from, so the three read in the order they
//! run -- `boolean` -> `arrangement` -> `assembly`.

use crate::assembly::check_result_topology;
#[cfg(test)]
use crate::assembly::tess_census;
use crate::draft::BoolKind;
use crate::{BoolError, RejectReason, reject};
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
    if [a, b]
        .into_iter()
        .any(|s| meets_itself_on_two_cylinders(model, s))
    {
        return Err(surfacing(reject(RejectReason::CylinderPairEdge)));
    }
    // The arrangement engine (`arrangement`) is the sole boolean path: one per-plane-class 2D
    // arrangement handles transverse, coplanar-contact, coincident, contained and disjoint cases,
    // and cleans its own output (coplanar-face merge) so results are chainable.
    // **A rejected boolean leaves the live set as it found it** — every reject, not just the
    // topology one below. The engine retires the operands once the result is accepted, so a reject
    // raised after that point would otherwise hand back a model whose inputs had vanished. Restoring
    // here makes the rule hold no matter where inside the engine a reject is raised or added later.
    // (Orphaned result cells stay in the append-only arena, unreachable, as any superseded solid's
    // do — the arena is not restored and is not meant to be.)
    let snapshot = model.live_solids().to_vec();
    let (result, notes) = match crate::arrangement::boolean(model, kind, a, b) {
        Ok(v) => v,
        Err(e) => {
            model.restore_live(snapshot);
            return Err(surfacing(e));
        }
    };
    // Topological self-check on the assembled result (DNA: never return a malformed solid). Reject
    // rather than return. A valid result passes: the arrangement and the coplanar merge emit a face
    // that passes one vertex twice as one loop, the premise the pinch check reads loops under
    // (`nacre_topo::nonmanifold_vertices`) — a bored plate whose top ring passes a boss's corner on
    // the rim twice is read manifold (`a_crossing_on_a_segments_endpoint_is_inside_it`). The
    // traversal reads the topology stores directly (no adjacency rebuild, no coordinates).
    if let Some((t, at)) = check_result_topology(model, &result) {
        model.restore_live(snapshot);
        return Err(surfacing(match at {
            Some(w) => crate::reject_at(t, w),
            None => reject(t),
        }));
    }
    #[cfg(test)]
    tess_census::record(model);
    Ok((result, BoolReport::of(&notes)))
}

/// Does `solid` have an edge or a vertex where two of its cylinders meet
/// ([`RejectReason::CylinderPairEdge`])? A vertex says so by its definition: two side faces may share
/// a point and no edge there. An edge of two cylinders ends at such vertices, so it is told twice.
fn meets_itself_on_two_cylinders(model: &Model, solid: Handle<Solid>) -> bool {
    let cylinder = |h| matches!(model.surface(h), nacre_topo::Surface::Cylinder { .. });
    let of_two = |v| {
        matches!(
            model.vertex(v),
            nacre_topo::Vertex::CylinderPair { .. } | nacre_topo::Vertex::PairCurve { .. }
        )
    };
    any_edge(model, solid, |e| {
        let edge = model.edge(e);
        let [p, q] = edge.surfaces;
        (p != q && cylinder(p) && cylinder(q)) || edge.vertices.into_iter().any(of_two)
    })
}

/// Whether any edge of `solid` — every face of every shell, every loop — answers `hit`.
fn any_edge(
    model: &Model,
    solid: Handle<Solid>,
    hit: impl Fn(Handle<nacre_topo::Edge>) -> bool,
) -> bool {
    let sol = model.solid(solid);
    std::iter::once(&sol.outer)
        .chain(sol.cavities.iter())
        .flat_map(|&sh| model.shell(sh).faces.iter())
        .flat_map(|&fh| {
            let f = model.face(fh);
            std::iter::once(&f.outer).chain(f.inner.iter())
        })
        .flat_map(|lp| lp.half_edges.iter())
        .any(|he| hit(he.edge))
}

/// Record that `e` is leaving the kernel — the *surfaced* column of a test build's
/// `crate::reject_census`; a product build passes `e` through untouched.
///
/// Sits at the public entry points rather than at [`reject`] because those are two different
/// populations: guards are raised and swallowed (a retry tries the ring's next node), and only what
/// comes back here is something a caller ever sees. `InputNotLive` is not a
/// [`RejectReason`] — it is a caller mistake, not a guard — so it stays out of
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
