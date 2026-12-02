//! Tests for `nesting`'s private reading of a road's refusal.

use super::*;

fn refused(reason: RejectReason) -> BoolError {
    // Built directly: `reject()` would record a raise in the reject census.
    BoolError::Rejected { reason, at: None }
}

/// **The ray road's refusals, read one way each** — the witness's circumstance or an error that is
/// not a witness's to absorb ([`combinatorics::ray_refusal`], which `named_point_in_face` reads too).
/// Every name the road raises.
#[test]
fn the_ray_roads_refusals_are_read_by_whose_they_are() {
    use RejectReason::*;
    let said = |r| Said::of_ray_error(refused(r));
    // A witness on the ring, one whose rays all graze, and one whose rays met a node or an arc
    // their plane cannot read: the next witness is the remedy.
    for r in [PointOnRing, NoClearRay, PierceVertexUnnamed] {
        assert!(matches!(said(r), Ok(Said::Abstain)), "{r:?}");
    }
    // A value a ray needed that could not be formed: the next witness too, and the arithmetic is
    // the name if none answers.
    assert!(matches!(said(WitnessNotRational), Ok(Said::Unformed)));
    // A ring that bounds nothing, names that do not chain: not a witness's circumstance.
    for r in [DegenerateRing, RingNaming] {
        assert!(
            matches!(said(r), Err(BoolError::Rejected { reason, .. }) if reason == r),
            "{r:?}"
        );
    }
}
