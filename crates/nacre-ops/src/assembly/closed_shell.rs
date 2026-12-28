//! **The closed-shell guard** — every edge the result will weld is used exactly twice
//! ([`closed_shell_reject`]), asked of the faces before any handle is minted.

use super::*;

/// **One weld of the result, as the minting will make it** — within a group, a ring edge by its
/// node-space identity ([`NodeEdge`], the key the edge welding reads), a whole circle by its
/// cylinder and plane (the rim table's key), or a closed piece of two cylinders' curve by its name.
/// One weld is one minted edge. A piece a ring walks between two nodes is the ring's edge
/// ([`NodeEdge::Piece`]): a face that holds a piece as a closed bound and one that walks it in a
/// ring mint two edges, each used once here.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Weld {
    Rim { cyl: usize, plane: usize },
    Piece(PieceName),
    Edge(NodeEdge),
}

/// **A 2-manifold b-rep uses every edge exactly twice** — once from each of the two faces that
/// share it. A use count above two is a *pinch*: the two bodies meet exactly along that edge, and
/// no 2-manifold solid contains it (the edge twin of `NonManifoldVertex`) — `NonManifoldResultEdge`.
/// A count of one is a *dangling* edge — the assembly dropped a face, which is ours to fix, not the
/// input's — `OpenResultShell`. Without it the caller would receive a silently invalid solid:
/// `boolean` never runs `validate` on its own output.
///
/// Counted on the welds the minting will make (`group_of` the faces' groups — two result solids
/// never share an edge), so it is exact and coordinate-free, and asked **before** a handle is
/// minted, like every whole-result judgement: a refusal leaves the arena as it found it, and the
/// face-bounds arm ([`face_bounds_meet`]) asks only a shell this passes. A lateral's slit — a
/// ruling piece its face walks out and back, the line the other faces round it use too — is four uses
/// of one edge here (`cyl_chart::regions` spells it so).
///
/// The witness is the offending weld the minting would make first, not a hash map's first hit:
/// the rims and the closed pieces (in face order), then each face's holes and then its outer bound,
/// edge by edge — the edge as its first face runs it, an arc from its `from` end. A rim and a
/// closed piece have no node to name them by.
///
/// Before any count, each whole circle is asked whether it can be one weld at all: a circle its
/// solid still cuts (`cut`, [`crate::draft::HeldRims::cut_per_group`]) — one of that solid's faces
/// on its plane holds one of its nodes — cannot bound it as a whole, so a face that holds it whole
/// is the split and the faces disagreeing, named as that (`CylinderStagesDisagree`), not as the
/// open shell the mismatch would count.
pub(super) fn closed_shell_reject(
    faces: &[LocalFace],
    group_of: &[usize],
    cut: &HashSet<(usize, usize, usize)>,
    pt: &NodeReach,
) -> Result<(), BoolError> {
    // Each weld of a group: where it first appears in the minting order with its ends as first
    // run, and its use count.
    type Key = (usize, Weld);
    type Ends = Option<[NodeId; 2]>;
    let mut first: HashMap<Key, (usize, Ends)> = HashMap::new();
    let mut uses: HashMap<Key, usize> = HashMap::new();
    let mut seen = |key: Key, ends: Ends| {
        let n = first.len();
        first.entry(key).or_insert((n, ends));
    };
    for (fi, lf) in faces.iter().enumerate() {
        let g = group_of[fi];
        for b in std::iter::once(&lf.outer).chain(&lf.inner) {
            match b.on(lf.surf)? {
                FaceBound::Ring(_) => {}
                FaceBound::Piece { name, .. } => seen((g, Weld::Piece(name)), None),
                FaceBound::Cap { cyl, plane } | FaceBound::Rim { cyl, plane, .. } => {
                    if cut.contains(&(g, cyl, plane)) {
                        return Err(reject(RejectReason::CylinderStagesDisagree));
                    }
                    seen((g, Weld::Rim { cyl, plane }), None);
                }
            }
        }
    }
    for (fi, lf) in faces.iter().enumerate() {
        let g = group_of[fi];
        for b in lf.inner.iter().chain(std::iter::once(&lf.outer)) {
            match b.on(lf.surf)? {
                FaceBound::Ring(r) => {
                    let k = r.nodes.len();
                    for t in 0..k {
                        let edge = NodeEdge::of(r, t);
                        let ends = match edge {
                            NodeEdge::Arc { from, to, .. } => [from, to],
                            NodeEdge::Line(_) | NodeEdge::Piece(_) => {
                                [r.nodes[t], r.nodes[(t + 1) % k]]
                            }
                        };
                        let key = (g, Weld::Edge(edge));
                        seen(key, Some(ends));
                        *uses.entry(key).or_default() += 1;
                    }
                }
                FaceBound::Piece { name, .. } => {
                    *uses.entry((g, Weld::Piece(name))).or_default() += 1;
                }
                FaceBound::Cap { cyl, plane } | FaceBound::Rim { cyl, plane, .. } => {
                    *uses.entry((g, Weld::Rim { cyl, plane })).or_default() += 1;
                }
            }
        }
    }
    if let Some(&(_, ends)) = uses
        .iter()
        .filter(|&(_, &n)| n > 2)
        .map(|(key, _)| &first[key])
        .min_by_key(|(at, _)| *at)
    {
        return Err(match ends.and_then(|e| pt.witness_segment(e)) {
            Some(at) => crate::reject_at(RejectReason::NonManifoldResultEdge, at),
            None => reject(RejectReason::NonManifoldResultEdge),
        });
    }
    if uses.values().any(|&n| n != 2) {
        return Err(reject(RejectReason::OpenResultShell));
    }
    Ok(())
}
