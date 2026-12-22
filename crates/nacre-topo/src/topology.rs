//! b-rep topology cells.
//!
//! Every cell references exact geometry only by `Handle` — the topology never
//! looks at coordinates. Identity is by `Handle`, so a cell derives `Eq`/`Hash` only
//! when every field is a handle or a flag; anything that could transitively hold an
//! `f64` gets `PartialEq` for tests only. (No cell holds one today — the coordinate
//! is a cache — but the rule is about what a cell is *allowed* to hold.)

use crate::{Orientation, Surface, Vertex};
use nacre_store::Handle;

/// A 1-cell: a segment of the carriers' intersection, trimmed by its two endpoint vertices.
/// The realized curve is a cache beside the store (`Model::edge_cache`), not a field — the
/// carriers, the piece and the endpoints decide it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edge {
    /// **The two surfaces whose faces this edge bounds** — the carriers.
    ///
    /// Not derivable from the endpoints' surface triples: where four planes pass through one
    /// point, the triples' intersection can name a plane the edge does *not* ride — silently.
    /// Every producer states the pair from the faces it is building, never derives it.
    ///
    /// Nor is it "every plane containing the line": where three planes share a LINE, a third plane
    /// legitimately contains the edge without bounding it here. The pair is the *adjacency* answer:
    /// the two faces that use the edge.
    ///
    /// Stored in ascending handle-index order — the pair is a set, not a sequence. The two entries
    /// are two surfaces: an edge separates two faces' surfaces, and no edge separates a surface from
    /// itself — a cylinder's lateral is bounded by its rims, with no seam edge
    /// (the model refuses a pair that is one cylinder, `validate` flags any self-pair).
    // The first is the four-plane concurrency trap, the second the resolved four-plane concurrency;
    // measured, each side's arrangement named that third plane as its wall.
    // The four-plane trap is told in `nacre-ops`' `RingEdge`/`Ring.walls` doc.
    pub surfaces: [Handle<Surface>; 2],
    /// Endpoint vertices — the boundary (never optional).
    ///
    /// A closed **solid**'s circular rim carries one vertex and is `[v, v]` (start == end) — its
    /// seam vertex, or the one point where the rim was cut (a tangency, a corner resting on it) —
    /// so the b-rep stays a valid CW-complex. A standalone full circle
    /// with no seam would be a wireframe/open-shell element, which the kernel does not model, so the
    /// type has no spelling for it: it says what the kernel requires.
    // Wireframe and open shells are a v1 non-goal.
    pub vertices: [Handle<Vertex>; 2],
    /// Which piece of the carriers' intersection this is, where that has several the endpoints
    /// cannot tell apart.
    pub piece: EdgePiece,
}

/// **Which piece of its carriers' intersection an [`Edge`] is on.**
///
/// Two planes meet in one line and a plane meets a cylinder in one circle or ellipse, or in rulings
/// an endpoint tells apart, so there the carriers and the endpoints say everything. Two cylinders
/// whose axes are not parallel meet in a curve of several smooth pieces, and a closed piece's one
/// vertex — or two points where the curve crosses itself — does not say which.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EdgePiece {
    /// The carriers and the endpoints say it: every edge but one on two cylinders whose axes are
    /// not parallel.
    Only,
    /// The `place`-th smooth piece of the curve two cylinders share, in the order the pieces stand
    /// in about one of the two — `surfaces[0]`, or `surfaces[1]` where `about_second`.
    ///
    /// The edge is the stretch from `vertices[0]` to `vertices[1]` the way the piece runs. On a
    /// closed piece the two orders of two vertices are each other's remainder, and `[v, v]` is the
    /// whole piece. The order reads only the two statements, so moving the solid keeps the place.
    Of {
        /// Whether the pieces are counted about `surfaces[1]`.
        about_second: bool,
        /// The piece's place among them.
        place: u8,
    },
}

impl EdgePiece {
    /// The two cylinders in the order the piece is counted in, first the one it is counted about;
    /// `None` for a piece that is not counted.
    pub(crate) fn read_about(self, surfaces: [Handle<Surface>; 2]) -> Option<[Handle<Surface>; 2]> {
        let [a, b] = surfaces;
        match self {
            EdgePiece::Only => None,
            EdgePiece::Of { about_second, .. } => Some(if about_second { [b, a] } else { [a, b] }),
        }
    }
}

/// **Why an edge's curve does not derive** ([`crate::Model::derive_edge_curve`]) — one name per
/// cause, so a caller can say which promise broke.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub enum EdgeDecline {
    /// A straight edge (two planes, or a ruling) whose endpoints are one point: zero length.
    Coincident,
    /// Two carriers with a cylinder among them whose truths cannot be placed in one frame, so how
    /// they stand to each other is not stated; or an end of a stretch of two cylinders' curve that
    /// is not read in the frame the two are.
    Unstated,
    /// Two cylinders whose axes are not parallel and no piece of their curve named
    /// ([`EdgePiece`]), or one cylinder stated twice, a surface separated from itself. Two
    /// cylinders on parallel axes meet on a ruling, which is a line.
    TwoCylinders,
    /// The piece named is none of the carriers' curve, or it does not run from the first end to
    /// the second.
    NoPiece,
    /// The truth states a curve, but the caches' numbers could not build it: a rim with no centre
    /// or no radius, or on an oblique plane whose numbers cannot say its tilt; or a stretch of two
    /// cylinders' curve whose axes have no `f64` cross product, or whose numbers cannot be told
    /// from a singular pair's.
    Degenerate,
}

impl std::fmt::Display for EdgeDecline {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Coincident => "the straight edge's endpoints are one point",
            Self::Unstated => "the edge's carriers and its ends cannot be read in one frame",
            Self::TwoCylinders => {
                "the edge's carriers are one cylinder twice, or two with no piece of their curve named"
            }
            Self::NoPiece => "the edge's piece does not run between its endpoints",
            Self::Degenerate => "the curve's cache could not be built",
        })
    }
}

impl std::error::Error for EdgeDecline {}

impl Edge {
    /// The carrier pair in its stored (canonical, ascending handle-index) order — the pair is
    /// a set, and one spelling keeps `==` on edges meaningful.
    pub fn carrier_pair(a: Handle<Surface>, b: Handle<Surface>) -> [Handle<Surface>; 2] {
        if b.index() < a.index() {
            [b, a]
        } else {
            [a, b]
        }
    }

    /// The carriers `stated` in their stored order ([`Edge::carrier_pair`]) and `piece`, named over
    /// `stated`, named over that order — the one place a piece's name turns with its carriers.
    pub(crate) fn stored(
        stated: [Handle<Surface>; 2],
        piece: EdgePiece,
    ) -> ([Handle<Surface>; 2], EdgePiece) {
        let surfaces = Edge::carrier_pair(stated[0], stated[1]);
        let piece = match piece {
            EdgePiece::Of {
                about_second,
                place,
            } if surfaces != stated => EdgePiece::Of {
                about_second: !about_second,
                place,
            },
            piece => piece,
        };
        (surfaces, piece)
    }
}

/// A directed use of a shared [`Edge`] inside a [`Loop`].
///
/// `forward == true` traverses the edge start→end (`vertices[0]` → `vertices[1]`);
/// `false` traverses it in reverse.
///
/// **A closed rim starts where it ends**, so those vertices settle nothing for it:
/// there, `forward` reads as *along the curve's own parameterization* — CCW about the
/// circle's normal, which is the cylinder's axis direction. That is the only reading
/// available and the one every producer writes (a bottom cap's rim is `false`, and its
/// face states `−axis` as its outward). `validate`'s face-orientation check is what
/// holds producers to it.
///
/// Which of the edge's two ends it leaves by and arrives by is [`HalfEdge::end_slots`]; the
/// vertices there are [`Model::he_ends`](crate::Model::he_ends).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct HalfEdge {
    pub edge: Handle<Edge>,
    pub forward: bool,
}

impl HalfEdge {
    /// The slots of its edge's `vertices` this use leaves by and arrives by, `[start, end]`:
    /// `[0, 1]` forward, `[1, 0]` back. A closed rim `[v, v]` still has two ends, told apart by
    /// slot, not by vertex.
    #[inline]
    pub fn end_slots(self) -> [usize; 2] {
        [usize::from(!self.forward), usize::from(self.forward)]
    }
}

/// A closed cycle of half-edges bounding (part of) a face.
#[derive(Clone, Debug, PartialEq)]
pub struct Loop {
    pub half_edges: Vec<HalfEdge>,
}

/// A 2-cell: a surface patch bounded by one outer loop and zero+ inner loops
/// (holes). `orientation` says whether the face uses the surface normal as-is
/// (`Forward`) or flipped (`Reversed`).
#[derive(Clone, Debug, PartialEq)]
pub struct Face {
    pub surface: Handle<Surface>,
    pub outer: Loop,
    pub inner: Vec<Loop>,
    pub orientation: Orientation,
}

/// A closed set of faces forming one connected boundary surface.
#[derive(Clone, Debug, PartialEq)]
pub struct Shell {
    pub faces: Vec<Handle<Face>>,
}

/// A volume = one outer shell plus zero+ inner cavity shells.
#[derive(Clone, Debug, PartialEq)]
pub struct Solid {
    pub outer: Handle<Shell>,
    pub cavities: Vec<Handle<Shell>>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Model, PointCache};
    use nacre_math::Point3;

    #[test]
    fn cells_round_trip_their_fields() {
        let mut m = Model::new();
        let seeds = crate::Vertex::ThreePlane([
            m.seeded_plane(nacre_exact::Axis::Z),
            m.seeded_plane(nacre_exact::Axis::X),
            m.seeded_plane(nacre_exact::Axis::Y),
        ]);
        let v0 = m.push_vertex(
            seeds,
            PointCache::Unrealized {
                value: Point3::origin(),
            },
        );
        let v1 = m.push_vertex(
            seeds,
            PointCache::Unrealized {
                value: Point3::from_array([1.0, 0.0, 0.0]),
            },
        );
        let r = nacre_exact::Rat::from_int;
        let sa = m.push_plane_unregistered(
            nacre_geom::Plane::from_point_normal(
                Point3::origin(),
                nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
            )
            .unwrap(),
            [[r(0); 3], [r(1), r(0), r(0)], [r(0), r(1), r(0)]],
            Orientation::Forward,
        );
        let sb = m.push_plane_unregistered(
            nacre_geom::Plane::from_point_normal(
                Point3::origin(),
                nacre_math::Vector3::from_array([0.0, 1.0, 0.0]),
            )
            .unwrap(),
            // `x̂ × ẑ = −ŷ`, against the `+y` cache.
            [[r(0); 3], [r(1), r(0), r(0)], [r(0), r(0), r(1)]],
            Orientation::Reversed,
        );
        let e = m
            .push_edge([sb, sa], [v0, v1], EdgePiece::Only, |_| {
                crate::EdgeGiven::NONE
            })
            .expect("distinct endpoints");

        let stored = *m.edge(e);
        assert_eq!(stored.surfaces, [sa, sb], "stored ascending");
        assert_eq!(stored.vertices, [v0, v1]);
        assert_eq!(stored.piece, EdgePiece::Only);

        // A piece names the carrier its place is counted about, whichever way round they are stated.
        for about_second in [false, true] {
            let of = |about_second| EdgePiece::Of {
                about_second,
                place: 1,
            };
            assert_eq!(
                Edge::stored([sa, sb], of(about_second)),
                ([sa, sb], of(about_second))
            );
            assert_eq!(
                Edge::stored([sb, sa], of(about_second)),
                ([sa, sb], of(!about_second))
            );
        }
        assert_eq!(
            Edge::stored([sb, sa], EdgePiece::Only),
            ([sa, sb], EdgePiece::Only)
        );

        // HalfEdge is Copy + Eq + Hash (Handle + bool only).
        let he = HalfEdge {
            edge: e,
            forward: true,
        };
        let he_same = HalfEdge {
            edge: e,
            forward: true,
        };
        assert_eq!(he, he_same);
        let lp = Loop {
            half_edges: vec![he],
        };
        assert!(lp.half_edges[0].forward);
    }
}
