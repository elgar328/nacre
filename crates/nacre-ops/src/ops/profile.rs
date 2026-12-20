use super::*;
/// One closed ring of a [`Profile2d`], stored as its truth: its vertices and the step
/// leaving each — straight to the next vertex, or an arc around a stated centre ([`Edge2d`]).
/// `edges[i]` runs `vertices[i] → vertices[(i + 1) % n]`. Built by `Ring2d::new` (a stated ring,
/// checked), by `Ring2d::circle`, or by the polygon doors; the fields are private so nothing
/// bypasses them.
///
/// The coordinates are stated numbers ([`NumDef`]). A drawn ring's are what the author's decimals
/// *spelled* (`Rat::from_decimal`), not the f64s that carried them — the same truth/cache split
/// every dimension in the kernel gets — and a ring may state radicals: a circle about `(√2, 1)`
/// is a ring like any other. A computed coordinate (an arc's far end) is computed exactly and
/// never rounds through f64.
///
/// **Normal form.** A vertex strictly mid-run on a straight edge is
/// dissolved — its two walls would be one plane, so the corner it names has no three-plane
/// definition, and deleting it changes no geometry. Two adjacent arcs of one circle in one
/// direction are one arc — their meeting vertex names no corner either: a pair of fillets that ate
/// their whole edge is a half circle, two half circles are the circle. One vertex with one arc is a
/// whole circle, and that vertex is its seam.
// `Edge2d` is `nacre-geom`'s vocabulary, which is also what its predicates read.
#[derive(Clone, Debug)]
pub struct Ring2d {
    vertices: Vec<[NumDef; 2]>,
    edges: Vec<Edge2d>,
}

/// The equality of statements: the same steps, with every number written alike. A ring that
/// draws the same curve from other spellings (`√8` for `2√2`) is another ring — what a recorded
/// operation is compared by.
impl PartialEq for Ring2d {
    fn eq(&self, o: &Ring2d) -> bool {
        self.vertices.len() == o.vertices.len()
            && self.edges == o.edges
            && self
                .vertices
                .iter()
                .zip(&o.vertices)
                .all(|(a, b)| a[0].same_statement(&b[0]) && a[1].same_statement(&b[1]))
    }
}

/// One step of a ring read in `Rat` — [`Ring2d::in_rat`].
#[cfg(test)]
#[derive(Clone, Copy, Debug)]
pub(crate) enum RatStep {
    Line,
    Arc {
        center: [Rat; 2],
        r2: Rat,
        ccw: bool,
    },
}

impl Ring2d {
    /// A polygon ring, in normal form.
    pub(crate) fn polygon(points: Vec<[Rat; 2]>) -> Ring2d {
        let n = points.len();
        Ring2d::normalized(
            points.into_iter().map(stated_point).collect(),
            vec![Edge2d::Line; n],
        )
    }

    /// The normal form of `edges[i]: vertices[i] → vertices[i + 1]` — see the type doc. Runs to a
    /// fixpoint; each pass removes at most one vertex, and a ring of one or two vertices is left
    /// for [`Profile2d::check`] to judge (one vertex with an arc is a whole circle).
    ///
    /// What makes a vertex flat is a fact about values: three collinear points, or two arcs of
    /// one circle however its centre and radius are written.
    pub(crate) fn normalized(mut vertices: Vec<[NumDef; 2]>, mut edges: Vec<Edge2d>) -> Ring2d {
        debug_assert_eq!(vertices.len(), edges.len(), "one step leaves each vertex");
        loop {
            let n = vertices.len();
            if n < 2 {
                break;
            }
            let mut dropped = false;
            // Later vertices first, the wrap-around pair last, so the ring keeps its first vertex
            // whenever it can (two half circles merge into the circle seamed at the first).
            for k in (1..n).chain(std::iter::once(0)) {
                let prev = (k + n - 1) % n;
                let next = (k + 1) % n;
                let flat = match (&edges[prev], &edges[k]) {
                    (Edge2d::Line, Edge2d::Line) => {
                        n >= 3 && flat_corner_stated(&vertices[prev], &vertices[k], &vertices[next])
                    }
                    (
                        Edge2d::Arc {
                            center: c1,
                            r2: r1,
                            ccw: w1,
                        },
                        Edge2d::Arc {
                            center: c2,
                            r2,
                            ccw: w2,
                        },
                    ) => w1 == w2 && r1.cmp_value(r2).is_eq() && same_point(c1, c2),
                    _ => false,
                };
                if flat {
                    // The step arriving at `k` runs on to `next`; the vertex and the step that
                    // left it go.
                    vertices.remove(k);
                    edges.remove(k);
                    dropped = true;
                    break;
                }
            }
            if !dropped {
                break;
            }
        }
        Ring2d { vertices, edges }
    }

    /// The ring's vertices as stated: a number of a drawn ring is a rational
    /// ([`NumDef::as_rat`]), and a ring may state radicals.
    pub fn vertices(&self) -> &[[NumDef; 2]] {
        &self.vertices
    }

    /// The ring in `Rat` — its vertices and steps — or the first step that states a number `Rat`
    /// does not hold (its own vertex, or its arc's centre or squared radius). A test's reading of
    /// a drawn ring.
    #[cfg(test)]
    pub(crate) fn in_rat(&self) -> Result<(Vec<[Rat; 2]>, Vec<RatStep>), usize> {
        let point = |p: &[NumDef; 2]| Some([p[0].as_rat()?.narrow()?, p[1].as_rat()?.narrow()?]);
        let step = |i: usize| -> Option<([Rat; 2], RatStep)> {
            let seg = match &self.edges[i] {
                Edge2d::Line => RatStep::Line,
                Edge2d::Arc { center, r2, ccw } => RatStep::Arc {
                    center: point(center)?,
                    r2: r2.as_rat()?.narrow()?,
                    ccw: *ccw,
                },
            };
            Some((point(&self.vertices[i])?, seg))
        };
        (0..self.len())
            .map(|i| step(i).ok_or(i))
            .collect::<Result<Vec<_>, _>>()
            .map(|v| v.into_iter().unzip())
    }

    pub fn edges(&self) -> &[Edge2d] {
        &self.edges
    }

    pub fn len(&self) -> usize {
        self.vertices.len()
    }

    pub fn is_empty(&self) -> bool {
        self.vertices.is_empty()
    }

    /// Straight steps only.
    pub fn is_polygon(&self) -> bool {
        self.edges.iter().all(|s| matches!(s, Edge2d::Line))
    }

    /// **Which way the ring runs**, exactly: `Positive` is counter-clockwise (`+x → +y`) — the
    /// signed-area question over straight steps and quarter-turn arcs, answered by
    /// [`nacre_exact::winding_sign_quarter_arcs_stated`] on the profile's own coordinates (the
    /// author's numbers, not a lifted frame's widths). `None` for an arc that is not a
    /// quarter-turn multiple — which [`refuse_non_quarter_arcs`] names before the builder asks —
    /// and for that function's cost alarm. A `None` reaches `prism_rings_in` and is refused as
    /// `PlaneWithoutExactForm`.
    pub(crate) fn winding_sign(&self) -> Option<nacre_exact::Orient> {
        let n = self.vertices.len();
        let (mut lines, mut arcs) = (Vec::new(), Vec::new());
        for i in 0..n {
            let (s0, e0) = (&self.vertices[i], &self.vertices[(i + 1) % n]);
            match &self.edges[i] {
                Edge2d::Line => lines.push([s0.clone(), e0.clone()]),
                Edge2d::Arc { center, r2, ccw } => arcs.push(nacre_exact::QuarterArcDef {
                    center: center.clone(),
                    r2: r2.clone(),
                    start: s0.clone(),
                    end: e0.clone(),
                    ccw: *ccw,
                }),
            }
        }
        nacre_exact::winding_sign_quarter_arcs_stated(&lines, &arcs)
    }
}

/// A closed planar region: one outer ring and any number of hole rings — straight steps and
/// circular arcs ([`Ring2d`]).
///
/// **Winding is not the caller's business.** The rings are stored in author order; the
/// operation that consumes the profile decides orientation, because it is the one that knows the
/// sweep direction (a pocket sweeps *into* a face, which flips what "counter-clockwise" means).
///
/// **The constructors take the boundary f64s and keep the truth**:
/// each coordinate becomes the rational its shortest decimal spells, a dimension outside the
/// decimal window (`~1e38` above, `~1e-22` below for a 17-digit value) is a named error
/// **at construction**, and every **flat corner**
/// (a vertex strictly mid-run on a straight edge) is dissolved — its two walls would be one
/// plane, so the corner it names has no three-plane definition, and deleting it changes no
/// geometry. What survives construction is the profile's normal form.
///
/// The constructors do **not** run [`Profile2d::check`]; that contract (simplicity, disjoint
/// rings, hole containment) is `O(n²)` and **every operation that consumes a profile runs it
/// first**, so the kernel never works from an unverified one. [`from_rings`](crate::from_rings)
/// and [`from_paths`](crate::from_paths) are the checking constructors — the sketch doors.
// Nor is the winding this type's business: the prism builder is the single place that decides
// orientation. Fixing the winding here as well would put that decision in two places, which is
// exactly how the holes and the outer ring come to disagree. The window is named at
// construction rather than by a silent f64 fallback downstream.
#[derive(Clone, Debug, PartialEq)]
pub struct Profile2d {
    outer: Ring2d,
    holes: Vec<Ring2d>,
}

/// Which ring of a [`Profile2d`] an error is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProfileRing {
    /// The outer ring.
    Outer,
    /// The hole at this index in [`Profile2d::holes`].
    Hole(usize),
}

impl Profile2d {
    /// A simple polygon — no holes. `Err` when a coordinate has no rational truth (outside the
    /// decimal window); see the type doc.
    pub fn polygon(points: Vec<Point2>) -> Result<Profile2d, OpError> {
        Profile2d::with_holes(points, Vec::new())
    }

    /// An outer ring with holes. Lifts every coordinate to its rational truth and dissolves flat
    /// corners; the *contract* ([`Profile2d::check`]) is still enforced by every operation that
    /// consumes the profile.
    pub fn with_holes(outer: Vec<Point2>, inners: Vec<Vec<Point2>>) -> Result<Profile2d, OpError> {
        let lift = |ring: &[Point2], id: ProfileRing| -> Result<Vec<[Rat; 2]>, OpError> {
            ring.iter()
                .enumerate()
                .map(|(i, p)| {
                    let point = |x: f64| Rat::from_decimal(x);
                    match (point(p[0]), point(p[1])) {
                        (Some(x), Some(y)) => Ok([x, y]),
                        _ => Err(OpError::ProfileOutsideDecimalWindow { ring: id, point: i }),
                    }
                })
                .collect()
        };
        let outer = lift(&outer, ProfileRing::Outer)?;
        let holes = inners
            .iter()
            .enumerate()
            .map(|(h, ring)| lift(ring, ProfileRing::Hole(h)))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Profile2d::from_rat_rings(outer, holes))
    }

    /// The constructor behind the f64 boundary — rings already in their rational truth
    /// (`sketch::from_rings` arrives here after lifting and classifying on that truth).
    /// Normalization (the flat-corner dissolve) happens here, once, for every entry path.
    pub(crate) fn from_rat_rings(outer: Vec<[Rat; 2]>, holes: Vec<Vec<[Rat; 2]>>) -> Profile2d {
        Profile2d {
            outer: Ring2d::polygon(outer),
            holes: holes.into_iter().map(Ring2d::polygon).collect(),
        }
    }

    /// Rings already in normal form — `sketch`'s door once it has chained and sorted them.
    pub(crate) fn from_normalized_rings(outer: Ring2d, holes: Vec<Ring2d>) -> Profile2d {
        Profile2d { outer, holes }
    }

    /// Whether any ring carries an arc.
    pub fn has_arcs(&self) -> bool {
        !self.outer.is_polygon() || self.holes.iter().any(|h| !h.is_polygon())
    }

    /// Verify the contract: every ring is **simple** — its steps, straight or arcs, meet only at
    /// their shared ends — the rings are pairwise disjoint, and each hole lies inside the outer
    /// ring and inside no other hole.
    ///
    /// Every operation that consumes a profile calls this first, so an unverified profile never
    /// reaches the topology. A caller can also run it before it builds.
    ///
    /// **Simplicity is a contract on authored input, not an invariant of kernel data.** A drawn
    /// ring's inside is *defined* by even-odd, which needs simplicity to mean anything; the
    /// contours a boolean produces may legitimately be non-simple (a figure-8 pinch).
    ///
    /// Exact — on the truth: every decision is a sign read on the numbers the rings state (the
    /// rationals an author's decimals spelled, or expressions), not on their f64 carriers. The two
    /// can disagree (three points collinear in decimal sit a hair off the line in binary), and it
    /// is the stated number that is the author's meaning. Edge indices in the errors refer to the normalized rings [`outer`](Profile2d::outer)
    /// returns — construction dissolved flat corners first.
    ///
    /// `O(n²)` in the ring size, and it runs on every extrude and every replay of one: a ring of a
    /// thousand points can cost seconds.
    // Public because an app can ask before it builds. The contours a boolean produces get their
    // inside from the arrangement instead; do not "unify" the two. Measured on a convex ring of
    // 17-digit coordinates (the worst case — nothing short-circuits): 36 ms at 100 points, 3.2 s at
    // 1 000 — each rational sign costs ~1.7 µs (the narrow route's gcd reductions; such coordinates
    // stay inside `i128`) against an f64 predicate's nanoseconds. Hand-drawn sketches are tens
    // of points and pay well under a millisecond; a generator emitting thousands
    // of points per ring is firmly outside this function's comfort, and the named follow-ups — an
    // exact bounding-box prefilter for the segment pairs, or an f64 filter with a sound error
    // bound escalating to `Rat` — are deliberately unbuilt until that population exists.
    pub fn check(&self) -> Result<(), OpError> {
        // A boolean's figure-8 pinch is `combinatorics::loop_winding`'s to read. The cost above is
        // `measure_profile_check_wall_clock`'s (`src/tests/sketch.rs`).
        let rings = || {
            std::iter::once((ProfileRing::Outer, &self.outer)).chain(
                self.holes
                    .iter()
                    .enumerate()
                    .map(|(i, r)| (ProfileRing::Hole(i), r)),
            )
        };
        for (_, r) in rings() {
            if r.is_empty() || (r.is_polygon() && r.len() < 3) {
                return Err(OpError::DegenerateProfile);
            }
        }
        // Each ring is read for the predicates once.
        let all: Vec<(ProfileRing, MixedRing<'_>)> =
            rings().map(|(id, r)| (id, r.mixed())).collect();
        for (id, r) in &all {
            // Simplicity first: the parity below is only meaningful on a simple ring. The
            // predicate reports a zero-length edge as a pair with itself.
            if let Some((a, b)) = mixed_ring_self_intersection(r) {
                return Err(if a == b {
                    OpError::ZeroLengthProfileEdge { ring: *id, edge: a }
                } else {
                    OpError::SelfIntersectingProfile {
                        ring: *id,
                        edges: (a, b),
                    }
                });
            }
        }
        for (i, (ida, a)) in all.iter().enumerate() {
            for (idb, b) in &all[i + 1..] {
                if mixed_rings_cross(a, b) {
                    return Err(OpError::ProfileRingsMeet { a: *ida, b: *idb });
                }
            }
        }
        let (outer, holes) = (&all[0].1, &all[1..]);
        for (h, hole) in self.holes.iter().enumerate() {
            let probe = &hole.vertices()[0];
            if point_in_mixed_ring(probe, outer) != RingSide::Inside {
                return Err(OpError::HoleNotInsideOuter { hole: h });
            }
            for (k, (_, other)) in holes.iter().enumerate() {
                if k != h && point_in_mixed_ring(probe, other) == RingSide::Inside {
                    return Err(OpError::NestedHole { outer: k, inner: h });
                }
            }
        }
        Ok(())
    }

    /// The outer ring — the normalized truth.
    pub fn outer(&self) -> &Ring2d {
        &self.outer
    }

    /// The hole rings — the normalized truth.
    pub fn holes(&self) -> &[Ring2d] {
        &self.holes
    }
}
