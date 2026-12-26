use super::*;

/// [`side_of`] at a point of two cylinders' curve — out of line: `side_of` is every ring's inner read.
#[cold]
#[inline(never)]
fn pair_point_side(jd: &Judge<'_, WorkingPlane>, n: NodeId, q: usize) -> Option<i8> {
    let side = nacre_exact::plane_side_stated(&jd.world_rat(q)?, pair_point_at(jd, n)?);
    Some(jd.outward_fix(q)? * side.signum())
}

/// The exact side of plane `q` that the implicit point `t` lies on: `0` means *on* it.
///
/// `+1` is the side the witness triangle's right-hand normal points to — that is `n_out(q)`, the face's
/// **outward** side, since the class table winds that witness (`tri_pt3`) to the face's outward by
/// the plane's own truth.
///
/// **That is not the frame the arrangement's labels are stated in.** A plane class's
/// `[*_above, *_below]` labels are about the class root's **stored surface normal** — the convention
/// `SegKind::Seated{body_above}` and `emit_faces`' `flip` are written against — and the two frames
/// differ by [`crate::planes::FaceInfo::orient_sign`], which is `-1` exactly when the root face
/// is `Reversed` — a face whose plane an earlier face stated facing the other way (a box stacked
/// on another), or one an earlier boolean re-emitted flipped (a pocket wall),
/// so **a producer that turns raw `side_of` into an above/below *label* silently flips its bit on
/// such a class**; multiply by `orient_sign(q)` if that is what you are computing. Reading a sign
/// *difference* (does this edge cross `W`?) is frame-free and needs no correction.
/// **A three-plane node reads `orient3d`; a [`NodeKind::Pierce`] reads one `a + b√c` sign** (its arm
/// below), and a [`NodeKind::PairPoint`] the point as a class states it ([`pair_point_at`]). `None` is a
/// missing description, which callers turn
/// into their own vocabulary (the tracer a [`crate::DeclineKind`], the ray caster a reject) —
/// which is why it is not a reject here.
///
/// **The pierce arm is exercised, and its sign is not its neighbours'.** The scan road walks
/// rings whose corners a cylinder made, and a pierce corner can sit on the *opposite* side of its
/// own face's plane from its plane-named neighbours (measured: `sides = [1, -1, -1, -1, -1, 1]`,
/// the two `1`s being the pierce nodes). Read wrongly, those are crossings that are not there,
/// named with a plane triple that never meets, and `orient3d` answers `D = 0`.
pub(crate) fn side_of(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    n: NodeId,
    q: usize,
) -> Option<i8> {
    match n.kind() {
        NodeKind::ThreePlane(t) => Some(jd.orient3d(t[0], t[1], t[2], q)),
        // A class the gate proved beside either cylinder's lateral faces has the point on that side —
        // the names asked here are ends of edges and points of faces, so on those faces. (A vertex of
        // the curve off them has a place in the table, and no edge or ring is named by it.)
        NodeKind::PairPoint { cyls: on, .. } => on
            .iter()
            .find_map(|&c| cyls.get(c)?.beside(q))
            .or_else(|| pair_point_side(jd, n, q)),
        // **A pierce point's side of a plane is one `a + b√c` sign.** The point is
        // `line.base() + s·line.dir()`, the plane's coefficients are rational, and
        // `quad::plane_side` is that sign — the same predicate `ruling_side` reads. A class the
        // gate passed as silent about the cylinder answers from its record. `None` is a missing
        // description (a class with no world name and no such record, a cylinder with no world
        // statement), never a shape this cannot answer.
        NodeKind::Pierce { cyl, .. } => {
            // A class the gate proved the whole cylinder clear of has the point on the side it
            // recorded — in this function's convention already, so no bridge applies.
            let cy = cyls.get(cyl)?;
            if let Some(side) = cy.beside(q) {
                return Some(side);
            }
            pierce_meet(jd, cyl, &cy.def, n)?.side(jd, q)
        }
    }
}

/// **What [`ring_against_plane`] found** — three outcomes, and they are three because collapsing
/// any two would put one name on unlike facts.
///
/// `AllOn` is not the walk's `None`, which a node it cannot read would then have to share.
/// One says *the ring lies in the plane* (a shape), the other *this walk has no vocabulary for a
/// node* (a road) — and the callers do different things with each.
///
/// A ring leaving the meet along a curved edge between two on-meet nodes is not an outcome of
/// its own: the caller names its side ([`EdgeMeet::Departs`]), and the walk reads the departure as
/// one more off-line entry.
pub(crate) enum RingWalk {
    /// Where the ring meets the line, in ring order from the first off-`q` node.
    Met(Vec<Feature>),
    /// Every node **and every edge** lies on `q`: a ring in the plane has no flanks to be decided
    /// by.
    ///
    /// **The second half is not pedantry.** "Every node lies on `q`" alone holds for a ring with a
    /// curved edge that *leaves* the plane, and one consumer ([`every_ray`]) skips an `AllOn` ring
    /// entirely, so reading such a ring as `AllOn` would drop its crossings from a parity count. A
    /// ring whose nodes are all on `q` while an edge departs is `Met` instead: the
    /// departure is an off-line entry of its own side ([`EdgeMeet::Departs`]).
    AllOn,
    /// A node whose side this walk cannot answer, an edge between two on-`q` nodes whose meet the
    /// caller cannot state (`on_meet` answering `None`, or a departure along `q` between two
    /// distinct nodes), or an edge whose interior crossings the caller cannot count (`crossings`
    /// answering `None`, or a count its ends make impossible).
    ///
    /// **A [`NodeKind::Pierce`] corner is unnameable whenever the caller brings no cylinder
    /// table.** Given one, [`side_of`]'s pierce arm answers (short of a class with no narrow
    /// rational description or a cylinder missing from the table) and the corner is read like any
    /// other; every road that walks a plane face's ring brings the whole table.
    Unnameable,
}

/// Where a ring meets the line that `q` cuts its plane along — see [`ring_against_plane`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Feature {
    /// Edge `edge` (node `edge` → node `edge + 1`) crosses the line strictly inside it — the
    /// `nth` such crossing met travelling the edge from its start. A straight edge crosses at most
    /// once (`nth = 0`), and only between two ends on opposite sides; a **curved** one can cross
    /// twice between two ends on one side, or once on the way into an end on the line.
    ///
    /// `from` is the side the edge **leaves** at this crossing, in [`side_of`]'s frame — never `0`,
    /// since a crossing is strictly between two stretches off the line. See [`Self::Run`]'s `flank`
    /// for why a side travels with a feature at all.
    Crossing { edge: usize, from: i8, nth: u8 },
    /// `len` consecutive nodes from `first` lie *on* `q`, **and so do the edges between them** —
    /// an on-line interval rather than a point.
    ///
    /// **That second half is a fact the walk establishes, not one it assumes.** Two points
    /// fix a straight line, so a straight edge between two on-`q` nodes is on it — and a **curved**
    /// one departs and comes back, touching `q` only at its ends: read as one interval, a boundary
    /// running `… → node → arc → node → …` would state a graze over ground it does not bound. The
    /// run is cut at each departure, and the departure's own side flanks the pieces
    /// ([`EdgeMeet::Departs`]).
    ///
    /// `flanks_differ` is the whole decision: the two off-line neighbours bracketing the run sit on
    /// **opposite** sides, so the ring genuinely crosses the line here; equal sides mean it touched
    /// and turned back, and nothing crossed.
    ///
    /// **`flank` is the side itself, and it travels here because asking again is a second
    /// walk.** A consumer that needs *which* side (not just whether the two agree) would otherwise
    /// call [`side_of`] over a ring member of its own — which is exactly the shape this walk exists
    /// to prevent, and `clippy.toml` disallows that call outside the walk and the point questions
    /// that say so. It is the side
    /// of the off-line neighbour **before** the run; with `flanks_differ` false the one after is the
    /// same, and with it true the other is its negation, so one number carries both. Never `0`.
    ///
    /// A stretch that begins where the ring *returned* to the meet is preceded by the departure
    /// itself, and that side is the departure's σ ([`EdgeMeet::Departs`]); one an edge reached
    /// after crossing on its way in is preceded by that edge's last piece — so there is always a
    /// neighbour to read, and the number is never a plausible stand-in.
    Run {
        first: usize,
        len: usize,
        flanks_differ: bool,
        flank: i8,
    },
}

/// Whether ring edge `i` lies on what `q` cuts here, or leaves it — see [`ring_against_plane`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum EdgeMeet {
    /// The edge lies on the meet: two on-`q` nodes joined by a straight edge, or — on the circle
    /// road — an arc carried by `q` itself.
    On,
    /// The edge leaves the meet between two on-`q` nodes (a curved edge) and stays on `side` of
    /// `q`, in [`side_of`]'s frame, until it returns — a circle meets a plane in two points, so
    /// the whole excursion lies on one side. `tangent` when it leaves along `q`: the plane touches
    /// the section at the node, and the section lies on its centre's side of `q`, meeting it at that
    /// point only.
    Departs { side: i8, tangent: bool },
}

/// What a face holds just past one end of a [`Feature::Run`], on the line the run lies along
/// ([`past_run_ends`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PastRun {
    /// The face lies on both sides of the line there.
    Both,
    /// The face lies on neither side of it.
    Neither,
}

/// **What a face holds past each end of a run**, `[before, after]` in the walk's order.
///
/// Along a run the face holds one side of the line, `body_above` in the frame of the class's stored
/// normal. At an end the boundary leaves the line: toward the side the face holds, it closes the
/// face off and the line goes on outside it; toward the other side, the face opens round the end and
/// the line goes on inside it. Each end is read alone, so a run has no case of its own for equal or
/// differing flanks: they are how many ends of each kind it has.
///
/// `flank` and `flanks_differ` are the run's ([`Feature::Run`]); `frame_sign` takes the walk's side
/// to the stored normal's frame.
pub(crate) fn past_run_ends(
    body_above: bool,
    flank: i8,
    frame_sign: i8,
    flanks_differ: bool,
) -> [PastRun; 2] {
    let before_above = flank * frame_sign > 0;
    [before_above, before_above != flanks_differ].map(|neighbour_above| {
        if neighbour_above == body_above {
            PastRun::Neither
        } else {
            PastRun::Both
        }
    })
}

/// Read a ring against one plane: where it meets the line, and whether it crosses or only touches.
///
/// **One walk for every line road.** `arrangement::trace_transversal_face` clips a face's ring
/// against a cut plane, `arrangement::cycle_on_class` reads a lateral's cycle against a circle,
/// `arrangement::cycle_on_wall` reads one against a class along the axis, [`every_ray`] casts a
/// parity ray along `P ∩ Q_a` and [`segment_meets_face`] alternates a segment against a face; all
/// must answer the same question first — *does the boundary cross
/// this line here?* — and its two hard parts are a node sitting **on** the line and a **curved**
/// edge, whose ends do not say how often it crosses. The rule — look at the node's two off-line
/// neighbours: opposite sides is a crossing, equal sides a touch — lives here once, for all of them;
/// resilience that lives in one consumer is resilience the others do not have.
///
/// The three that read a plane face's ring along a line call it through [`ClassLine`], which also
/// says what each crossing's point is; what each does *with* a feature stays its own: the tracer
/// turns it into a **station** (four-plane aliases, `DeclineKind`, occupancy), the ray caster into
/// one bit ("ahead of `v`?"), the chord test into an alternation. That is where the sharing stops.
///
/// `AllOn` when every node **and edge** lies on `q` — a ring in the plane has no flanks to be
/// decided by.
///
/// **Features come out in ring order from the first off-`q` entry**, an edge's two crossings in the
/// order its travel meets them. That is the order the tracer's scan produced them in, and its
/// naming step records aliases into a union-find as it goes, so the order is contract, not
/// incident.
///
/// **`on_meet(i)` answers "does ring edge `i` lie on what `q` cuts here, and if not, which side
/// does it leave to?"** — edge `i` runs from `nodes[i]` to `nodes[i + 1]`, and it is asked only
/// where both ends are on `q`. Two on-`q` nodes do **not** settle it: two points fix a straight
/// line, so a straight edge between them is on it, and a **curved** one leaves and comes back —
/// without crossing between two distinct ends, and where the two ends are one node (a closed arc,
/// asked `crossings` like the edges below) across the other root when it leaves across the line and
/// nowhere when it leaves along it.
/// What counts as "the meet" is the caller's, because it differs by road — a plane class cuts a
/// planar face in a **line** (so a straight edge is `On` and an arc `Departs` to the side its
/// tangent points, or where that tangent runs along the line to its centre's side — [`arc_departure`])
/// and a lateral face in a **circle** across the axis (so an arc carried by that very class is
/// `On`) or in its **rulings** along it (so a ruling edge with a point on the class is `On`). `None` is "no exact description" and answers [`RingWalk::Unnameable`].
///
/// **A departing edge is read as one more off-line entry, of the departure's side.**
/// The ring's sign sequence is then nodes and departures alike, and the two rules the walk has
/// always had — a sign change between neighbours is a crossing, a maximal run of zeros is an
/// on-line interval flanked by its neighbours — apply unchanged: a run is cut where the ring
/// leaves, each piece's flanks are the departures beside it, and a ring whose every node is on
/// `q` (a half-disk cap: its chord and its arc) is a run flanked by its own arc on both sides.
///
/// **`crossings(i, on_end)` answers how often edge `i` crosses the meet strictly inside
/// it, where its two ends cannot say** — and it is asked only there. A circle meets a line in at
/// most two points, so ends on opposite sides are exactly one crossing (not asked); ends on one
/// side are none or two, and one end on the line (`on_end`, that end's node) none or one. A
/// straight edge answers `0`; `None` is "no exact description" and answers
/// [`RingWalk::Unnameable`], and so does a count the ends make impossible (one between ends on one
/// side, two into an end on the line) — the caller's arithmetic is not swallowed. The edge's
/// crossings cut it into pieces that enter the sign sequence like departures, each piece's side
/// read from the edge's off-line end and flipped at every crossing: so a crossing is a sign
/// change between two nodes or between two pieces of one edge, and a node on the line is flanked
/// by the piece beside it — an arc that crossed once on its way in arrives from the far side.
pub(crate) fn ring_against_plane(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    nodes: &[NodeId],
    q: usize,
    on_meet: impl Fn(usize) -> Option<EdgeMeet>,
    crossings: impl Fn(usize, Option<usize>) -> Option<u8>,
) -> RingWalk {
    let n = nodes.len();
    #[expect(clippy::disallowed_methods, reason = "the ring walk itself")]
    let Some(side) = (0..n)
        .map(|i| side_of(jd, cyls, nodes[i], q))
        .collect::<Option<Vec<i8>>>()
    else {
        return RingWalk::Unnameable;
    };
    // The sign sequence: every node, then — after node `i` — the pieces its edge is cut into
    // where the ends' sides do not settle it: a departure between two on-`q` nodes, or the
    // pieces between an edge's interior crossings.
    #[derive(Clone, Copy)]
    enum Entry {
        Node(usize),
        Departure,
        /// Piece `k` of edge `edge`, counted from the edge's start: crossing `k - 1` precedes
        /// it and crossing `k` follows.
        Piece {
            edge: usize,
            k: u8,
        },
    }
    let mut seq: Vec<(i8, Entry)> = Vec::with_capacity(n);
    for i in 0..n {
        seq.push((side[i], Entry::Node(i)));
        let (sa, sb) = (side[i], side[(i + 1) % n]);
        if sa == 0 && sb == 0 {
            match on_meet(i) {
                None => return RingWalk::Unnameable,
                Some(EdgeMeet::On) => {}
                // Two on-`q` ends settle the count only when they are two points: a circle
                // meets a line twice, so an arc between them is wholly on one side, and it cannot
                // leave either end along the line (a line through two points of a circle is no
                // tangent). A **closed** arc's two ends are one node: leaving across the line, its
                // whole turn meets the line again at the other root — asked like any edge whose
                // ends cannot say, the departure's side flipping at the crossing — and leaving
                // along it, the line touches the circle at the node and meets it nowhere else. Any
                // other count is impossible.
                Some(EdgeMeet::Departs { side: s, tangent }) if nodes[i] == nodes[(i + 1) % n] => {
                    match (tangent, crossings(i, Some(i))) {
                        (false, Some(1)) => {
                            seq.push((s, Entry::Piece { edge: i, k: 0 }));
                            seq.push((-s, Entry::Piece { edge: i, k: 1 }));
                        }
                        (true, Some(0)) => seq.push((s, Entry::Piece { edge: i, k: 0 })),
                        _ => return RingWalk::Unnameable,
                    }
                }
                Some(EdgeMeet::Departs { tangent: true, .. }) => return RingWalk::Unnameable,
                Some(EdgeMeet::Departs { side: s, .. }) => seq.push((s, Entry::Departure)),
            }
        } else if sa != -sb {
            // Same side (0 or 2 crossings), or one end on `q` (0 or 1): the ends cannot say.
            let on_end = if sa == 0 {
                Some(i)
            } else if sb == 0 {
                Some((i + 1) % n)
            } else {
                None
            };
            let Some(k) = crossings(i, on_end) else {
                return RingWalk::Unnameable;
            };
            // Read the pieces from the off-line end, flipping at each crossing.
            let (off, from_start) = if sa != 0 { (sa, true) } else { (sb, false) };
            let possible = match on_end {
                None => k == 0 || k == 2,
                Some(_) => k <= 1,
            };
            if !possible {
                return RingWalk::Unnameable;
            }
            if k > 0 {
                for j in 0..=k {
                    let flips = if from_start { j } else { k - j };
                    let s = if flips % 2 == 0 { off } else { -off };
                    seq.push((s, Entry::Piece { edge: i, k: j }));
                }
            }
        }
    }
    let m = seq.len();
    let Some(start) = seq.iter().position(|e| e.0 != 0) else {
        return RingWalk::AllOn;
    };
    let mut out = Vec::new();
    let mut j = 0;
    while j < m {
        let i = (start + j) % m;
        if seq[i].0 != 0 {
            let ni = (i + 1) % m;
            if seq[ni].0 != 0 && seq[ni].0 != seq[i].0 {
                let (edge, nth) = match (seq[i].1, seq[ni].1) {
                    (Entry::Node(a), Entry::Node(_)) => (a, 0),
                    (Entry::Piece { edge, k }, Entry::Piece { .. }) => (edge, k),
                    _ => unreachable!(
                        "a sign changes between two nodes or two pieces of one edge — an end piece \
                         keeps its off-line node's side, and a departure sits between on-line nodes"
                    ),
                };
                out.push(Feature::Crossing {
                    edge,
                    from: seq[i].0,
                    nth,
                });
            }
            j += 1;
        } else {
            // A maximal run of on-line vertices, ended by an off-line node, a departure or a
            // piece of a crossed edge. Two
            // is the common case, but a vertex whose name had to be taken from its touching
            // planes (`loop_triples`) stays in the ring even when the loop runs straight through
            // it, so a run can be longer — and a run between two departures can be a single node.
            let Entry::Node(first) = seq[i].1 else {
                unreachable!("an on-line entry is a node")
            };
            let mut len = 0usize;
            while j < m && seq[(start + j) % m].0 == 0 {
                len += 1;
                j += 1;
            }
            let before = seq[(i + m - 1) % m].0;
            let after = seq[(start + j) % m].0;
            out.push(Feature::Run {
                first,
                len,
                flanks_differ: before != after,
                flank: before,
            });
        }
    }
    RingWalk::Met(out)
}

/// Is the implicit point `v` inside the simple ring `ring`, both on face plane `p`?
///
/// **A ray, cast along a line we already have.** Every ring edge lies on `P ∩ R`, and `v`
/// lies on `P ∩ Q_a` for each plane `Q_a` of its name other than `P` — a pierce name's pair, whether
/// or not it holds `P` ([`every_ray`]). Those two lines meet at `X = {P, Q_a, R}`, which is *itself* a three-plane
/// point — so "is `X` inside the edge" and "is `X` ahead of `v`" are both [`order_along`], the
/// comparator already built for two three-plane points on one line, and a pierce `v` is placed
/// on the line by its cylinder ([`order_located`]). **No coordinate is read and no point is
/// built.**
///
/// **The flanks delete the special case, not the choice of ray.** A ring node *on* the ray's line
/// leaves no room for "is `X` inside the edge" to decide anything; abandoning the candidate there
/// can leave both of `v`'s candidates abandoned, and then the question is `no_clear_ray` — a band
/// of rotation angles refused. But the node is not ambiguous at all — its two off-line
/// **neighbours** settle it: opposite sides and the boundary crossed here, equal sides and it
/// touched and turned back. That is the rule `trace_transversal_face` reads a ring with, and
/// [`ring_against_plane`] is where both get it.
///
/// So a `Feature::Run` — one node, or a whole edge of the ring lying on the line — contributes one
/// crossing iff its flanks differ, and a `Feature::Crossing` contributes one.
/// Nothing is counted twice: a crossing is strictly inside its edge, between two stretches off the
/// line.
///
/// Candidates are `v`'s non-`P` planes ([`every_ray`]), `+d` before `-d`; the first usable one
/// wins, which keeps the answer deterministic. `no_clear_ray` survives for the two
/// cases nothing can name: a ring lying wholly on `Q_a` (no flanks), and an on-line node whose own
/// two walls are both parallel to the line (nothing pins it there). The answer must not depend on
/// which candidate was chosen, and a golden says so.
///
/// `v` must not lie *on* `ring` — a hole ring never touches the outer ring it sits in, and a seam
/// loop never touches `∂f` — and this is where it is finally checked: an intersection at
/// `X == v` strictly inside an edge, or an arc the ray grazes at `v`, is the `PointOnRing` reject.
pub(crate) fn point_in_ring(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    p: usize,
    v: NodeId,
    ring: &[RingEdge],
) -> Result<bool, BoolError> {
    every_ray(jd, cyls, p, v, ring)?
        .first()
        .copied()
        .ok_or_else(|| reject(RejectReason::NoClearRay))
}
