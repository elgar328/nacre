//! **The result contract's arm for a face's own bounds** — [`face_bounds_meet`], of plane faces and
//! laterals alike; asked after the self-touch verdict ([`self_touch_reject`]), which leaves a face's
//! own bounds out, and the closed-shell guard ([`closed_shell_reject`]).

use super::*;
use crate::planes::WorldNum;
use nacre_geom::intersect::RingSide;

/// **One piece of a face's boundary** — a straight edge on the line `q ∩ wall` (a plane face's
/// only), an arc of the section of cylinder `cyl` by plane class `plane` (`ends` counter-clockwise
/// about its axis), a ruling of `cyl` lying in `plane` (`side` which of the plane's two, `0` a
/// tangent plane's one), or a whole section. On a plane face `plane` is the face's own class; on a
/// lateral it is the class the chart read the curve from.
#[derive(Clone, Copy, Debug)]
enum BoundPiece {
    Segment {
        ends: [NodeId; 2],
        wall: usize,
    },
    Arc {
        ends: [NodeId; 2],
        cyl: usize,
        plane: usize,
    },
    Ruling {
        ends: [NodeId; 2],
        cyl: usize,
        side: i8,
        plane: usize,
    },
    Circle {
        cyl: usize,
        plane: usize,
    },
}

impl BoundPiece {
    fn ends(&self) -> &[NodeId] {
        match self {
            BoundPiece::Segment { ends, .. }
            | BoundPiece::Arc { ends, .. }
            | BoundPiece::Ruling { ends, .. } => ends,
            BoundPiece::Circle { .. } => &[],
        }
    }

    fn cyl(&self) -> Option<usize> {
        match *self {
            BoundPiece::Segment { .. } => None,
            BoundPiece::Arc { cyl, .. }
            | BoundPiece::Ruling { cyl, .. }
            | BoundPiece::Circle { cyl, .. } => Some(cyl),
        }
    }

    /// The plane class a curve of a cylinder lies in — its section's, or the one holding its ruling.
    fn plane(&self) -> Option<usize> {
        match *self {
            BoundPiece::Segment { .. } => None,
            BoundPiece::Arc { plane, .. }
            | BoundPiece::Ruling { plane, .. }
            | BoundPiece::Circle { plane, .. } => Some(plane),
        }
    }

    /// A straight piece's ends — a segment's or a ruling's, both a line between them.
    fn straight_ends(&self) -> Option<[NodeId; 2]> {
        match *self {
            BoundPiece::Segment { ends, .. } | BoundPiece::Ruling { ends, .. } => Some(ends),
            BoundPiece::Arc { .. } | BoundPiece::Circle { .. } => None,
        }
    }

    /// The same point set as `other` — two straight pieces with the same two ends, a segment and a
    /// ruling alike, the same arc, the same circle. Two arcs of one circle sharing both ends are the
    /// circle's two halves unless they run alike; two sections by two planes are two curves even
    /// between the same two ends (a lateral's rim and the cut that dips to it).
    fn same_set(&self, other: &BoundPiece) -> bool {
        if let (Some(a), Some(b)) = (self.straight_ends(), other.straight_ends()) {
            return a == b || a == [b[1], b[0]];
        }
        match (*self, *other) {
            (
                BoundPiece::Arc {
                    ends: a,
                    cyl: c,
                    plane: p,
                },
                BoundPiece::Arc {
                    ends: b,
                    cyl: d,
                    plane: q,
                },
            ) => c == d && p == q && a == b,
            (BoundPiece::Circle { cyl: c, plane: p }, BoundPiece::Circle { cyl: d, plane: q }) => {
                c == d && p == q
            }
            _ => false,
        }
    }
}

/// **Where a face's boundary was found meeting itself** — at a node, or along a piece named by its
/// ends. Ordered so the witness is the same run after run.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Meet {
    Node(NodeId),
    Along([NodeId; 2]),
    /// A bound with no node to name it by (a whole circle, a rim).
    Unplaced,
}

/// **A face of the result — a plane face or a lateral — is one connected region whose boundary
/// meets itself only where one loop passes a vertex more than once** — the result contract's arm for a face's own bounds, which
/// [`self_touch_reject`] leaves out (it asks what a face does not bound). Called after it and after
/// the closed-shell guard ([`closed_shell_reject`]): a body whose surface touches itself is named by
/// that verdict (`Impossible` — a 45° fold merges into a face of two lobes, `assembly::coplanar`),
/// a face that walks one edge out and back is an edge used more than twice, the guard's, and only a
/// body both pass is asked here. On such a body the arrangement cut every curve where another meets
/// it, so a meet anywhere else is the kernel's own failure (`FaceBoundsMeet`, `SuspectedDefect`).
///
/// Asked of each face, exactly, on the names — a lateral on its chart `(θ, z)`, where its curves are
/// the sections of plane classes and its rulings:
/// 1. **A node on two bounds** of the face is a meet. Where one loop passes a node more than once,
///    every arrival there leaves by the way out the face's walk takes ([`combinatorics::way_out`] —
///    the first departure clockwise from the arrival turned back, the face on the walk's left):
///    then the loop is a boundary cycle of one face of the arrangement its own edges make, and the
///    face is one region pinched there. A notch whose tip touches the outer ring's vertex passes; two
///    lobes meeting at a point, an island in a hole, and a loop crossing itself at the vertex each
///    have an arrival whose way out is another visit's departure. This is the local form of the
///    rule exact arrangement libraries check a face's boundary by (CGAL's «every boundary half-edge
///    has the one face on its side»; JTS splits it into a crossing test and a material-side test),
///    and it counts nothing — splitting the loop into simple loops and counting positive windings
///    cannot tell a touch from a crossing. Its premise is the loops' roles: an outer loop wound
///    `+1` and a hole `−1` in the class frame, the face on each one's left, which is how the
///    arrangement keeps them — it sorts its rings by [`combinatorics::loop_winding`]. Whether a hole lies
///    inside the outer ring is the arrangement's nesting, not asked again. On a lateral the way out
///    is the chart's ([`combinatorics::chart_way_out`], the rule its walk takes): the chart's own
///    cycles agree with it by construction, so what this part reads there is every ring a later
///    stage rewrote (the straight-angle dissolve) and every ring built by hand.
/// 2. **A node inside a piece** it does not end — on a straight piece's closed span along its line,
///    on an arc's or circle's circle strictly inside the arc, on a ruling's closed span along the
///    axis, or at a curve's end under another name (two names, one point) — is a meet, and so are
///    two pieces that are one point set. This is every meet at an end, a T or a partial overlap,
///    so what is left is two interiors.
/// 3. **Two interiors** — pieces whose proven boxes overlap: two segments crossing (all four ends
///    strictly across); a segment and an arc or circle meeting inside both ([`Judge::line_meet`],
///    the predicate the arrangement cuts circles with); a segment and a ruling crossing inside both.
///    Two curves of one cylinder in one plane share a circle, and two rulings are parallel lines, so
///    only their ends meet (part 2). On a lateral, two sections by two planes meet where the line of
///    the planes pierces the cylinder ([`combinatorics::section_meets`], where the chart cuts them),
///    and a section and a ruling where the ruling's line crosses the section's plane
///    ([`combinatorics::crossing_on_ruling`]) — a meet inside both, other than at a corner both end
///    at (two pieces ending at one corner meet there, at the point their curves meet, and that is
///    no meet). **Two curves of two cylinders are not asked: on a result they meet only at a node both
///    end at**, and neither does a node of one cylinder stand inside a curve of another. A plane
///    face's curve of a cylinder is an edge it shares with that cylinder's lateral, and a result's
///    lateral is part of an operand's. A bound that meets a piece of the curve does so on a third
///    surface. A plane class: a point of it on both laterals is a named point of the cylinders' curve —
///    of two operands' laterals, or of one's own edge or vertex (`own_pairs`) — and the class's traces,
///    its lines with the other classes through the point, the curve and the charts' lines are all cut
///    at it: the bound ends at the point, and so does the piece. A third cylinder: the other operand's
///    through an edge or vertex of this one's two is refused (`own_pairs::no_three`,
///    `CylinderPairEdge`), or shares a line with them, all three parallel, and ends on a plane; one of
///    this operand's own is there only at a vertex of three cylinders. Each is a named point, which all
///    their curves end at.
///
/// What cannot be decided is held, as the self-touch arms hold it: a proven meet anywhere is the
/// answer, as a reading that decides one question is that question's though another of its readings
/// is unread ([`Readings`]), and only a face with none raises the held failure (`WitnessNotRational`
/// — the statement a question needed is not there).
pub(crate) fn face_bounds_meet<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    pt: &NodeReach,
    faces: &[LocalFace],
) -> Result<(), BoolError> {
    let mut found: Option<Meet> = None;
    let mut held: Option<Meet> = None;
    let mut found_at = |m: Meet| found = Some(found.map_or(m, |f| f.min(m)));
    let mut hold = |m: Meet| held = Some(held.map_or(m, |h| h.min(m)));
    // One face at a time, into buffers the faces share.
    let mut pieces: Vec<BoundPiece> = Vec::new();
    let mut bound_of: HashMap<NodeId, usize> = HashMap::new();
    let mut seen: HashSet<NodeId> = HashSet::new();
    let mut repeats: Vec<NodeId> = Vec::new();
    let mut boxes: Vec<crate::planes::CacheReach> = Vec::new();
    for lf in faces {
        let surf = lf.surf;
        // The pieces, and which bound passes each node.
        pieces.clear();
        bound_of.clear();
        for (bi, b) in std::iter::once(&lf.outer).chain(&lf.inner).enumerate() {
            match b.on(surf)? {
                FaceBound::Ring(r) => {
                    let k = r.nodes.len();
                    seen.clear();
                    repeats.clear();
                    for i in 0..k {
                        let u = r.nodes[i];
                        if !seen.insert(u) && !repeats.contains(&u) {
                            repeats.push(u);
                        }
                        match bound_of.get(&u) {
                            Some(&other) if other != bi => found_at(Meet::Node(u)),
                            _ => {
                                bound_of.insert(u, bi);
                            }
                        }
                        let ends = [u, r.nodes[(i + 1) % k]];
                        // A plane face's curves lie in its plane — another section is not one this
                        // reading has — and a lateral's on its cylinder; a lateral has no edge
                        // between two planes.
                        let curve = |cyl: usize, plane: usize| match surf {
                            ClassIx::Plane(q) => plane == q,
                            ClassIx::Cyl(k) => cyl == k,
                        };
                        pieces.push(match r.walls[i] {
                            Wall::Plane(wall) if matches!(surf, ClassIx::Plane(_)) => {
                                debug_assert_ne!(
                                    surf,
                                    ClassIx::Plane(wall),
                                    "a face's edge rides another plane"
                                );
                                BoundPiece::Segment { ends, wall }
                            }
                            Wall::Arc { cyl, ccw, plane } if curve(cyl, plane) => {
                                let ends = if ccw { ends } else { [ends[1], ends[0]] };
                                BoundPiece::Arc { ends, cyl, plane }
                            }
                            Wall::Ruling {
                                cyl, side, plane, ..
                            } if curve(cyl, plane) => BoundPiece::Ruling {
                                ends,
                                cyl,
                                side,
                                plane,
                            },
                            // A piece of two cylinders' curve, as a closed one above.
                            Wall::Piece { .. } if matches!(surf, ClassIx::Cyl(_)) => continue,
                            Wall::Plane(_)
                            | Wall::Arc { .. }
                            | Wall::Ruling { .. }
                            | Wall::Piece { .. } => {
                                hold(Meet::Along(ends));
                                continue;
                            }
                        });
                    }
                    // 1. Where the ring passes a node more than once, each arrival leaves by the
                    //    way out the face's walk takes there.
                    if !repeats.is_empty() {
                        repeats.sort_unstable();
                        match surf {
                            ClassIx::Plane(q) => match r.edges(jd, cyls, Some(q)) {
                                Ok(edges) => {
                                    for &u in &repeats {
                                        match leaves_as_the_face_walks(
                                            jd, cyls, q, &r.nodes, &edges, u,
                                        ) {
                                            Some(true) => {}
                                            Some(false) => found_at(Meet::Node(u)),
                                            None => hold(Meet::Node(u)),
                                        }
                                    }
                                }
                                Err(_) => hold(Meet::Node(repeats[0])),
                            },
                            ClassIx::Cyl(k) => {
                                for &u in &repeats {
                                    match leaves_as_the_chart_walks(jd, cyls, k, r, u) {
                                        Some(true) => {}
                                        Some(false) => found_at(Meet::Node(u)),
                                        None => hold(Meet::Node(u)),
                                    }
                                }
                            }
                        }
                    }
                }
                // It meets no other bound of its face — a piece another bound meets is cut there, and
                // is no closed one — and itself nowhere (part 3).
                FaceBound::Piece { .. } => {}
                // A cap's whole circle, a lateral's whole rim: the whole section.
                FaceBound::Cap { cyl, plane } | FaceBound::Rim { cyl, plane, .. } => {
                    pieces.push(BoundPiece::Circle { cyl, plane });
                }
            }
        }
        boxes.clear();
        boxes.extend(pieces.iter().map(|p| piece_box(jd, cyls, p, pt)));
        let overlap = |(al, ah): ([f64; 3], [f64; 3]), (bl, bh): ([f64; 3], [f64; 3])| {
            (0..3).all(|k| al[k] <= bh[k] && bl[k] <= ah[k])
        };
        // 2 and 3, over the pairs whose boxes overlap: a node inside a piece lies in the box of every
        // piece it ends, so the pairs carry every node a piece can hold.
        for a in 0..pieces.len() {
            for b in a + 1..pieces.len() {
                if !overlap(boxes[a], boxes[b]) {
                    continue;
                }
                let (pa, pb) = (&pieces[a], &pieces[b]);
                if pa.same_set(pb) {
                    found_at(piece_witness(pa, pb));
                    continue;
                }
                let (near_a, near_b) = (
                    |n: NodeId| overlap(pt.reach(n), boxes[a]),
                    |n: NodeId| overlap(pt.reach(n), boxes[b]),
                );
                match pair_meets(jd, cyls, surf, (pa, &near_a), (pb, &near_b)) {
                    Ok(()) => {}
                    Err(Some(m)) => found_at(m),
                    Err(None) => hold(piece_witness(pa, pb)),
                }
            }
        }
    }
    let witness = |m: Meet| match m {
        Meet::Node(n) => pt.witness_point(n),
        Meet::Along(e) => pt.witness_segment(e),
        Meet::Unplaced => None,
    };
    let raise = |reason: RejectReason, m: Meet| match witness(m) {
        Some(at) => crate::reject_at(reason, at),
        None => reject(reason),
    };
    if let Some(m) = found {
        return Err(raise(RejectReason::FaceBoundsMeet, m));
    }
    if let Some(m) = held {
        return Err(raise(RejectReason::WitnessNotRational, m));
    }
    Ok(())
}

/// **Do two pieces of one face meet anywhere but at a node they share?** — part 2 (an end of one
/// inside the other) and part 3 (their interiors) of [`face_bounds_meet`], `Err(Some(_))` with
/// where, `Err(None)` where no reading decides it and one cannot be read. Two segments read each
/// end's side of the other's line once and answer both parts from it. Each piece comes with whether
/// a node's proven reach meets its box: a node outside it is not inside the piece, and is not asked.
fn pair_meets<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    surf: ClassIx,
    (a, near_a): (&BoundPiece, &dyn Fn(NodeId) -> bool),
    (b, near_b): (&BoundPiece, &dyn Fn(NodeId) -> bool),
) -> Result<(), Option<Meet>> {
    if let (
        BoundPiece::Segment { ends: e1, wall: w1 },
        BoundPiece::Segment { ends: e2, wall: w2 },
    ) = (*a, *b)
    {
        // A segment is a plane face's edge, on its plane.
        let q = surf.plane();
        let s = |n: NodeId, w: usize| side_on(jd, cyls, n, w);
        // One line, `q ∩ w`: an end of one on the other, other than as its end, is the overlap.
        let overlap = |w: usize| -> Result<(), Option<Meet>> {
            let mut r = Readings::default();
            for (n, [u, v], near) in [
                (e2[0], e1, near_a),
                (e2[1], e1, near_a),
                (e1[0], e2, near_b),
                (e1[1], e2, near_b),
            ] {
                if near(n) && r.read(on_straight(jd, cyls, q, w, [u, v], n), false) {
                    return Err(Some(Meet::Node(n)));
                }
            }
            r.end(false).ok_or(None).map(drop)
        };
        if w1 == w2 {
            return overlap(w1);
        }
        // Two lines through a node both pieces end at meet only there — unless they are one line,
        // which the far end of either says.
        if let Some(&shared) = e1.iter().find(|n| e2.contains(n)) {
            let far = |e: [NodeId; 2]| if e[0] == shared { e[1] } else { e[0] };
            return match (s(far(e2), w1), s(far(e1), w2)) {
                (Some(0), _) => overlap(w1),
                (_, Some(0)) => overlap(w2),
                (Some(_), _) | (_, Some(_)) => Ok(()),
                (None, None) => Err(None),
            };
        }
        let (b0, b1, a0, a1) = (s(e2[0], w1), s(e2[1], w1), s(e1[0], w2), s(e1[1], w2));
        // A piece wholly on one side of the other's line meets nothing of it.
        let off = |x: Option<i8>, y: Option<i8>| matches!((x, y), (Some(x), Some(y)) if x * y > 0);
        if off(b0, b1) || off(a0, a1) {
            return Ok(());
        }
        // An end on the other's line, on its span other than as one of its ends.
        let inside = |n: NodeId,
                      side: Option<i8>,
                      [u, v]: [NodeId; 2],
                      w: usize,
                      near: &dyn Fn(NodeId) -> bool|
         -> Option<bool> {
            if side? != 0 || !near(n) {
                return Some(false);
            }
            on_straight(jd, cyls, q, w, [u, v], n)
        };
        let mut r = Readings::default();
        for (n, side, seg, w, near) in [
            (e2[0], b0, e1, w1, near_a),
            (e2[1], b1, e1, w1, near_a),
            (e1[0], a0, e2, w2, near_b),
            (e1[1], a1, e2, w2, near_b),
        ] {
            if r.read(inside(n, side, seg, w, near), false) {
                return Err(Some(Meet::Node(n)));
            }
        }
        // Their interiors cross: every end strictly across the other's line.
        if let (Some(b0), Some(b1), Some(a0), Some(a1)) = (b0, b1, a0, a1)
            && b0 * b1 < 0
            && a0 * a1 < 0
        {
            return Err(Some(piece_witness(a, b)));
        }
        return r.end(false).ok_or(None).map(drop);
    }
    // A segment and a ruling sharing an end meet only there where the segment's line does not run
    // along the axis: two lines of the face's plane that are not parallel meet once. Where it does
    // run along it, the segment lies on the ruling's own line, and the nodes answer the overlap
    // (measured over the workspace suite: 170 of 29,624 shared ends, none refused).
    if let (BoundPiece::Segment { ends: e, wall }, BoundPiece::Ruling { ends: r, cyl, .. })
    | (BoundPiece::Ruling { ends: r, cyl, .. }, BoundPiece::Segment { ends: e, wall }) = (*a, *b)
        && e.iter().any(|n| r.contains(n))
        && crosses_axis(jd, cyls, surf.plane(), wall, cyl, &e) == Some(true)
    {
        return Ok(());
    }
    let mut r = Readings::default();
    for (p, o, near) in [(a, b, near_a), (b, a, near_b)] {
        for &n in o.ends() {
            if p.ends().contains(&n) || !near(n) {
                continue;
            }
            if r.read(node_inside(jd, cyls, surf, n, p), false) {
                return Err(Some(Meet::Node(n)));
            }
        }
    }
    if r.read(interiors_meet(jd, cyls, surf, a, b), false) {
        return Err(Some(piece_witness(a, b)));
    }
    r.end(false).ok_or(None).map(drop)
}

/// **The readings of one question, asked in turn** — the first that decides the question is its
/// answer, and an unread one decides nothing: the question is unread only where no reading decides
/// it and one was unread. [`face_bounds_meet`] holds an unread pair across a face the same way.
#[derive(Default)]
struct Readings {
    held: bool,
}

impl Readings {
    /// One reading; unread, it is held and read as `unread_as`, the value that decides nothing.
    fn read<T>(&mut self, r: Option<T>, unread_as: T) -> T {
        r.unwrap_or_else(|| {
            self.held = true;
            unread_as
        })
    }

    /// The question's answer where no reading decided it: `undecided`, or `None` where one was
    /// held.
    fn end(self, undecided: bool) -> Option<bool> {
        (!self.held).then_some(undecided)
    }
}

/// **Which side of plane `w` node `n` lies on** — `0` where its name holds `w` (a point named by a
/// plane lies on it, whatever else can be read), [`node_side`] otherwise.
fn side_on<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    n: NodeId,
    w: usize,
) -> Option<i8> {
    if n.holds_plane(jd, w) {
        return Some(0);
    }
    node_side(jd, cyls, n, w)
}

/// The witness for two pieces: the smaller of their names.
fn piece_witness(a: &BoundPiece, b: &BoundPiece) -> Meet {
    let of = |p: &BoundPiece| match p.ends() {
        [u, v] => Meet::Along([*u.min(v), *u.max(v)]),
        _ => Meet::Unplaced,
    };
    of(a).min(of(b))
}

/// **Does every arrival at `u` leave by the way out the face's walk takes there?** — part 1 of
/// [`face_bounds_meet`] at a node the ring `nodes` passes more than once (edge `i` runs `nodes[i] →
/// nodes[i + 1]`): of the ring's departures from `u`, [`combinatorics::way_out`] from each arrival
/// must be that visit's own. `None` where no visit leaves by another's way and a direction or their
/// order cannot be read — two departures on one ray among them, an overlap part 2 proves.
fn leaves_as_the_face_walks<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    q: usize,
    nodes: &[NodeId],
    edges: &[combinatorics::RingEdge<N>],
    u: NodeId,
) -> Option<bool> {
    let k = nodes.len();
    let visits: Vec<usize> = (0..k).filter(|&i| nodes[i] == u).collect();
    let mut ways = Vec::with_capacity(visits.len());
    for &i in &visits {
        ways.push(combinatorics::dir_at(jd, cyls, q, &edges[i], u).ok()?);
    }
    let mut r = Readings::default();
    for (w, &i) in visits.iter().enumerate() {
        let leaves = combinatorics::dir_at(jd, cyls, q, &edges[(i + k - 1) % k], u)
            .ok()
            .and_then(|d| combinatorics::way_out(jd, q, &d.reversed(), &ways).ok())
            .map(|o| o == w);
        if !r.read(leaves, true) {
            return Some(false);
        }
    }
    r.end(true)
}

/// **Does every arrival at `u` leave by the way out the lateral's walk takes there?** — part 1 of
/// [`face_bounds_meet`] on a lateral of cylinder `k`, at a node its ring `r` passes more than once:
/// the chart's rule ([`combinatorics::chart_way_out`]) with the heights of the lines read at the
/// node just after it for a line leaving `+θ` and just before it for one leaving `−θ`
/// ([`combinatorics::line_order`]). An edge's way is its wall's: an arc runs `+θ` where it runs
/// counter-clockwise about the axis, a ruling up where it ascends, whether a wall or a second cylinder
/// draws it; an arrival turned back runs the other way. `None` where no visit leaves by another's way and one cannot be read: the ring has an
/// edge no lateral has (`Wall::Plane`), or a height is asked and the cylinder is not in the table
/// or the node has no exact point on it, or two lines of two planes are level beside it or cannot be
/// ordered there. The point is computed only when two lines leaving one side are compared.
fn leaves_as_the_chart_walks<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    k: usize,
    r: &Ring,
    u: NodeId,
) -> Option<bool> {
    use combinatorics::ChartWay;
    use core::cmp::Ordering;
    use nacre_exact::quad::Toward;
    enum Line<'a, N: nacre_exact::Num> {
        Section(usize),
        /// The crossing, and whether it is the upper branch.
        Branch(&'a crate::planes::LateralCrossing<N>, bool),
    }
    impl<N: nacre_exact::Num> Clone for Line<'_, N> {
        fn clone(&self) -> Self {
            *self
        }
    }
    impl<N: nacre_exact::Num> Copy for Line<'_, N> {}
    let at = std::cell::OnceCell::new();
    let way = |w: Wall, leaving: bool| match w {
        Wall::Arc { ccw, plane, .. } if ccw == leaving => {
            Some(ChartWay::East(Line::Section(plane)))
        }
        Wall::Arc { plane, .. } => Some(ChartWay::West(Line::Section(plane))),
        Wall::Ruling { up, .. } if up == leaving => Some(ChartWay::Up),
        Wall::Ruling { .. } => Some(ChartWay::Down),
        Wall::Piece { name, forward } => {
            let (crossing, piece) = cyls.get(k)?.piece_named(name)?;
            let along = forward == piece.same;
            // A part of a ruling runs up the axis.
            if piece.run.upright().is_some() {
                return Some(if along == leaving {
                    ChartWay::Up
                } else {
                    ChartWay::Down
                });
            }
            // The leg at the end the edge leaves by, or arrives by.
            let legs = piece.run.legs();
            let leg = if along == leaving {
                legs.first()
            } else {
                legs.last()
            }?;
            let line = Line::Branch(crossing, leg.branch.upper);
            Some(if (leg.along == along) == leaving {
                ChartWay::East(line)
            } else {
                ChartWay::West(line)
            })
        }
        Wall::Plane(_) => None,
    };
    let height = |east: bool, p: Line<N>, w: Line<N>| -> Option<Ordering> {
        let toward = if east { Toward::After } else { Toward::Before };
        let def = &cyls.get(k)?.def;
        let against = |c: usize, x: &crate::planes::LateralCrossing<N>, upper: bool| {
            let at = combinatorics::node_ruling(jd, k, def, u)?;
            x.pair
                .section_beside_branch(&jd.world_rat(c)?, upper, &at, toward)
        };
        let (p, w) = match (p, w) {
            (Line::Section(p), Line::Section(w)) => (p, w),
            // A branch is one height a ruling, so one side of a ruling holds one lower branch of a
            // pair and one upper: two ways out alike are one line, as two of one section are.
            (Line::Branch(p, a), Line::Branch(w, b)) if p.other == w.other => {
                return Some(a.cmp(&b));
            }
            (Line::Section(c), Line::Branch(x, upper)) => return against(c, x, upper),
            (Line::Branch(x, upper), Line::Section(c)) => {
                return against(c, x, upper).map(Ordering::reverse);
            }
            _ => return None,
        };
        if p == w {
            return Some(Ordering::Equal);
        }
        let at = at
            .get_or_init(|| {
                // The point is on both sections, so one of two cylinders' curve is read by the name
                // the line of their two planes gives it on this cylinder.
                let u = if combinatorics::is_pair_point(u) {
                    combinatorics::pierce_of_pair(jd, cyls, k, u, p, w)?
                } else {
                    u
                };
                combinatorics::exact_point(jd, k, def, u).ok()
            })
            .as_ref()?;
        match combinatorics::line_order(jd, def, p, w, Some(at), toward).ok()? {
            Ordering::Equal => None,
            o => Some(o),
        }
    };
    let n = r.nodes.len();
    let visits: Vec<usize> = (0..n).filter(|&i| r.nodes[i] == u).collect();
    let mut ways = Vec::with_capacity(visits.len());
    for &i in &visits {
        ways.push(way(r.walls[i], true)?);
    }
    let mut readings = Readings::default();
    for (v, &i) in visits.iter().enumerate() {
        let leaves = way(r.walls[(i + n - 1) % n], false)
            .and_then(|back| combinatorics::chart_way_out(back, &ways, height))
            .map(|o| o == v);
        if !readings.read(leaves, true) {
            return Some(false);
        }
    }
    readings.end(true)
}

/// **Is node `n` on the straight piece `[u, v]` of the line `q ∩ wall`, other than as one of its
/// ends?** — strictly between them, or at an end's point under another name (two names, one point:
/// a meet, as at an arc's end), by [`combinatorics::closed_contains`]. `None` where a point cannot
/// be placed on the line.
fn on_straight<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    q: usize,
    wall: usize,
    [u, v]: [NodeId; 2],
    n: NodeId,
) -> Option<bool> {
    if n == u || n == v {
        return Some(false);
    }
    let pin = |m: NodeId| combinatorics::end_on_line(jd, q, wall, m);
    let at = combinatorics::locate(jd, cyls, q, wall, pin(n)?)?;
    let ends = [
        combinatorics::on_line(jd, cyls, q, wall, pin(u)?)?,
        combinatorics::on_line(jd, cyls, q, wall, pin(v)?)?,
    ];
    combinatorics::closed_contains(jd, q, wall, &at, &ends, &|m| m)
}

/// **Is node `n` inside piece `p`** — on a segment ([`on_straight`]) or a ruling ([`ruling_place`])
/// other than as one of its ends, on an arc's section strictly inside the arc, anywhere on a whole
/// section. `None` where it cannot be read. A node standing at a piece's end under another name is
/// a meet too: two names, one point.
///
/// A curve of a cylinder is where its cylinder and its plane meet, and the node is asked only what
/// the face's surface does not already give: every node of a plane face lies on that plane, every
/// node of a lateral on its cylinder (its corners are that cylinder's pierce names, or named points of
/// a curve it shares). So a plane
/// face asks a node of its curves whether it is on the cylinder, as it always has, and a lateral
/// asks whether it is on the curve's plane.
fn node_inside<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    surf: ClassIx,
    n: NodeId,
    p: &BoundPiece,
) -> Option<bool> {
    use combinatorics::ThetaPlace;
    // A node of another cylinder's surface is a point of that cylinder's lateral, and a point of both
    // laterals is no pierce node: it is named by the two cylinders.
    if let (Some((_, c, _)), Some(k)) = (combinatorics::pierce_name(n), p.cyl())
        && c != k
    {
        return Some(false);
    }
    // On the curve of cylinder `cyl` and plane `plane`: on both surfaces.
    let on_curve = |cyl: usize, plane: usize| -> Option<bool> {
        if surf != ClassIx::Plane(plane) && side_on(jd, cyls, n, plane)? != 0 {
            return Some(false);
        }
        if surf == ClassIx::Cyl(cyl) {
            return Some(true);
        }
        Some(matches!(
            combinatorics::named_point_in_disk(jd, cyls, n, &cyls.get(cyl)?.def)?,
            RingSide::OnBoundary
        ))
    };
    match *p {
        BoundPiece::Segment { ends: [u, v], wall } => match side_on(jd, cyls, n, wall)? {
            0 => on_straight(jd, cyls, surf.plane(), wall, [u, v], n),
            _ => Some(false),
        },
        BoundPiece::Arc {
            ends: [lo, hi],
            cyl,
            plane,
        } => {
            if !on_curve(cyl, plane)? {
                return Some(false);
            }
            match combinatorics::theta_place(jd, cyl, &cyls[cyl].def, lo, hi, n)? {
                ThetaPlace::Inside | ThetaPlace::At(_) => Some(true),
                ThetaPlace::Outside => Some(false),
            }
        }
        BoundPiece::Circle { cyl, plane } => on_curve(cyl, plane),
        BoundPiece::Ruling {
            ends: [u, v],
            cyl,
            side,
            plane,
        } => {
            // On the ruling's plane and its cylinder, the side picks which of the plane's two
            // rulings — a half of the cylinder ([`combinatorics::node_ruling_side`]), which says
            // «on this ruling» only of a point on that plane.
            if !on_curve(cyl, plane)? {
                return Some(false);
            }
            let def = &cyls[cyl].def;
            if combinatorics::node_ruling_side(jd, def, plane, n)? != side {
                return Some(false);
            }
            Some(ruling_place(jd, cyls, def, n, [u, v])? != ThetaPlace::Outside)
        }
    }
}

/// **Where node `n` of a ruling's line stands on the ruling piece `[u, v]`** — by its height along
/// the axis: at an end's height (`At`, the end `u` first), strictly between the ends' (`Inside`),
/// or past them; `None` unread. An end's height on that ruling is the end's point, under whatever
/// name — two names, one point, as at an arc's end.
fn ruling_place<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    def: &nacre_exact::Cylinder<N>,
    n: NodeId,
    [u, v]: [NodeId; 2],
) -> Option<combinatorics::ThetaPlace> {
    use combinatorics::ThetaPlace;
    use core::cmp::Ordering;
    let h = |m: NodeId| combinatorics::axis_param_on_cylinder(jd, cyls, m, def);
    let (hn, hu, hv) = (h(n)?, h(u)?, h(v)?);
    Some(match (hn.cmp_value(&hu)?, hn.cmp_value(&hv)?) {
        (Ordering::Equal, _) => ThetaPlace::At(0),
        (_, Ordering::Equal) => ThetaPlace::At(1),
        (a, b) if a != b => ThetaPlace::Inside,
        _ => ThetaPlace::Outside,
    })
}

/// **Does the line `q ∩ wall` cross cylinder `cyl`'s axis direction** rather than run along it —
/// `None` unread. An end of the segment named as this cylinder's pierce of that very line proves it
/// (the line meets the cylinder at isolated points, so it is no ruling); otherwise the wall's world
/// normal against the axis decides.
fn crosses_axis<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    q: usize,
    wall: usize,
    cyl: usize,
    ends: &[NodeId],
) -> Option<bool> {
    let named = ends.iter().any(|&n| {
        combinatorics::pierce_name(n)
            .is_some_and(|(planes, c, _)| c == cyl && planes.contains(&wall) && planes.contains(&q))
    });
    if named {
        return Some(true);
    }
    let w = jd.world_rat(wall)?;
    let axis = cyls.get(cyl)?.def.dir();
    Some(
        nacre_exact::dot_sign(&[w[0].clone(), w[1].clone(), w[2].clone()], &axis)
            != nacre_exact::Orient::Zero,
    )
}

/// The proven box of a piece: its ends' reach for a straight piece, the arc's own box on its
/// section, the whole section's; unbounded where nothing is proven, which keeps every pair.
fn piece_box<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    p: &BoundPiece,
    pt: &NodeReach,
) -> crate::planes::CacheReach {
    match *p {
        BoundPiece::Segment { ends, .. } | BoundPiece::Ruling { ends, .. } => pt.edge_reach(ends),
        BoundPiece::Arc { ends, cyl, plane } => crate::planes::box_reach(
            cyls.get(cyl)
                .and_then(|c| combinatorics::arc_edge_box(jd, cyls, plane, &c.def, ends)),
        ),
        BoundPiece::Circle { cyl, plane } => {
            crate::planes::box_reach(cyls.get(cyl).and_then(|c| {
                combinatorics::arc_box(jd, plane, &c.def, crate::planes::Theta::Whole)
            }))
        }
    }
}

/// **Do the interiors of two pieces of one face meet?** — after every end, T and overlap has been
/// asked of the nodes ([`node_inside`]); two segments [`pair_meets`] answers itself. `None` where it
/// cannot be read.
fn interiors_meet<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    surf: ClassIx,
    a: &BoundPiece,
    b: &BoundPiece,
) -> Option<bool> {
    use nacre_judge::cylinder::LineMeet;
    match (*a, *b) {
        // [`pair_meets`] answers two segments itself; asked here, it holds rather than answer
        // «no meet» unread.
        (BoundPiece::Segment { .. }, BoundPiece::Segment { .. }) => None,
        (BoundPiece::Segment { ends, wall }, BoundPiece::Arc { ends: arc, cyl, .. })
        | (BoundPiece::Arc { ends: arc, cyl, .. }, BoundPiece::Segment { ends, wall }) => {
            let q = surf.plane();
            let def = &cyls.get(cyl)?.def;
            let [lo, hi] = arc;
            let on_line = |n: NodeId| side_on(jd, cyls, n, wall).map(|x| x == 0);
            let (l0, l1) = (on_line(lo)?, on_line(hi)?);
            // A line meets a circle twice at most: both ends on it, it meets the arc nowhere else.
            if lo != hi && l0 && l1 {
                return Some(false);
            }
            let on_end = if l0 {
                Some(lo)
            } else if l1 {
                Some(hi)
            } else {
                None
            };
            let mut r = Readings::default();
            let cross = r.read(
                combinatorics::arc_crossings(jd, def, wall, q, cyl, true, arc, on_end),
                Vec::new(),
            );
            let touch = r.read(
                combinatorics::arc_touch(jd, cyls, wall, q, cyl, true, arc),
                None,
            );
            for m in cross.into_iter().chain(touch) {
                if r.read(on_straight(jd, cyls, q, wall, ends, m), false) {
                    return Some(true);
                }
            }
            r.end(false)
        }
        (BoundPiece::Segment { ends, wall }, BoundPiece::Circle { cyl, .. })
        | (BoundPiece::Circle { cyl, .. }, BoundPiece::Segment { ends, wall }) => {
            let q = surf.plane();
            let c = cyls.get(cyl)?;
            let def = &c.def;
            // The arrangement's cheap rejection, on its premise (a segment ⊥ the axis).
            if !c.sections_oblique(q)
                && let (Some(p0), Some(p1)) = (
                    combinatorics::node_coords_rat(jd, ends[0]),
                    combinatorics::node_coords_rat(jd, ends[1]),
                )
                && (nacre_exact::same_all(&p0, &p1)
                    || !nacre_exact::segment_meets_cylinder(
                        &p0,
                        &p1,
                        &def.origin(),
                        &def.dir(),
                        def.r2(),
                    ))
            {
                return Some(false);
            }
            let roots: &[combinatorics::QuadRoot] = match jd.line_meet(wall, q, def, false) {
                LineMeet::Pair(_) => &[combinatorics::QuadRoot::Lo, combinatorics::QuadRoot::Hi],
                LineMeet::Tangent(..) => &[combinatorics::QuadRoot::Double],
                LineMeet::Miss | LineMeet::ParallelPlanes => &[],
                _ => return None,
            };
            let mut r = Readings::default();
            for &root in roots {
                let m = NodeId::pierce(wall, q, cyl, root);
                if r.read(on_straight(jd, cyls, q, wall, ends, m), false) {
                    return Some(true);
                }
            }
            r.end(false)
        }
        (
            BoundPiece::Segment { ends, wall },
            BoundPiece::Ruling {
                ends: r, cyl, side, ..
            },
        )
        | (
            BoundPiece::Ruling {
                ends: r, cyl, side, ..
            },
            BoundPiece::Segment { ends, wall },
        ) => {
            let q = surf.plane();
            let def = &cyls.get(cyl)?.def;
            // A wall along the axis is no crossing, rightly: the line is parallel to the ruling —
            // another line, or the same one, whose overlap the nodes answer.
            let m = match combinatorics::crossing_on_ruling(jd, def, wall, q, cyl, side) {
                Ok(m) => m,
                Err(combinatorics::RulingNameFail::NoCrossing) => return Some(false),
                Err(_) => return None,
            };
            // Inside both: a reading that proves it outside either decides.
            let mut readings = Readings::default();
            if !readings.read(on_straight(jd, cyls, q, wall, ends, m), true) {
                return Some(false);
            }
            let on_ruling =
                ruling_place(jd, cyls, def, m, r).map(|p| p != combinatorics::ThetaPlace::Outside);
            if !readings.read(on_ruling, true) {
                return Some(false);
            }
            readings.end(true)
        }
        // Two rulings are parallel lines — of two cylinders, or of one, whose meets are their ends
        // (part 2).
        (BoundPiece::Ruling { .. }, BoundPiece::Ruling { .. }) => Some(false),
        (
            BoundPiece::Arc { .. } | BoundPiece::Circle { .. },
            BoundPiece::Arc { .. } | BoundPiece::Circle { .. },
        ) => {
            // Two curves of two cylinders meet at their ends alone ([`face_bounds_meet`]'s third
            // part says why); two of one cylinder in one plane are one section — the same circle,
            // whose meets are the ends.
            let (cyl, p, w) = (a.cyl()?, a.plane()?, b.plane()?);
            if b.cyl() != Some(cyl) || p == w {
                return Some(false);
            }
            // Two sections meet only where the line of their two planes pierces the cylinder —
            // the points the chart cuts its two lines at ([`combinatorics::section_meets`]).
            let def = &cyls.get(cyl)?.def;
            let mut r = Readings::default();
            for m in combinatorics::section_meets(jd, def, cyl, p, w)? {
                if r.read(meets_inside_both(jd, cyls, a, b, m), false) {
                    return Some(true);
                }
            }
            r.end(false)
        }
        (
            curve @ (BoundPiece::Arc { .. } | BoundPiece::Circle { .. }),
            ruling @ BoundPiece::Ruling {
                cyl, side, plane, ..
            },
        )
        | (
            ruling @ BoundPiece::Ruling {
                cyl, side, plane, ..
            },
            curve @ (BoundPiece::Arc { .. } | BoundPiece::Circle { .. }),
        ) => {
            // Of two cylinders they meet at their ends alone (part 3); a section and a ruling of one plane no plane has
            // (a plane that holds a ruling runs along the axis and has no section).
            let p = curve.plane()?;
            if curve.cyl() != Some(cyl) || p == plane {
                return Some(false);
            }
            // A ruling meets a section where its line crosses the section's plane — the point the
            // arrangement cuts the two at (`rulings.rs`, [`combinatorics::crossing_on_ruling`]).
            let def = &cyls.get(cyl)?.def;
            let m = match combinatorics::crossing_on_ruling(jd, def, p, plane, cyl, side) {
                Ok(m) => m,
                Err(combinatorics::RulingNameFail::NoCrossing) => return Some(false),
                Err(_) => return None,
            };
            meets_inside_both(jd, cyls, &curve, &ruling, m)
        }
    }
}

/// **Is the point `m` where two curves of one cylinder meet inside both** — on an arc's span
/// ([`combinatorics::theta_place`]) or anywhere on a whole section, on a ruling's closed span along
/// the axis ([`ruling_place`]) — other than at a corner both end at: two pieces ending at one corner
/// meet there, at the point their curves meet, so `m` at an end of one that is an end of the other
/// too is that corner, whatever name each spells it by, and no meet. At an end of one only it is a meet (two names, one
/// point — part 2's rule). `None` where it cannot be read.
fn meets_inside_both<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    a: &BoundPiece,
    b: &BoundPiece,
    m: NodeId,
) -> Option<bool> {
    use combinatorics::ThetaPlace;
    // Where `m` stands on piece `p`: outside it, inside, or at its end `i`.
    let place = |p: &BoundPiece| -> Option<ThetaPlace> {
        match *p {
            BoundPiece::Arc {
                ends: [lo, hi],
                cyl,
                ..
            } => combinatorics::theta_place(jd, cyl, &cyls.get(cyl)?.def, lo, hi, m),
            BoundPiece::Circle { .. } => Some(ThetaPlace::Inside),
            BoundPiece::Ruling { ends, cyl, .. } => {
                ruling_place(jd, cyls, &cyls.get(cyl)?.def, m, ends)
            }
            BoundPiece::Segment { .. } => None,
        }
    };
    // Outside either piece decides, though the other is unread.
    let (pa, pb) = (place(a), place(b));
    if pa == Some(ThetaPlace::Outside) || pb == Some(ThetaPlace::Outside) {
        return Some(false);
    }
    let (pa, pb) = (pa?, pb?);
    let corner = |p: ThetaPlace, of: &BoundPiece, other: &BoundPiece| matches!(p, ThetaPlace::At(i) if of.ends().get(i).is_some_and(|e| other.ends().contains(e)));
    Some(!(corner(pa, a, b) || corner(pb, b, a)))
}
