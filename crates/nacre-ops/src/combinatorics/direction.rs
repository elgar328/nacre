use super::*;
use crate::planes::WorldNum;
impl<N: WorldNum> EdgeDir<N> {
    /// A straight direction stated directly. Production makes them through [`dir_at`]; this exists
    /// for fixtures that state a `(carrier, sense)` pair by hand.
    pub(crate) fn new(carrier: usize, sense: i8) -> EdgeDir<N> {
        EdgeDir::Line { carrier, sense }
    }

    /// The travel sense of a straight direction — `None` for an arc, whose direction is not a sign
    /// against a fixed carrier, and for a ruling, whose carrier is not a plane class (the one
    /// reader carries **plane** sub-segment senses forward).
    pub(crate) fn sense(&self) -> Option<i8> {
        match self {
            EdgeDir::Line { sense, .. } => Some(*sense),
            EdgeDir::Arc(_) | EdgeDir::Ruling(_) | EdgeDir::Germ(_) => None,
        }
    }
}

/// **An edge's direction on plane `p`** — its carrier is `wall` and its sense is `+1` when the edge
/// runs along `d = n_p × n_wall`, `-1` against it. The one place a direction is made.
///
/// It returns the sense **paired with the carrier it belongs to** ([`EdgeDir`]) rather than a
/// bare `i8`, so no caller pairs them by hand. (`EdgeDir::new`
/// still states a pair directly — that is for fixtures, and it is the one place a wrong pairing is
/// still spellable.)
///
/// **Made once.** `order_along` is `sign((V_i − V_j)·d)`, so the direction of travel is either
/// `−order_along(from, to)` (invert the result) or `order_along(to, from)` (swap the arguments) —
/// the same value by the antisymmetry of a difference. Two spellings would agree only because two
/// independent inversions cancel, and a change to `order_along`'s convention would move one and
/// not the other.
///
/// **The zero policy lives here, and that is not a matter of taste**: both callers answered a
/// coincidence the same way (`CoincidentNodes`). Where two consumers want *different* answers —
/// the turn's zero, which is a rejection to one and a bucket to the other — the policy stays with
/// them and only the sign is shared (see [`turn`]).
///
/// **Both ends arrive as a name *and* a pin, because a cylinder-pinned one needs both.** The
/// pin says which kind of thing holds the point on `L`; the name says which point. A plane pin
/// carries its own name in its payload, so for it one argument would do — but
/// [`EndPin::Cylinder`] has no payload by design ("the name is read from beside it"), and beside it
/// is here. [`order_pinned`] then picks the road.
pub(crate) fn edge_dir<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    p: usize,
    wall: usize,
    from: (NodeId, EndPin),
    to: (NodeId, EndPin),
) -> Result<EdgeDir<N>, BoolError> {
    // **`None` is `WitnessNotRational`, not `RingNaming`.** A cylinder-pinned end is answered,
    // so what reaches here is `order_pinned`'s own `None` — its doc names the causes. The names
    // chain perfectly; the *value* could not be formed.
    let sense = match order_pinned(jd, cyls, p, wall, from, to) {
        Some(-1) => 1,
        Some(1) => -1,
        Some(_) => return Err(reject(RejectReason::CoincidentNodes)), // two nodes coincide
        None => return Err(reject(RejectReason::WitnessNotRational)),
    };
    Ok(EdgeDir::new(wall, sense))
}

/// **An edge's direction of travel, read at one of its ends** — and the only way a direction is
/// made.
///
/// **`node` is not decoration.** A straight edge's tangent is the same at both ends, so for it "the
/// edge's direction" and "the direction *at* this end" are one thing. An arc's two ends differ —
/// and worse, a direction taken at a node the edge does not even touch is a perfectly legal call
/// that returns a confident, wrong sign.
///
/// So the node comes in and is **checked here, at the one place a direction is born** — not at
/// `turn`, which would have to become fallible and drag `Result` through two sorts, and not at the
/// callers, who would each have to remember. `debug_assert` because "a ring is a chain" is a
/// *producer's* invariant, not an input's: the census runs in both profiles, so the debug one is
/// the instrument.
///
/// **The hoist survives.** `angular_order` builds one direction per outgoing half-edge and sorts
/// on those values; building them inside the comparison instead would re-run `order_along` per
/// comparison (measured on `split_at_crossings`, which asks the same kind of question: 1.5M
/// `dir_sign` calls where 113k are distinct).
pub(crate) fn dir_at<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    p: usize,
    e: &RingEdge<N>,
    node: NodeId,
) -> Result<EdgeDir<N>, BoolError> {
    debug_assert!(
        node == e.node || node == e.to,
        "a direction was asked at a node this edge does not touch — the ring is not a chain, \
         or the caller paired two edges that do not meet"
    );
    match &e.carrier {
        // The carried sense first, and only then the endpoints — which can answer a cut end too
        // ([`order_pinned`] orders a pierce point); the better reason is that the sense is the
        // **splitter's own statement** about a piece it made, taken once for the whole segment and
        // handed to every sub-segment, rather than re-derived per piece from two names.
        // The coincident-endpoint check `edge_dir` makes is not lost with it: the split refuses
        // two crossings at one parameter (`CoincidentNodes`) before any sub-segment is built, which
        // is the only way a carried sense can exist at all.
        Carrier::Plane { .. } => {
            let (carrier, sense) = line_travel(jd, cyls, p, e)?;
            if is_pair_point(node) {
                line_germ(jd, p, carrier, sense)
            } else {
                Ok(EdgeDir::Line { carrier, sense })
            }
        }
        Carrier::Arc(_) | Carrier::Ruling(_) if is_pair_point(node) => {
            germ_at(jd, p, &e.carrier, node)
        }
        Carrier::Arc(a) => arc_at(jd, p, a, node),
        // A ruling's direction is `±m` at both ends — the carrier states the travel, no endpoint
        // order is asked (its ends are pierce points, which have no third plane to order by).
        Carrier::Ruling(r) => Ok(EdgeDir::Ruling(Box::new(RulingDir {
            cyl: r.cyl,
            side: r.side,
            axis: r.def.dir(),
            up: r.up,
        }))),
    }
}

/// **An arc's or a ruling's direction of travel at a point of two cylinders' curve** — the traces of
/// two cylinders on class `p` meet there, so directions of every kind are read in one vocabulary, a
/// tangent and a bend, over the point as stated ([`line_germ`] says a plane edge's).
///
/// On `p` with stored normal `n`, about a cylinder with axis `m`, the radial `g = (x − o)⊥` is square
/// to `m`. The section's counter-clockwise tangent is `sign(n·m)·(n × g)`, a ruling's `±m`. A travel
/// at velocity `t` along the section keeps `|m|²|w|² − (w·m)²` fixed, so the part of its acceleration
/// across `t` in the class, `κ·(n × t)`, has `κ·(|m|²g · (n × t)) = −(|m|²|t|² − (t·m)²)`.
fn germ_at<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    carrier: &Carrier<N>,
    node: NodeId,
) -> Result<EdgeDir<N>, BoolError> {
    use nacre_exact::NumDef;
    let stages = || reject(RejectReason::CylinderStagesDisagree);
    let x = pair_point_at(jd, node).ok_or_else(stages)?;
    let world = jd
        .stored_world_rat(p)
        .ok_or_else(|| reject(RejectReason::WitnessNotRational))?;
    let n: [NumDef; 3] = core::array::from_fn(|i| world[i].stated());
    let way = |v: [NumDef; 3], forward: bool| if forward { v } else { v.map(|c| c.neg()) };
    let zero = || N::int(0).stated();
    Ok(EdgeDir::Germ(Box::new(match carrier {
        Carrier::Ruling(r) => GermDir {
            trace: GermTrace::Ruling(r.cyl, r.side),
            forward: r.up,
            tangent: way(r.def.dir().map(|x| x.stated()), r.up),
            bend: zero(),
        },
        Carrier::Arc(a) => {
            let (o, m) = (a.def.origin(), a.def.dir().map(|x| x.stated()));
            let w: [NumDef; 3] = core::array::from_fn(|i| x[i].sub(&o[i].stated()));
            let (mm, wm) = (NumDef::dot(&m, &m), NumDef::dot(&w, &m));
            // `|m|²g`.
            let g: [NumDef; 3] = core::array::from_fn(|i| mm.mul(&w[i]).sub(&wm.mul(&m[i])));
            let up = match NumDef::dot(&n, &m).sign() {
                nacre_exact::Orient::Zero => return Err(stages()),
                s => s == nacre_exact::Orient::Positive,
            };
            let tangent = way(cross_stated(&n, &g), up == a.ccw);
            let tm = NumDef::dot(&tangent, &m);
            let falls = mm.mul(&NumDef::dot(&tangent, &tangent)).sub(&tm.mul(&tm));
            let bend = falls
                .neg()
                .div(&NumDef::dot(&g, &cross_stated(&n, &tangent)))
                .ok_or_else(stages)?;
            GermDir {
                trace: GermTrace::Section(a.cyl),
                forward: a.ccw,
                tangent,
                bend,
            }
        }
        Carrier::Plane { .. } => return Err(stages()),
    })))
}

/// **Which way a straight edge of two planes runs on `p`** — its wall, and the sense along
/// `n_p × n_wall`. One answer for the whole edge, so no node is asked; [`dir_at`] is the direction at
/// an end. An edge on a cylinder's trace is no such edge (`CylinderStagesDisagree`).
pub(crate) fn line_travel<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    p: usize,
    e: &RingEdge<N>,
) -> Result<(usize, i8), BoolError> {
    let stages = || reject(RejectReason::CylinderStagesDisagree);
    let Carrier::Plane { wall, sense } = &e.carrier else {
        return Err(stages());
    };
    if let Some(sense) = sense {
        return Ok((*wall, *sense));
    }
    match edge_dir(jd, cyls, p, *wall, (e.node, e.from_h), (e.to, e.to_h))? {
        EdgeDir::Line { carrier, sense } => Ok((carrier, sense)),
        _ => Err(stages()),
    }
}

/// A plane edge's direction in the vocabulary of [`germ_at`]: the tangent `sense · (n_p × n_wall)`,
/// and no bend.
fn line_germ<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    wall: usize,
    sense: i8,
) -> Result<EdgeDir<N>, BoolError> {
    let d = stored_line_dir(jd, p, wall).ok_or_else(|| reject(RejectReason::WitnessNotRational))?;
    let forward = sense > 0;
    Ok(EdgeDir::Germ(Box::new(GermDir {
        trace: GermTrace::Line(wall),
        forward,
        tangent: d.map(|c| {
            let c = c.stated();
            if forward { c } else { c.neg() }
        }),
        bend: N::int(0).stated(),
    })))
}

fn cross_stated(
    a: &[nacre_exact::NumDef; 3],
    b: &[nacre_exact::NumDef; 3],
) -> [nacre_exact::NumDef; 3] {
    core::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j].mul(&b[k]).sub(&a[k].mul(&b[j]))
    })
}

/// The turn from one germ to another about the class's stored normal, by their tangents alone.
fn germ_turn<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: &GermDir,
    b: &GermDir,
) -> Option<i8> {
    let world = jd.stored_world_rat(p)?;
    let n: [nacre_exact::NumDef; 3] = core::array::from_fn(|i| world[i].stated());
    Some(
        nacre_exact::NumDef::dot(&n, &cross_stated(&a.tangent, &b.tangent))
            .sign()
            .signum(),
    )
}

/// Whether two germs whose tangents are along one line leave the same way.
fn germs_agree(a: &GermDir, b: &GermDir) -> bool {
    nacre_exact::NumDef::dot(&a.tangent, &b.tangent).sign() == nacre_exact::Orient::Positive
}

/// **The turn two germs that leave one way make by bending**: `b` lies to the left of `a` where it
/// bends more to the left. Each `bend` is over its own `tangent`, so `b`'s is read at `a`'s speed.
fn germ_bend_turn(a: &GermDir, b: &GermDir) -> Option<i8> {
    use nacre_exact::NumDef;
    let speed = NumDef::dot(&a.tangent, &b.tangent).div(&NumDef::dot(&b.tangent, &b.tangent))?;
    Some(b.bend.mul(&speed).sub(&a.bend).sign().signum())
}

/// **An arc's direction of travel at one of its ends** — the curved half of [`dir_at`].
///
/// Everything here is a *cache of the node's name*: [`pierce_meet`] re-solves the point from the
/// name rather than taking a producer's coordinate, and the circle's centre is the axis point at
/// this plane's parameter. The direction itself is never materialized — [`turn`] reads it through
/// one `a + b√c` sign, and the arc's travel in the walk's frame ([`ArcDir::ccw_in_frame`]) is
/// what orients that sign.
fn arc_at<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: &ArcCarrier<N>,
    node: NodeId,
) -> Result<EdgeDir<N>, BoolError> {
    let undecided = || reject(RejectReason::WitnessNotRational);
    // **Two causes, two names.** `pierce_meet` folds four causes into one `None` (its doc), and
    // one of them is a *naming* fact: a three-plane node on an arc means the split shipped the
    // two-names case it exists to refuse. Asking the kind first is what keeps `RingNaming`'s
    // sentence true where it is raised.
    //
    // The other three do not reach here: they would have stopped the split that built this arc,
    // since it re-solves the same pair of classes for the same cylinder.
    // A `match` and not a fallback: a third variant must light this up rather than be
    // rejected under a name that is not its own (`winding`'s `coord_key` states the rule).
    match node.kind() {
        NodeKind::Pierce { .. } => {}
        NodeKind::ThreePlane(_) | NodeKind::PairPoint(_) => {
            return Err(reject(RejectReason::RingNaming));
        }
    }
    // The circle's centre: where the axis pierces this plane. The canonical sign the coefficients
    // carry cancels in the parameter (numerator and denominator both flip), so this one does not
    // need the stored-frame turn that `arc_side` does.
    //
    // Asked before the end because it is `p`'s own question (along the axis, no world
    // statement): the end's name usually carries `p` too, and its meet would call the same cause
    // width. A refusal from the end's other class is not answered here.
    let centre = circle_centre_rat(jd, p, &a.def).map_err(|f| reject(f.reason()))?;
    let at = pierce_meet(jd, a.cyl, &a.def, node)
        .and_then(PiercePoint::into_exact)
        .ok_or_else(undecided)?;
    Ok(EdgeDir::Arc(Box::new(ArcDir {
        cyl: a.cyl,
        at,
        centre,
        axis: a.def.dir(),
        faces_up: crate::planes::frame_faces_up_the_axis(&jd.planes[p], &a.def)
            .ok_or_else(undecided)?,
        ccw: a.ccw,
    })))
}

/// **The direction of the line `L = P ∩ Q`, exactly** — `n_p × n_q` over the two classes' stored
/// normals ([`Judge::stored_world_rat`]), which is the direction [`order_along`] orders the line by. One
/// spelling for every reader that needs the line's direction as a vector rather than as a sign
/// against a third plane: the quadratic order's axis, an arc's tangency, an arc's side.
///
/// **Rational, never read off the plane caches.** A component the truth makes exactly `0`
/// stays `0` here; a cross product of the rounded caches can leave it at a few ulps, and a reader
/// that picks "the first nonzero component" as its axis then compares points that all share that
/// coordinate — two distinct points read as one. `None` when a class has no world description or
/// the product overflows.
pub(crate) fn stored_line_dir<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    q: usize,
) -> Option<[N; 3]> {
    let (np, nq) = (jd.stored_world_rat(p)?, jd.stored_world_rat(q)?);
    nacre_exact::cross3(
        &[np[0].clone(), np[1].clone(), np[2].clone()],
        &[nq[0].clone(), nq[1].clone(), nq[2].clone()],
    )
}

/// The turn at ring node `i`, about the face's **outward** normal: `+1` left, `-1` right.
///
/// **No point is materialized, and no coordinate is read** — the algebra that makes that true
/// lives with the atom, [`turn`], and is not repeated here.
///
/// **It is `0` exactly when the two walls name the same plane.** The node is `P ∩ A ∩ B`, and a
/// point exists there only if the three normals are independent — so with two genuinely different
/// planes the determinant cannot vanish. Two edges through one node whose lines are parallel are
/// two edges on **one** line, and that is the straight stretch a ring can arrive as (the
/// arrangement names a point wherever a feature crosses an edge).
///
/// **"Same plane" is not "same class".** Aliasing lets two classes name one plane, which is why
/// `angular_order` folds them (`Aliases::canon_wall`) and still keeps an honest `UnorderedEdges`
/// for the pair aliasing did not reach.
///
/// A ring is not convex, so this is **not** the winding — at a reflex node it is its
/// opposite. [`loop_winding`] asks it at a hull vertex, where the two agree.
// No product caller: `loop_winding` orders the extreme node's departures instead. Its tests ask
// this at a hull vertex, where the turn and the winding agree.
#[cfg(test)]
pub(crate) fn turn_at<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    p: usize,
    ring: &[RingEdge<N>],
    i: usize,
) -> Result<i8, BoolError> {
    let n = ring.len();
    // Both read **at this node** — the one they share. For a straight edge that is today's
    // answer either way; naming it is what makes an arc's two ends tellable apart.
    let arriving = dir_at(jd, cyls, p, &ring[(i + n - 1) % n], ring[i].node)?;
    let leaving = dir_at(jd, cyls, p, &ring[i], ring[i].node)?;
    match turn(jd, p, &arriving, &leaving)? {
        0 => Err(reject(RejectReason::StraightAngle)),
        t => Ok(t),
    }
}

/// **Do two carriers give one direction on `P`?** — `P ∩ a` and `P ∩ b` are parallel.
///
/// **`parallel`, not `collinear`, and the difference is the caller's.** Two parallel lines are
/// the same line only when they share a point; `arrangement`'s wall direction families ask it of
/// walls that share none — their own comment says so: *"Same family ⇒ the two lines are parallel
/// and meet in no point."* The premise belongs to whoever has it.
///
/// **The same primitive answers a different question elsewhere and that is left alone.**
/// `plane_pair_dir_sign(p, wall, c) != 0` also spells "does this third plane *cut* the line" — a
/// fact about whether a **point** can be named on it, not about an edge's direction. Same
/// arithmetic, different sentence; folding them would put one name on two propositions.
pub(crate) fn parallel_carriers<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: usize,
    b: usize,
) -> bool {
    jd.plane_pair_dir_sign(p, a, b) == 0
}

/// **Two directions along one carrier, running opposite ways** — the `π` end of the angular order.
///
/// **It is not "the angle is π"**, and the guard that makes it one stays with the caller:
/// [`angular_order`] asks this only inside the bucket where the turn already came
/// back `0`. Pulled out of that guard the predicate answers a different question, because two
/// directions on *different* carriers can also be collinear (aliasing that `Aliases::canon_wall` did not
/// reach), and those belong in the `0` bucket rather than the `π` one. For two directions at one
/// node it needs no guard to be true when it says yes — one carrier through a shared point is one
/// line or one circle — which is how [`loop_winding`] reads it, through [`one_carrier_pole`]: an
/// outgoing departure that is the reverse of an arrival on one carrier is an antenna.
pub(crate) fn antiparallel<N: WorldNum>(a: &EdgeDir<N>, b: &EdgeDir<N>) -> bool {
    match (a, b) {
        (
            EdgeDir::Line {
                carrier: ca,
                sense: sa,
            },
            EdgeDir::Line {
                carrier: cb,
                sense: sb,
            },
        ) => ca == cb && sa != sb,
        // The two arcs of one circle meeting at one node are tangent by construction, so the
        // only question left is which way each travels. **They are at one node by construction**
        // too — a fan is built from a single vertex — which is why nothing here has to compare
        // positions (the sign of `s` is no stand-in for "same node": two different nodes can share
        // it).
        (EdgeDir::Arc(x), EdgeDir::Arc(y)) => x.cyl == y.cyl && x.ccw != y.ccw,
        // One ruling, opposite travel — the straight reading of the arc arm above. Two *different*
        // rulings are parallel lines and share no node, so `(cyl, side)` identity is the "one
        // carrier" premise, same as `ca == cb` for lines.
        (EdgeDir::Ruling(x), EdgeDir::Ruling(y)) => {
            x.cyl == y.cyl && x.side == y.side && x.up != y.up
        }
        (EdgeDir::Germ(x), EdgeDir::Germ(y)) => x.trace == y.trace && x.forward != y.forward,
        // **A line and an arc are never the π pole here, and the reason is upstream**: this is
        // asked only where the turn already came back `0`, and a `0` turn against an arc means the
        // segment is *tangent* at that node — while the split cuts only at **transversal**
        // crossings. So `false` is not a shrug: it sends the pair to the `0` bucket, where
        // `angular_order`'s `UnorderedEdges` names the surprise rather than ranking it. The same
        // sentence covers a line against a ruling (their `0` is a parallel-concurrency
        // degeneracy) and a ruling against an arc (a node they share is a germ's).
        _ => false,
    }
}

/// **The signed turn between two directions at a point of plane `p`**, about that face's outward
/// normal — `+1` left, `-1` right, `0` collinear. The one place the sign is made.
///
/// Each direction is given as `(wall, dir)`: the plane it rides beside `p`, and [`edge_dir`]'s
/// sign along `n_p × n_wall`. **No point is materialized and no coordinate is read** — the two
/// directions are `s_a·(n_p × n_a)` and `s_b·(n_p × n_b)`, and
///
/// ```text
///   (n_p × n_a) × (n_p × n_b) = n_p · det[n_p, n_a, n_b]      (a×b)×(a×c) = a·det(a,b,c)
///     ⇒  turn = s_a · s_b · sign(det[n_p, n_a, n_b]) · orient_sign(p)
/// ```
///
/// where `sign(det[…])` is `plane_pair_dir_sign`, already exact. The derivation is spelled
/// **here and nowhere else**, and this function is the one place the product computes it.
///
/// **`0` comes back as `0`, on purpose.** [`angular_order`] (through [`departure_turn`])
/// buckets it as the `0`/π pole and only rejects a *pair* of them; the test-only `turn_at` calls it
/// a [`RejectReason::StraightAngle`]. Deciding here would hand one caller a rule that is not its
/// own. By the same test, [`edge_dir`]'s zero *does* live in the
/// atom — both of its callers answer it identically.
///
/// **What arcs will widen, and what they will not.** A circle's tangent rides no plane, so an
/// arc arrives as a direction this signature cannot spell: what grows is the **input type**, not
/// the skeleton around it — the identity above becomes a cross product with one quadratic factor,
/// whose sign closes over `QuadVal::sign` (the tangent `m × (p − o)` is *linear* in the pierce
/// point, so no biquadratic is needed; two tangents at one vertex are quadratic, and that is two
/// traces of two cylinders meeting on their plane, whose directions there are germs,
/// [`EdgeDir::Germ`]).
///
/// **What catches a mistake here, measured.** Negating this product fails **83** tests — but
/// *not* `arrangement`'s `angular_order_…_ccw` nor `a_reflex_node_turns_against_its_ring`, the two
/// that look like its unit goldens. Those build their fixture's ring with the same rule they then
/// read, so a global sign error flips twice and cancels: they pin relative structure, not the
/// convention. The convention is pinned end-to-end (volumes, cavities, nesting) — so a "tidy-up"
/// that drops the `frame_sign` factor will come back red, just not where a reader would look
/// first. (Dropping only `frame_sign` fails 11, all end-to-end — so the corpus does reach
/// `Reversed` faces. What that measures about the unit tests is narrower than it looks: **no unit
/// assertion is sensitive to that factor**, which is not the same as "no unit fixture reaches a
/// reversed face".)
///
/// **Two more places read the direction's representation, and they are not this atom.** Each is a
/// named function beside this one, so the next widening is a `match` the compiler points at rather
/// than a list a reader has to trust:
/// - [`antiparallel`] — the π pole in `angular_order` ("same wall, opposite sign"), which for arcs
///   becomes "same circle, opposite tangent";
/// - [`ruling_pole`] — a plane-pair line and a ruling that are one line, leaving opposite ways.
///
/// ([`parallel_carriers`] answers `arrangement::split_at_crossings`' wall direction families from
/// plane classes alone, not from this representation.)
///
/// **[`turn`] and [`antiparallel`] answer for arcs, and the arity question is settled where it
/// belongs.** For a straight edge the tangent is the same at both ends, so "the edge's direction"
/// and "the direction *at* this endpoint" coincide and nothing has to tell them apart; an arc's two
/// ends differ. That is [`dir_at`]'s `node`, not a wider argument list here — the direction arrives
/// already bound to the end it was read at, so the sites above compare two directions and nothing
/// else.
pub(crate) fn turn<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: &EdgeDir<N>,
    b: &EdgeDir<N>,
) -> Result<i8, BoolError> {
    let frame = jd.planes[p].frame_sign;
    Ok(match (a, b) {
        (
            EdgeDir::Line {
                carrier: ca,
                sense: sa,
            },
            EdgeDir::Line {
                carrier: cb,
                sense: sb,
            },
        ) => sa * sb * jd.plane_pair_dir_sign(p, *ca, *cb) * frame,
        // **A segment against an arc needs no new primitive, and the algebra says why.**
        // The arc is the cylinder's section by `P` — a circle across the axis, an ellipse on an
        // oblique plane. Its counter-clockwise tangent at `x` is `T = sign(n_P·m)·(n_P × g)`, `g`
        // the radial `(x − c)⊥` ([`nacre_exact::quad::ccw_tangent_side`]), the segment's
        // direction `d = n_P × n_carrier` lies in `P` (`d · n_P = 0`), and BAC-CAB collapses the
        // cross product:
        //
        //   (d × (n_P × g)) · n_P = (n_P (d·g) − g (d·n_P)) · n_P = (d·g)|n_P|²
        //
        // so the turn about `n_P` is `sign(d · g)` times `sign(n_P·m)`; about the face's outward
        // `frame_sign · n_P`, for the arc's own travel, `sign(n_P·m)` meets `frame_sign` and `ccw`,
        // and those are [`ArcDir::ccw_in_frame`]. What remains is **one** `a + b√c` question, and
        // [`nacre_exact::quad::axial_side`] is exactly it: the plane through the axis with normal
        // `d⊥`, measured at the pierce point.
        (EdgeDir::Line { carrier, sense }, EdgeDir::Arc(arc)) => {
            sense * arc_side(jd, p, *carrier, arc)?
        }
        (EdgeDir::Arc(arc), EdgeDir::Line { carrier, sense }) => {
            -sense * arc_side(jd, p, *carrier, arc)?
        }
        // Two arcs of one circle at one node are tangent: no turn to read. (Two *different*
        // circles meet at a named point of their cylinders' curve alone, where every direction is a
        // germ (`arrangement::pair_contact`'s module doc).)
        (EdgeDir::Arc(_), EdgeDir::Arc(_)) => 0,
        // **A segment against a ruling collapses the same way the arc arm did.** The ruling's
        // direction is `±m` and it lies *in* the class (`m · n_P = 0`), so BAC-CAB leaves
        //
        //   (d × m) · n_out = ((n_P × n_ca) × m) · n_out = (n_ca (m·n_P) − n_P (m·n_ca)) · n_out
        //                   = −(m · n_ca) (n_P · n_out)
        //
        // — one rational dot sign, times the same `frame` factor the line×line arm carries
        // (`n_P` here is the canonical spelling and the turn's reference is the face's outward
        // normal; their sign relation is `frame_sign`, entering **once** because `n_P` appears
        // once). `n_ca` appears once *and* once inside the sense's own definition
        // (`d = sense · (n_P × n_ca)`), so those two flips cancel — the arm needs only that
        // `sense` and the coefficients read the **same** `n_ca` ([`Judge::world_rat`], the
        // canonical spelling `dir_sign` speaks).
        (EdgeDir::Line { carrier, sense }, EdgeDir::Ruling(r)) => {
            sense * ruling_line_turn(jd, p, *carrier, r)? * frame
        }
        (EdgeDir::Ruling(r), EdgeDir::Line { carrier, sense }) => {
            -sense * ruling_line_turn(jd, p, *carrier, r)? * frame
        }
        // All rulings on one class run along `±m`: parallel, no turn — the `0` bucket, where
        // `antiparallel` separates the π pole (same ruling, opposite travel).
        (EdgeDir::Ruling(_), EdgeDir::Ruling(_)) => 0,
        // A ruling and an arc meet at no other node than a germ's: their classes demand the axis
        // along `P` and across it respectively, so the node lies on two distinct cylinders — a named
        // point of their curve (different operands, `arrangement::pair_contact`) or a point of two
        // faces of one valid operand, which do not cross. `0` sends a surprise to the bucket whose
        // walk names it (`UnorderedEdges`) rather than ranking it.
        (EdgeDir::Ruling(_), EdgeDir::Arc(_)) | (EdgeDir::Arc(_), EdgeDir::Ruling(_)) => 0,
        (EdgeDir::Germ(x), EdgeDir::Germ(y)) => {
            germ_turn(jd, p, x, y).ok_or_else(|| reject(RejectReason::WitnessNotRational))? * frame
        }
        // Every direction at a point of two cylinders' curve is a germ.
        (EdgeDir::Germ(_), _) | (_, EdgeDir::Germ(_)) => {
            return Err(reject(RejectReason::CylinderStagesDisagree));
        }
    })
}

/// `turn(line, ruling)` with the line's sense factored out — the `−sign(m · n_carrier)` the
/// derivation above collapses to, times the ruling's travel.
///
/// **The overall sign is measured**: negating it turns the through-boss volume
/// oracles red (all five production fixtures). The BAC-CAB derivation alone would not lock it —
/// the walk's both-handedness try
/// absorbs a global flip; the panel population reads it for real.
fn ruling_line_turn<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    carrier: usize,
    r: &RulingDir<N>,
) -> Result<i8, BoolError> {
    debug_assert!(
        jd.world_rat(p)
            .map(|n| {
                nacre_exact::dot_sign(&[n[0].clone(), n[1].clone(), n[2].clone()], &r.axis)
                    == nacre_exact::Orient::Zero
            })
            .unwrap_or(true),
        "a ruling direction on a class its axis does not lie in"
    );
    // The **stored** spelling, like every factor the walk's atoms read (`arc_side`'s
    // canonical→stored turn is measured-locked): `sense` is made against the stored frame, so
    // the carrier coefficients here must be too — the canonical name opposes it on half the
    // classes.
    let Some(n) = jd.stored_world_rat(carrier) else {
        return Err(reject(RejectReason::WitnessNotRational));
    };
    let dot = nacre_exact::dot_sign(&[n[0].clone(), n[1].clone(), n[2].clone()], &r.axis);
    let up = if r.up { 1 } else { -1 };
    // `m · n_carrier = 0` means the segment's line is parallel to the ruling — no crossing could
    // have put them at one node, so a `0` here is the degenerate concurrency the walk's
    // `UnorderedEdges` bucket names.
    Ok(-up * dot.signum())
}

/// `turn(line, arc)` with the line's sense factored out — the `sign(d·(x−c))` above, times the
/// arc's travel in the walk's frame ([`ArcDir::ccw_in_frame`]).
///
/// **It is a `Result`, and that is deliberate.** A `0` for both "collinear" and "the arithmetic ran
/// out" reads to a caller as collinear, so a width failure comes back as a *shape* answer. The two
/// are different facts and this says so.
///
/// **Which of its factors the corpus actually locks, measured by red probe** — because "the
/// suite is green" says nothing about a sign no fixture can see:
///
/// | factor | probe | verdict |
/// |---|---|---|
/// | the whole sign | negate the result | **invisible** — this same atom feeds both the cyclic order and the winding, and the walk tries both handednesses, so a *global* flip is absorbed by trying the other one |
/// | `ccw` | read `faces_up` alone | **locked** — the two arcs at a crossing collapse into one bucket, `UnorderedEdges` |
/// | the canonical→stored turn | use [`Judge::world_rat`] | **locked** — one class in the corpus
/// disagrees, and that class's walk merges four cells into one 8-half-edge orbit. The contour
/// count passes it; `arrangement::walk_cells`' Euler condition is what refuses it |
/// | `faces_up`'s axis half (`plus_t_is_above`) | read the frame half alone, `ccw · frame_sign` | **locked** — the unmoved corpus already: 163 lib tests turn red, on the walk's own refusals (`UnorderedEdges`, `RingOrientation`, `LabelConflict`, `StraightAngle`) or at the disk-side watcher (`disk_side_probe::record`, *"the disk-side rule and the figure beside the arc disagree"*) |
/// | `faces_up`'s frame half (`frame_sign`) | read the axis half alone, `ccw_in_frame · frame_sign` | **locked** — the commuting oracle's always-on subset turns red on 126 of 432 cells (`t(−4,−4,−2)` puts the plate's caps on a seed plane, `frame_sign = −1`), 48 at the same watcher and 78 as `RingOrientation`; 79 lib tests in all |
///
/// The last two are derived, not guessed (the algebra is above). Both rows read
/// «unexercised — `+1`/`true` on every class reached» without a fixture made for them: a face
/// lies on a seed plane
/// with its outward along +axis under a translation as ordinary as `t(−4,−4,−2)`, but the
/// corpus does not contain the population a rule needs until a fixture adds it.
///
/// **The `sense` a split carries is locked too.** Flipping the sense a
/// split carries onto its sub-segments (`Carrier::Plane::sense`) attaches the arcs to the wrong
/// cells, and nothing in the walk sees it — the cell count and the contour count both come out
/// right. Its first reader is neither `nest_cells`' root choice nor
/// `label_cells`' keep decision (every order-independent summary of the labels is identical
/// because the two 3-cells *swap* labels). It is `emit_faces`, where the ring comes out the exact
/// reverse, and `bands`' arc fence pins it there through `ClassAudit::outer_rings`.
///
/// The table's first row holds against that lock too: negating the
/// whole result leaves the whole crate green. A global flip really is absorbed.
/// **At a node where a line and an arc are tangent, do their travel directions agree?** — the
/// sign of `d · t`: `d` the line's travel direction (`sense` along [`stored_line_dir`] — the
/// direction [`order_pinned`] orders by and [`arc_side`] reads), and `t` the arc's travel tangent
/// at its node `N` — `way` (`+1` for counter-clockwise travel about the axis `m`) times the
/// section's counter-clockwise tangent in `P`
/// ([`nacre_exact::quad::ccw_tangent_side`]; `m × (N − c)` when `P` is across the axis), formed in
/// one radical from `N = base + s·dir`.
///
/// Asked only where [`turn`] is `0` for the pair — the line is tangent to the circle at `N`, so
/// the two directions are parallel and the dot decides. `Some(false)`: **opposite** — a smooth
/// join, the ring runs straight through, two departures are a half turn apart. `Some(true)`:
/// the **same** way — the ring doubles back along the arc, or two departures leave together, and
/// then which comes first is curvature's answer ([`tangent_codirected_turn`]). `None` is a zero
/// dot (not tangent after all) or overflow.
///
/// A fillet's or a slot's wall meets its cylinder exactly so, at a corner whose
/// root is `Double`; the angular order reads the pair as a tie (`UnorderedEdges`) and the winding
/// walk as doubling back (`StraightAngle`) because [`antiparallel`] has no line–arc arm — the
/// structure cannot tell, only the geometry can, and this is where it is asked once.
pub(crate) fn tangent_travel_agrees<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    carrier: usize,
    sense: i8,
    arc: &ArcDir<N>,
) -> Option<bool> {
    let d = stored_line_dir(jd, p, carrier)?;
    let n = jd.stored_world_rat(p)?;
    let (line, s) = &arc.at;
    let way = if arc.ccw { 1i8 } else { -1 };
    match nacre_exact::quad::ccw_tangent_side(
        &[n[0].clone(), n[1].clone(), n[2].clone()],
        &d,
        &arc.centre,
        &arc.axis,
        (line, s),
    )? {
        1 => Some(sense * way > 0),
        -1 => Some(sense * way < 0),
        _ => None,
    }
}

/// Whether two **departures** from one node are a half turn apart by tangency — a line and an
/// arc tangent at the node, the arc leaving opposite to the line. The structural
/// [`antiparallel`] cannot see it; [`tangent_travel_agrees`] can. `Ok(false)` for any other pair.
pub(crate) fn tangent_pole<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: &EdgeDir<N>,
    b: &EdgeDir<N>,
) -> Result<bool, BoolError> {
    let (line, arc) = match (a, b) {
        (EdgeDir::Line { carrier, sense }, EdgeDir::Arc(arc))
        | (EdgeDir::Arc(arc), EdgeDir::Line { carrier, sense }) => ((*carrier, *sense), arc),
        _ => return Ok(false),
    };
    if turn(jd, p, a, b)? != 0 {
        return Ok(false);
    }
    Ok(tangent_travel_agrees(jd, p, line.0, line.1, arc) == Some(false))
}

/// **Two departures along one carrier, leaving opposite ways** — one line class, one circle, one
/// ruling ([`antiparallel`]), or a plane-pair line and the ruling it is ([`ruling_pole`]). Asked of
/// a ring's outgoing departure against an incoming one turned back, it says the two are one ray:
/// an antenna, whose contributions cancel. At a point of two cylinders' curve the traces are germs,
/// and two straight ones square to nothing run along one line: a ruling and a plane's line, or two
/// planes' lines of one pencil.
pub(crate) fn one_carrier_pole<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: &EdgeDir<N>,
    b: &EdgeDir<N>,
) -> Result<bool, BoolError> {
    if let (EdgeDir::Germ(x), EdgeDir::Germ(y)) = (a, b) {
        let straight = |g: &GermDir| !matches!(g.trace, GermTrace::Section(_));
        return Ok(antiparallel(a, b)
            || straight(x) && straight(y) && turn(jd, p, a, b)? == 0 && !germs_agree(x, y));
    }
    Ok(antiparallel(a, b) || ruling_pole(jd, p, a, b)?)
}

/// **Two departures a half turn apart** — [`one_carrier_pole`], or a line and an arc tangent at
/// the node with the arc leaving the other way ([`tangent_pole`]). The `π` end of
/// [`angular_order`]'s buckets, asked where [`departure_turn`] already came back `0`. (The two
/// non-structural arms read disjoint pairs — line–ruling, line–arc — so their order is no
/// answer's.)
pub(crate) fn departure_pole<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: &EdgeDir<N>,
    b: &EdgeDir<N>,
) -> Result<bool, BoolError> {
    if let (EdgeDir::Germ(x), EdgeDir::Germ(y)) = (a, b) {
        return Ok(turn(jd, p, a, b)? == 0 && !germs_agree(x, y));
    }
    Ok(one_carrier_pole(jd, p, a, b)? || tangent_pole(jd, p, a, b)?)
}

/// **The turn from one departure to another at their shared node, the curvature tie read.**
/// [`turn`], and where that is `0` because a line and an arc leave tangent and the same way, the
/// turn their bending makes ([`tangent_codirected_turn`]) — the arc bends off the line towards its
/// centre. The one comparator [`angular_order`] sorts a node's departures by.
pub(crate) fn departure_turn<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: &EdgeDir<N>,
    b: &EdgeDir<N>,
) -> Result<i8, BoolError> {
    let t = turn(jd, p, a, b)?;
    if t != 0 {
        return Ok(t);
    }
    if let (EdgeDir::Germ(x), EdgeDir::Germ(y)) = (a, b) {
        if x.trace == y.trace || !germs_agree(x, y) {
            return Ok(0);
        }
        let bend = germ_bend_turn(x, y).ok_or_else(|| reject(RejectReason::CylinderStagesDisagree));
        return Ok(bend? * jd.planes[p].frame_sign);
    }
    Ok(tangent_codirected_turn(jd, p, a, b)?.unwrap_or(0))
}

/// **A line and an arc leaving one node tangent and the same way** — the turn from `a` to `b`
/// that their curvature makes: the line runs straight on and the arc bends towards its centre, so
/// the arc lies counter-clockwise of the line (about the face's outward normal) exactly when its
/// centre is on the line's left. That is the sign [`arc_side`] multiplies a radial side by —
/// [`ArcDir::ccw_in_frame`], the arc's travel about the axis read in the face's frame — with
/// the radial factor gone, because at a tangency the line runs along the circle, not across it.
/// A keyhole's cap: the box's wall tangent to the bore's rim at the corner where the box's
/// other wall stands on the rim. `Ok(None)` for any other pair — a turn that is not `0`, or two
/// departures a half turn apart ([`tangent_pole`]).
pub(crate) fn tangent_codirected_turn<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: &EdgeDir<N>,
    b: &EdgeDir<N>,
) -> Result<Option<i8>, BoolError> {
    let (line, arc, arc_second) = match (a, b) {
        (EdgeDir::Line { carrier, sense }, EdgeDir::Arc(arc)) => ((*carrier, *sense), arc, true),
        (EdgeDir::Arc(arc), EdgeDir::Line { carrier, sense }) => ((*carrier, *sense), arc, false),
        _ => return Ok(None),
    };
    if turn(jd, p, a, b)? != 0 {
        return Ok(None);
    }
    match tangent_travel_agrees(jd, p, line.0, line.1, arc) {
        Some(true) => {}
        Some(false) => return Ok(None),
        None => return Err(reject(RejectReason::WitnessNotRational)),
    }
    let arc_left = arc.ccw_in_frame();
    Ok(Some(if arc_second { arc_left } else { -arc_left }))
}

/// Whether two **departures** from one node are a half turn apart along one straight line — a
/// plane-pair line and a ruling that are the same line (two planes along a cylinder's axis meeting
/// on it, [`crate::planes::SharedRuling`]), leaving opposite ways: the segment that runs on past
/// the lateral's cap, and the ruling piece it continues. The structural [`antiparallel`] cannot
/// see it (one carrier is a plane class, the other a cylinder); the directions can — the line's
/// is `sense · (n_P × n_carrier)` in the stored frame ([`stored_line_dir`], the frame `sense` is
/// made in), the ruling's `±m`. `Ok(false)` for any other pair.
pub(crate) fn ruling_pole<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: &EdgeDir<N>,
    b: &EdgeDir<N>,
) -> Result<bool, BoolError> {
    Ok(line_along_ruling(jd, p, a, b)? == Some(false))
}

/// For a line and a ruling at one node that lie on **one** line (their turn is `0`): whether they
/// travel the same way. `None` for any other pair.
fn line_along_ruling<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    a: &EdgeDir<N>,
    b: &EdgeDir<N>,
) -> Result<Option<bool>, BoolError> {
    let ((carrier, sense), r) = match (a, b) {
        (EdgeDir::Line { carrier, sense }, EdgeDir::Ruling(r))
        | (EdgeDir::Ruling(r), EdgeDir::Line { carrier, sense }) => ((*carrier, *sense), r),
        _ => return Ok(None),
    };
    if turn(jd, p, a, b)? != 0 {
        return Ok(None);
    }
    let way = match stored_line_dir(jd, p, carrier) {
        Some(d) => match nacre_exact::dot_sign(&d, &r.axis).signum() {
            // A zero turn puts the line along the axis, so `d · m` cannot vanish; if it does, the
            // pair is not the shape this answers.
            0 => return Ok(None),
            s => s,
        },
        // A class with no world statement (a sectioned class here): the same product on the
        // stored facings' intervals, which a line along the axis keeps away from zero. A named
        // pair whose product fails (a wide name, an overflow) is not sent to the intervals.
        None if jd.planes[p].world.is_err() || jd.planes[carrier].world.is_err() => jd
            .stored_line_along(p, carrier, &r.axis)
            .ok_or_else(|| reject(RejectReason::WitnessNotRational))?,
        None => return Err(reject(RejectReason::WitnessNotRational)),
    };
    Ok(Some((way * sense > 0) == r.up))
}

fn arc_side<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    carrier: usize,
    arc: &ArcDir<N>,
) -> Result<i8, BoolError> {
    let wide = || reject(RejectReason::WitnessNotRational);
    let ArcDir {
        at, centre, axis, ..
    } = arc;
    // **Stored-frame normals, not the canonical ones.** `d` is read in the stored frame, the one
    // [`ArcDir::ccw_in_frame`] turns into the walk's by `frame_sign`; `Judge::world_rat` speaks the
    // canonical one and points the other way on half the classes. See
    // [`Judge::stored_world_rat`].
    let d = stored_line_dir(jd, p, carrier).ok_or_else(wide)?;
    // The radial at the node against `d` — the plane through the axis with normal `d⊥`. Across the
    // axis `d ⊥ m` and that is the plane through the circle's centre with normal `d`; on an oblique
    // section the node sits off the centre's height, and only the radial part of `N − c` says
    // which side of the line the arc bulges to.
    //
    // `0`: the segment is **tangent** to the arc at this node. The split cuts only at transversal
    // crossings, so this is a shape the producer should not have made — but it is still a *shape*
    // answer, and `0` is what the callers read as "collinear".
    let side = nacre_exact::quad::axial_side(&d, centre, axis, (&at.0, &at.1)).ok_or_else(wide)?;
    Ok(side * arc.ccw_in_frame())
}

/// **The way out a face's walk takes from an arrival** — of the departures `ways` leaving one
/// node, the first clockwise from the arrival turned back (`back`): the walk keeps the face on its
/// left, so it leaves by the departure that bounds the face's wedge on the arrival's other side.
/// The coplanar merge walks a merged face by it, and a result face's loop must agree with it
/// wherever the loop passes a node more than once (`assembly::face_bounds_meet`). Ordered by
/// [`angular_order`] — ties by curvature, and two departures on one ray are `UnorderedEdges`.
/// Returns an index into `ways`.
pub(crate) fn way_out<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    back: &EdgeDir<N>,
    ways: &[EdgeDir<N>],
) -> Result<usize, BoolError> {
    let mut dirs = Vec::with_capacity(ways.len() + 1);
    dirs.push(back.clone());
    dirs.extend(ways.iter().cloned());
    // The order starts at `back` (index 0), so its last entry is `back`'s clockwise neighbour.
    match angular_order(jd, p, &dirs)?.last() {
        Some(&k) if k > 0 => Ok(k - 1),
        _ => Err(reject(RejectReason::UnorderedEdges)),
    }
}

/// **A way out of a corner of a lateral's chart** — down or up the ruling through it, or along a
/// line leaving it `+θ` (`East`) or `−θ` (`West`), the line named by whatever the caller orders
/// heights by.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ChartWay<K> {
    Down,
    East(K),
    Up,
    West(K),
}

/// **The way out a lateral's walk takes from an arrival** — the chart's [`way_out`]: of the ways
/// `ways` leaving one corner, the first clockwise from the arrival turned back (`back`), which keeps
/// the region on the left. Where the region touches itself at a corner, each visit pairs the two
/// edges of its own sector, so a cycle passes that corner once per sector — one cycle, the
/// spelling the pinch check reads loops under (`nacre_topo::nonmanifold_vertices`). The chart walks
/// its cycles by it (`cyl_chart::regions`), and a result lateral's loop must agree with it wherever
/// the loop passes a node more than once (`assembly::face_bounds_meet`).
///
/// The ways counter-clockwise from `−z`: down the ruling, the lines leaving `+θ` from the lowest to
/// the highest just after the corner, up the ruling, the lines leaving `−θ` from the highest to the
/// lowest just before it — `height(east, a, b)` orders two lines leaving on one side (`a` against
/// `b`, `Less` lower), so the heights are the angles. A way along the arrival turned back comes
/// last; among ways at one place the first wins. With one line each way this is left, straight,
/// right, back. `None` where `height` cannot answer, or no way leaves.
pub(crate) fn chart_way_out<K: Copy>(
    back: ChartWay<K>,
    ways: &[ChartWay<K>],
    height: impl Fn(bool, K, K) -> Option<core::cmp::Ordering>,
) -> Option<usize> {
    use core::cmp::Ordering;
    let quarter = |w: ChartWay<K>| match w {
        ChartWay::Down => 0u8,
        ChartWay::East(_) => 1,
        ChartWay::Up => 2,
        ChartWay::West(_) => 3,
    };
    // Counter-clockwise from `−z`: `Less` when `a` comes first.
    let ccw = |a: ChartWay<K>, b: ChartWay<K>| -> Option<Ordering> {
        match (a, b) {
            (ChartWay::East(x), ChartWay::East(y)) => height(true, x, y),
            (ChartWay::West(x), ChartWay::West(y)) => height(false, y, x),
            _ => Some(quarter(a).cmp(&quarter(b))),
        }
    };
    // The nearest clockwise from `back` is the last counter-clockwise before it, or, with none
    // before it, the last of all; a way at `back`'s own place only when nothing else leaves.
    let mut best: Option<(usize, u8)> = None;
    for (i, &w) in ways.iter().enumerate() {
        let tier = match ccw(w, back)? {
            Ordering::Less => 2u8,
            Ordering::Greater => 1,
            Ordering::Equal => 0,
        };
        let better = match best {
            None => true,
            Some((_, t)) if tier != t => tier > t,
            Some((j, _)) => ccw(w, ways[j])? == Ordering::Greater,
        };
        if better {
            best = Some((i, tier));
        }
    }
    best.map(|(i, _)| i)
}

/// CCW cyclic order of the edges around one arrangement vertex on plane class `w`, **read from no
/// coordinate**. Each edge rides a line `w ∩ fp` and runs in direction `s·(n_w × n_fp)`; it is
/// given as `(fp, s)`. The signed turn between edges i and j is [`departure_turn`], the half turn
/// [`departure_pole`], and the order is [`cyclic_order`]'s. Returned indices are the CCW order
/// starting at `edges[0]`.
///
/// **What it relies on, and who supplies it.** Two edges leaving one vertex with a `0` turn are on
/// one line — parallel plus a shared point — and then they have no cyclic order to read. Upstream
/// makes that impossible in two places: `merge_coincident` folds an edge traced twice (its own doc
/// names this bucket as the reason), and `Aliases::canon_wall` folds two walls that carry one line
/// so they arrive under a single `fp`. Collinear same-direction overlap is resolved earlier
/// still, by `split_at_crossings`.
///
/// **That reliance is checked, not assumed.** `Aliases::record` learns a line only where its
/// planes are recorded passing through one point, and that every same-line wall pair is recorded
/// so is not established — so a `0` turn that survives to here is an honest `UnorderedEdges`
/// reject rather than an order picked arbitrarily. Measured: it fires nowhere in the suite, and
/// disabling `Aliases::canon_wall` makes the four-plane concurrency model reject, which is what
/// says the reliance is real and the check reaches it.
pub(crate) fn angular_order<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    w: usize,
    edges: &[EdgeDir<N>],
) -> Result<Vec<usize>, BoolError> {
    // The comparator the winding reads too ([`departure_turn`]), which is what keeps the two
    // from drifting; the `0` it returns is *this* function's to interpret — here it is the `0`/π
    // pole. A line and an arc tangent at this vertex with the arc leaving the other way (a
    // fillet's smooth corner) are π apart too — the structural test cannot see it, the geometric
    // one can ([`tangent_pole`]) — and so are a line and a ruling that are one line, leaving
    // opposite ways ([`ruling_pole`]). A line leaving opposite the reference and an arc leaving
    // tangent to it the same way are both at π, and only their bending orders them (the corner
    // where a half bore's arc and its flat end on a wall line running through) — which is why
    // [`cyclic_order`] sorts its π bucket too.
    //
    // **The π pole is a question about the direction's *representation*, not about the turn**
    // — "same wall class, opposite travel sign", and for arcs "same circle, opposite tangent".
    // Both live in [`antiparallel`]. Measured: the arc/arc arm never fires here,
    // because segments are numbered before arcs and every crossing has one, so `edges[0]` is always
    // a line; the two arcs at a node sit π apart and land in the two *open* buckets instead.
    //
    // **The order exists only if no two edges share an angle, and that is an assumption about
    // *upstream*, not about this function.** Two edges leaving one vertex whose turn is zero are
    // on one line — parallel plus a shared point — so their cyclic order has no answer, and
    // `next` is built from exactly that order: a guess there is a wrong face, with nothing to say
    // so. Upstream is supposed to make it impossible, in two places, and both are load-bearing:
    // `merge_coincident` folds an edge that was traced twice (its own doc names this bucket as
    // the reason), and `Aliases::canon_wall` names two walls that carry one line by one. Measured,
    // this check never fires over the coverage suite — but **"measured never" is not "cannot"**:
    // `Aliases::record` learns a line only where its planes are recorded passing through one point,
    // and that every same-line wall pair is recorded so is *not* established. So the assumption is
    // checked rather than trusted, and a failure is an honest reject. A second edge collinear with
    // the reference that the pole test does not claim is the same ray, an overlap
    // `split_at_crossings` should have resolved. At the degrees this sees (2-3 measured) a bucket
    // holds at most two entries, so the tie check costs the one comparison the sort would have
    // made anyway.
    cyclic_order(
        edges.len(),
        |i, j| departure_turn(jd, w, &edges[i], &edges[j]),
        |i, j| departure_pole(jd, w, &edges[i], &edges[j]),
    )
}

/// **The counter-clockwise order of `n` directions about one axis, read from their turns alone** —
/// `cross(i, j)` the sign of the turn from `i` to `j` (`+1` counter-clockwise, `0` where the turn
/// does not part them), `pole(i, j)` whether two directions with a `0` turn are a half turn apart.
/// Returned indices are the order starting at direction `0`.
///
/// The turn sign is transitive only *within an open half-plane* (span < π), where it reproduces
/// the angle order exactly — the textbook Graham-scan fact. So: bucket every direction by its turn
/// against the reference `0` into the two open half-planes, plus the `0`/`π` pole where the turn is
/// `0`, split by `pole`. **Every bucket is then a real sort by the one comparator** — the π bucket
/// too: the turn may read more than the direction (a curve's bending), so two directions `pole`
/// puts at a half turn can still turn apart.
///
/// Two directions on one ray have no order, and that is `UnorderedEdges`: a second direction in
/// the reference's bucket, or a `0` turn inside any other bucket. The pairs are checked before
/// sorting rather than inside the comparator: the sort does not compare every pair, so a tie it
/// happens not to evaluate would slip through — and that is precisely the tie that reorders the
/// result. `cross` can fail rather than answer, and the sort stops at it ([`try_sort_by`]).
pub(crate) fn cyclic_order(
    n: usize,
    cross: impl Fn(usize, usize) -> Result<i8, BoolError>,
    pole: impl Fn(usize, usize) -> Result<bool, BoolError>,
) -> Result<Vec<usize>, BoolError> {
    let (mut zero, mut pos, mut half, mut neg) = (vec![], vec![], vec![], vec![]);
    for i in 0..n {
        match cross(0, i)? {
            c if c > 0 => pos.push(i),
            c if c < 0 => neg.push(i),
            _ if pole(i, 0)? => half.push(i),
            _ => zero.push(i),
        }
    }
    for b in [&pos, &half, &neg] {
        for x in 0..b.len() {
            for y in (x + 1)..b.len() {
                if cross(b[x], b[y])? == 0 {
                    return Err(reject(RejectReason::UnorderedEdges));
                }
            }
        }
    }
    if zero.len() > 1 {
        return Err(reject(RejectReason::UnorderedEdges));
    }
    // Within an open half-plane, `a` precedes `b` (smaller angle) iff `d_a × d_b > 0`. A zero
    // turn is unreachable after the check above.
    let by_turn = |v: &mut Vec<usize>| -> Result<(), BoolError> {
        try_sort_by(v, |&a, &b| cross(a, b).map(|c| 0.cmp(&c)))
    };
    by_turn(&mut pos)?;
    by_turn(&mut half)?;
    by_turn(&mut neg)?;
    let mut out = zero;
    out.extend(pos);
    out.extend(half);
    out.extend(neg);
    Ok(out)
}

/// Where a half-face leaves a ruling, about the axis `m` — counter-clockwise from the outward radial
/// `r`: a tangent plane's half on the `+τ` side (`τ = m × r`), the lateral's half there (it bends
/// inward, past the plane), the secant planes' chords into the cylinder, the lateral's `−τ` half,
/// the tangent plane's, and the chords' outer halves.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum RulingSlot {
    TangentPlus,
    LateralPlus,
    Inward,
    LateralMinus,
    TangentMinus,
    Outward,
}

/// **The spokes round a ruling, put in their counter-clockwise order about the axis** — by slot,
/// and the chords of one slot by `before` of their keys, the chord order
/// ([`crate::planes::chord_before`], or the index a station's chords already have): the outer
/// halves are the chords turned half round, so they come in the chords' own order. The key of a
/// spoke in another slot is not read.
///
/// Directions alone do not give this order ([`cyclic_order`] reads turns): a tangent plane's half
/// and the lateral's leave along one `τ`, and only the lateral's bending parts them — which the
/// slots state.
///
/// Two spokes in one slot that is no chord's, or two chords of one key in one slot, use one
/// half-face twice and have no order: `UnorderedEdges`, checked before sorting for
/// [`cyclic_order`]'s reason. `before` can fail rather than answer, and the sort stops at it
/// ([`try_sort_by`]).
pub(crate) fn ruling_order<T: Copy>(
    spokes: &mut [(RulingSlot, usize, T)],
    mut before: impl FnMut(usize, usize) -> Result<bool, RejectReason>,
) -> Result<(), RejectReason> {
    let chord = |s: RulingSlot| matches!(s, RulingSlot::Inward | RulingSlot::Outward);
    for (i, x) in spokes.iter().enumerate() {
        if spokes[..i]
            .iter()
            .any(|y| x.0 == y.0 && (!chord(x.0) || x.1 == y.1))
        {
            return Err(RejectReason::UnorderedEdges);
        }
    }
    try_sort_by(spokes, |x, y| match x.0.cmp(&y.0) {
        core::cmp::Ordering::Equal if before(x.1, y.1)? => Ok(core::cmp::Ordering::Less),
        core::cmp::Ordering::Equal => Ok(core::cmp::Ordering::Greater),
        by_slot => Ok(by_slot),
    })
}
