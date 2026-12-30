use super::*;
/// A solid's edges, each with its endpoints and **the indices of its two faces**.
///
/// Named for what it holds: the pair is `planes`-table slots, i.e. *faces*, not plane classes —
/// `edge_faces` builds it from `surf_ix: HashMap<Handle<Face>, usize>`. A name like `EdgePlanes`
/// is how a face index gets read as a plane one. The face→plane step is `plane_ix`, and
/// it happens in `loop_triples`, nowhere else.
///
/// It also holds **every vertex's incident faces**, read off the same walk. That table
/// is what lets a ring vertex be named from *all* the planes through it rather than from the one
/// face loop asking — and that set takes no `O(V·P)` query: the
/// operand's own topology knows it, and the edge walk visits every (vertex, face) pair anyway.
/// One edge's incidence: its two bounding vertices and the two faces (table slots) using it.
pub(crate) type EdgeIncidence = ([Handle<Vertex>; 2], [usize; 2]);

pub(crate) struct EdgeFaces {
    edges: HashMap<Handle<Edge>, EdgeIncidence>,
    vertex_faces: HashMap<Handle<Vertex>, Vec<usize>>,
}

impl EdgeFaces {
    /// An edge's two bounding vertices and its two faces (table slots).
    pub(crate) fn get(&self, e: &Handle<Edge>) -> Option<&EdgeIncidence> {
        self.edges.get(e)
    }
    /// Every edge with its incidence, in no particular order.
    pub(crate) fn iter(&self) -> impl Iterator<Item = (&Handle<Edge>, &EdgeIncidence)> {
        self.edges.iter()
    }
    /// Every edge's `(bounds, faces)`, in no particular order — the audits' walk.
    #[cfg(test)]
    pub(crate) fn edges(&self) -> impl Iterator<Item = &EdgeIncidence> {
        self.edges.values()
    }
    /// The faces (table slots) with an edge at `vh`, sorted — empty for a vertex no edge of this
    /// solid touches.
    pub(crate) fn faces_at(&self, vh: Handle<Vertex>) -> &[usize] {
        self.vertex_faces.get(&vh).map(Vec::as_slice).unwrap_or(&[])
    }
}

/// Index a solid's edges by handle — [`edge_incidence`] keyed for lookup.
///
/// Hole-ring edges are in here too: `edge_incidence` walks every loop of every
/// face, and rejects an edge whose incidence is not a pair.
pub(crate) fn edge_faces(
    model: &Model,
    solid: Handle<Solid>,
    surf_ix: &HashMap<Handle<Face>, usize>,
) -> Result<EdgeFaces, BoolError> {
    let mut edges = HashMap::new();
    let mut vertex_faces: HashMap<Handle<Vertex>, Vec<usize>> = HashMap::new();
    for (eh, bounds, inc) in edge_incidence(model, solid, surf_ix)? {
        for &vh in &bounds {
            let at = vertex_faces.entry(vh).or_default();
            for &f in &inc {
                if !at.contains(&f) {
                    at.push(f);
                }
            }
        }
        edges.insert(eh, (bounds, inc));
    }
    for at in vertex_faces.values_mut() {
        at.sort_unstable();
    }
    Ok(EdgeFaces {
        edges,
        vertex_faces,
    })
}

/// Order two crossings of the line `P ∩ Q` along that line: `-1` if `V_i` precedes
/// `V_j`, `+1` if it follows, `0` if they coincide.
///
/// With `V_k = P ∩ Q ∩ R_k` and `d = n_P × n_Q`, we want `sign((V_i − V_j)·d)`. Since
/// `V_j ∈ R_j`, [`Judge::orient3d`] gives `sign((V_i − V_j)·N_j)` for `N_j` the outward normal of
/// `R_j`'s witness triangle; multiplying by `sign(d·N_j)` ([`dir_sign`]) recovers the order.
/// Both factors are judged on the truth, so the comparator is a true total order.
///
/// The pair `(P, Q)` is a parameter, not the seam pair: sub-unit 3d orders two seam
/// crossings along an *edge* of `f` by calling this with `(P, R)`, the edge's own
/// two planes. No new predicate is needed for that.
pub(crate) fn order_along(
    jd: &Judge<'_, WorkingPlane>,
    p: usize,
    q: usize,
    i: usize,
    j: usize,
) -> i8 {
    jd.orient3d(p, q, i, j) * dir_sign(jd, p, q, j)
}

/// **The order of two points along `L = P ∩ Q`, whatever pins them** — [`order_on`] for an end
/// carried as a (name, pin) pair.
///
/// **Which direction is `order_along`'s, derived rather than matched.** [`Judge::orient3d`]
/// is *not* a four-plane determinant — it is the point `V = {p, q, i}` against the **triangle** `j`,
/// so it is symmetric in its first three. With `Vᵢ − Vⱼ = t·(n_p × n_q)` (both lie on `L`),
///
/// ```text
/// order_along = sign((Vᵢ−Vⱼ)·N_out(j)) · sign((n_p×n_q)·N_out(j)) = sign(t·(…)²) = sign(t)
/// ```
///
/// — so it orders along **`n_p × n_q` over the stored normals**, and `j`'s own orientation cancels
/// as a square. That is why the second road below reads its axis and sign off
/// [`stored_line_dir`] — that same product, exactly, over the classes' stored-oriented rational
/// coefficients. A cross product of the classes' `world_rat` normals is **not** it: those are
/// canonical and may oppose the stored ones per plane, which flips the direction (measured on a
/// `world_rat` cross: 80 of 160 comparisons against `order_along` came out reversed).
///
/// **One rule, two numbers.** A pair with a plane pin is ordered by that formula — the plane-pinned
/// point's side through the integer predicates, a pierce point's through one `a + b√c` sign
/// ([`PiercePoint::side`]); only two pierce points, neither with a pin, go through the `a + b√c` tower on
/// one coordinate axis. `None` is a missing description (a pin with no exact description, a
/// cylinder with no world statement), never a shape this cannot order.
#[inline]
pub(crate) fn order_pinned(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    p: usize,
    q: usize,
    a: (NodeId, EndPin),
    b: (NodeId, EndPin),
) -> Option<i8> {
    order_on(jd, cyls, p, q, PointOn::of(a), PointOn::of(b))
}

/// **The order of two [`PointOn`]s along `L = P ∩ Q`** — the rule [`order_pinned`] states: two plane
/// pins by [`order_along`], any pair with a pierce point through the located forms
/// ([`order_located`]).
///
/// **Two plane pins take `order_along` here, before anything is located.** The located road gives
/// the same sign (its first arm is `order_along` with the Cramer parts cached), but building the
/// forms for a single comparison is not free: a variant where the ray caster and the chord test
/// asked their plane pairs that way — the ray even locating `v` once per ray — ran 2–4% slower on
/// the axis-aligned 80-fin fold, with and without one codegen unit.
#[inline]
pub(crate) fn order_on(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    p: usize,
    q: usize,
    a: PointOn,
    b: PointOn,
) -> Option<i8> {
    if let (PointOn::Class(i), PointOn::Class(j)) = (a, b) {
        return Some(order_along(jd, p, q, i, j));
    }
    let (a, b) = (locate(jd, cyls, p, q, a)?, on_line(jd, cyls, p, q, b)?);
    order_located(jd, p, q, &a, &b)
}

/// **A named point on the line `a ∩ b`, as the place a comparison along it takes** — pinned by
/// [`pin_for`]; `None` where nothing of the name pins it there.
pub(crate) fn end_on_line(
    jd: &Judge<'_, WorkingPlane>,
    a: usize,
    b: usize,
    name: NodeId,
) -> Option<PointOn> {
    Some(PointOn::of((name, pin_for(jd, a, b, name)?)))
}

/// **Whether `n`, a pierce point or one of two cylinders' curve, lies on the line `a ∩ b`** — asked of the two planes, not of the
/// name: on the line is on both planes. The split-twin subdivision asks it
/// (`assembly::name_result_vertices`), and it is the premise [`between_on_line`] takes its
/// candidates under.
///
/// **Not the name's pair.** A point on two plane-pair lines has a pierce name per pair, and the one
/// a ring carries is the alias table's representative, which the class order — the operand order —
/// picks (`Aliases::rep_rank`). A pair read as «the line the point is on» names one of its lines:
/// read so, a tangent point a wall and a notch's plane both pass through is cut into the wall's
/// edge in one operand order and left inside it in the other — a vertex one face lists and its
/// neighbour across the edge does not.
///
/// Each plane answers as [`side_of`]'s pierce arm does, the point solved once per node into
/// `points` ([`PierceAt`]) — the subdivision asks one point against many lines. A zero is proved
/// exactly or by the name; a side read off intervals ([`PiercePoint::side`] says where it reads
/// one) is a sign or nothing, never a zero. So where one side is unproved and the other is no
/// proved nonzero the point is not known to be on the line (`None`), and the caller leaves the edge
/// uncut; so does a point that cannot be solved.
pub(crate) fn pierce_on_line(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    points: &mut HashMap<NodeId, Option<Box<PierceAt>>>,
    n: NodeId,
    a: usize,
    b: usize,
) -> Option<bool> {
    if is_pair_point(n) {
        #[expect(
            clippy::disallowed_methods,
            reason = "a point question: is this point of two cylinders' curve on the class"
        )]
        let on = [a, b].map(|c| side_of(jd, cyls, n, c));
        return match on {
            // Known to be on the line only as the point the line names, which is how it is ordered.
            [Some(0), Some(0)] => pair_point_on_line(jd, n, a, b).map(|_| true),
            [Some(s), _] | [_, Some(s)] if s != 0 => Some(false),
            _ => None,
        };
    }
    let at = points
        .entry(n)
        .or_insert_with(|| {
            let (_, cyl, _) = pierce_name(n)?;
            PierceAt::of(jd, cyls.get(cyl)?, cyl, n)
        })
        .as_deref()?;
    match (at.side(jd, a), at.side(jd, b)) {
        (Some(sa), Some(sb)) => Some(sa == 0 && sb == 0),
        (Some(s), None) | (None, Some(s)) if s != 0 => Some(false),
        _ => None,
    }
}

/// **The candidates lying strictly between two named points of `L = P ∩ Q`, nearer `a` first** —
/// the order half of the result naming's split-twin subdivision
/// (`assembly::name_result_vertices`' opening pass), by the one rule [`order_located`].
///
/// **Every point is pinned from its name and the line, candidates included** ([`end_on_line`]).
/// A candidate is not always named by the line's own pair — it lies on `L` ([`pierce_on_line`]) under
/// whatever pair its representative carries — and such a name is pinned on `L` by a plane of its
/// pair that cuts `L`, not by the cylinder. Each point is located once and asked many times, as
/// [`Located`] argues.
///
/// `None` when an order cannot be formed — an end or a candidate nothing pins on `L`, a missing
/// description, `a` and `b` one point, or two candidates at one point (two names for one point on
/// a shared line). The caller leaves such an edge **unsplit**: the far-plane road starves there
/// and the walls-fallback net answers, so the conservative arm degrades to the unsplit state,
/// never to something new.
pub(crate) fn between_on_line(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    p: usize,
    q: usize,
    a: NodeId,
    b: NodeId,
    candidates: &[NodeId],
) -> Option<Vec<NodeId>> {
    let pinned = |n: NodeId| end_on_line(jd, p, q, n);
    let la = locate(jd, cyls, p, q, pinned(a)?)?;
    let ob = on_line(jd, cyls, p, q, pinned(b)?)?;
    // `+1` = "the first lies further along `n_p × n_q`", so `dir` is the a→b sense and "strictly
    // between" is both hops running that way.
    let dir = order_located(jd, p, q, &la, &ob)?;
    if dir == 0 {
        return None;
    }
    let mut mid: Vec<(NodeId, Located<'_>, OnLine)> = Vec::new();
    for &c in candidates {
        if c == a || c == b {
            continue;
        }
        let pc = pinned(c)?;
        let (lc, oc) = (locate(jd, cyls, p, q, pc)?, on_line(jd, cyls, p, q, pc)?);
        if order_located(jd, p, q, &la, &oc)? == dir && order_located(jd, p, q, &lc, &ob)? == dir {
            mid.push((c, lc, oc));
        }
    }
    let mut order: Vec<usize> = (0..mid.len()).collect();
    try_sort_by(&mut order, |&i, &j| {
        order_located(jd, p, q, &mid[i].1, &mid[j].2)
            // `s` and `dir` are signs and `dir` is not zero: `s · dir = +1` puts `i` first.
            .map(|s| 0.cmp(&(s * dir)))
            .ok_or(())
    })
    .ok()?;
    // Two candidates at one point sort next to each other, and a tie is unsplittable.
    for w in order.windows(2) {
        if order_located(jd, p, q, &mid[w[0]].1, &mid[w[1]].2)? == 0 {
            return None;
        }
    }
    Some(order.into_iter().map(|i| mid[i].0).collect())
}

/// **What a point on `L = P ∩ Q` is given as** — the input [`locate`] and [`on_line`] take.
///
/// **A plane pin brings no name, and that is the point.** `{p, q, pin}` *is* the name, so
/// asking a caller for one means building a `NodeId` — a sorted triple — that both constructors
/// then ignore. The arrangement's split-point sort does that twice per comparison, and it showed:
/// the sort phase ran 29% longer with the name in the signature than without it.
#[derive(Clone, Copy, Debug)]
pub(crate) enum PointOn {
    Class(usize),
    /// A [`NodeKind::Pierce`], whose cylinder and root the quadric road reads, or a
    /// [`NodeKind::PairPoint`], read by the pierce name the line gives it ([`pierce_on`]).
    Pierce(NodeId),
}

impl PointOn {
    /// **A cylinder pin arrives with a name on a cylinder — a producer's invariant, so this stops
    /// loudly rather than naming a refusal.** Every site that writes `EndPin::Cylinder` writes the
    /// `NodeId::Pierce` beside it, or the point of two cylinders' curve [`pin_for`] gave it for, so the two disagreeing is a defect in this kernel rather than a
    /// property of the model, and [`RejectReason::PierceVertexUnnamed`] would be a false sentence
    /// for it: that one says the point *is* exactly named and only the path lacks a way to carry
    /// it. The rule is `crate::planes::ClassIx::plane`'s — *"a loud panic beats a silently wrong
    /// plane."*
    /// Measured unexercised over the whole suite and the ignored sweep.
    #[inline]
    pub(crate) fn of(pt: (NodeId, EndPin)) -> PointOn {
        match pt.1 {
            EndPin::Class(r) => PointOn::Class(r),
            EndPin::Cylinder => match pt.0.kind() {
                NodeKind::Pierce { .. } | NodeKind::PairPoint { .. } => PointOn::Pierce(pt.0),
                NodeKind::ThreePlane(_) => {
                    unreachable!(
                        "a cylinder pin was written beside a name that is no pierce point: {:?}",
                        pt.0
                    )
                }
            },
        }
    }
}

/// **A point on `L = P ∩ Q` with the parts a comparison needs already computed** — the form
/// [`order_located`] takes.
///
/// **This exists so the rule can have one implementation *and* keep its hoists.** The
/// arrangement's interval overlay is the boolean's hottest named phase (12–24% of it, 1.4–3.2M
/// containment questions per 60-fin fold), and its speed comes from building a point's Cramer
/// parts **once per wall pair** and its `dir_sign` **once per segment endpoint**, then asking many
/// questions of them. A rule that takes bare `(name, pin)` throws both away on every call. The
/// alternative — a fast inlined copy beside the general one — is the defect shape this codebase
/// keeps finding in itself, so the hoist becomes an *argument* instead of a second spelling.
///
/// **Both sides are `Located`, and the symmetry is load-bearing.** A draft took one side bare
/// plus a separate `b_ds: Option<i8>`, which is a value that has to match arguments it cannot see
/// — the shape of a real bug (passing the wrong `q`). Built here, `ds`
/// cannot disagree with the `(p, q)` it was built for. And the symmetry pays again: a segment
/// endpoint's `Located` is built once per segment, so a pierce end's [`pierce_meet`] is never
/// re-solved per (split point × segment).
pub(crate) enum OnLine {
    /// A point three planes name. `ds` is `dir_sign(p, q, pin)`.
    ///
    /// `ds` is read when this point is the **second** argument — the formula is
    /// `at_a.orient3d(b.pin) × ds_b`, which is [`order_along`] with `a`'s half hoisted.
    /// **No `name`.** A plane-pinned point on `L = P ∩ Q` *is* `{p, q, pin}`, so the name is
    /// derivable, and storing it would put a 32-byte `NodeId` in a `Vec` the containment loop reads
    /// millions of times. What a name would be for — identity against the other side — derives it:
    /// a plane-pinned point can be a cylinder-pinned one (a third class through a pierce point),
    /// and [`same_point`] asks that of the names, `{p, q, pin}` for this side.
    Class { pin: usize, ds: i8 },
    /// A point a cylinder pins: the meet line of its two planes and the root along it.
    ///
    /// **Boxed, and the profile is why** — the same reason [`EdgeDir::Arc`] is: a `MeetLine`
    /// and a `QuadVal` are an order of magnitude wider than a plane pin's two words, and the
    /// arrangement stores one of these **per segment endpoint** while every question on the hot
    /// path is a plane pin. Unboxed it moved `split_at_crossings` from 23.2% of a rotated fold to
    /// 28.2%, and 12.1% of an axis-aligned one to 19.0% — with the *same trip counts*, so the cost
    /// was the width and nothing else. One allocation on the cold road buys that back.
    Pierce { name: NodeId, at: Box<PierceAt> },
}

/// **What a pierce point carries to be ordered** — the cold payload of [`OnLine::Pierce`] and
/// [`Located::Pierce`].
pub(crate) struct PierceAt {
    /// The meet line of the name's two planes and the root along it.
    pub(crate) meet: PiercePoint,
    /// The classes the gate proved the point's whole cylinder beside, with the side
    /// ([`crate::planes::WorkingCyl::beside`]) — the side of such a class this point lies on, which
    /// its coefficients cannot say: the class has no world statement. Empty, and unallocated,
    /// unless the boolean has one.
    pub(crate) beside: Vec<(usize, i8)>,
}

impl PierceAt {
    fn of(
        jd: &Judge<'_, WorkingPlane>,
        cy: &crate::planes::WorkingCyl,
        cyl: usize,
        name: NodeId,
    ) -> Option<Box<PierceAt>> {
        Some(Box::new(PierceAt {
            meet: pierce_meet(jd, cyl, &cy.def, name)?,
            beside: cy.beside_all().collect(),
        }))
    }

    /// The side of plane `q` this point lies on, in [`side_of`]'s convention — the gate's record
    /// where it holds one, else `q`'s statement ([`PiercePoint::side`]); one reading, as `side_of`'s
    /// pierce arm makes it.
    fn side(&self, jd: &Judge<'_, WorkingPlane>, q: usize) -> Option<i8> {
        match self.beside.iter().find(|&&(c, _)| c == q) {
            Some(&(_, side)) => Some(side),
            None => self.meet.side(jd, q),
        }
    }
}

/// A point in the form a comparison's **first** argument needs: an [`OnLine`] plus the Cramer
/// handle the plane road asks `orient3d` of.
///
/// **The asymmetry is measured, not assumed.** Making both sides `Located` for the symmetry does
/// not pay: an endpoint's handle is **never read** — the plane road is
/// `at_a.orient3d(b.pin) × ds_b` — while `ImplicitPoint` is wide enough (a `OnceCell` of Cramer
/// parts) that storing two per segment moves `split_at_crossings` from 23.2% of a rotated fold to
/// 27.2%, and 12.1% of an axis-aligned one to 17.8%. First arguments are built a few times per
/// wall; second arguments are stored per segment and asked millions of times. What the symmetry
/// would protect holds anyway: `ds` is built beside the `pin` it belongs to, by one constructor, so
/// it cannot disagree with the `(p, q)` it was made for.
pub(crate) enum Located<'a> {
    /// **No `ds` here, and that is the point.** The plane road is
    /// `at_a.orient3d(b.pin) × ds_b` — a *first* argument's `dir_sign` is never read. Computing it
    /// anyway cost a `plane_pair_dir_sign` per wall pair and per sub-interval: measured, the cover
    /// loop went 48.6→90.8ms on an axis-aligned fold with the trip counts unchanged.
    Class {
        pin: usize,
        at: crate::tolerant::ImplicitPoint<'a, WorkingPlane>,
    },
    Pierce {
        name: NodeId,
        at: Box<PierceAt>,
    },
}

/// **Whether two names are one point** — equal, or with one representative in the alias table
/// (`canon` is that table's representative, `Aliases::canon_point`; this layer takes the function,
/// not the table). The one spelling of «same name, same point»: the arrangement asks it through
/// `Aliases::one_point`, and [`same_point`] of a point on a line with the representative it is
/// handed.
#[inline]
pub(crate) fn same_name(canon: &impl Fn(NodeId) -> NodeId, a: NodeId, b: NodeId) -> bool {
    a == b || canon(a) == canon(b)
}

/// Whether two located points on `L = p ∩ q` are **the same point by identity**, without asking a
/// predicate.
///
/// Two plane-pinned points compare by **pin**, which is the integer test the arrangement's
/// overlay has always used: on one line `{p, q, pin}` is injective in `pin`, so equal pins are one
/// point. It is a *sufficient* condition and not the whole test — where four planes meet, one point
/// wears two pins — which is why callers still ask the order afterwards. That arm asks no table: it
/// is the overlay's hot path.
///
/// Anything a cylinder pins compares by **name** ([`same_name`]), and so does a plane-pinned point
/// against one a cylinder pins — its name on this line is `{p, q, pin}`. The two are one point where
/// a third class passes through a pierce point — an operand's pierce corner, or a point of a line two
/// classes share on a cylinder — which the alias table knows; where it holds a different
/// three-plane name for the point (four planes or more through it), this misses and the order below
/// asks instead.
///
/// This is identity for **containment**. The split pass orders a line's points by their raw names
/// first (`split_at_crossings`), which is a different question.
#[inline]
pub(crate) fn same_point(
    a: &Located<'_>,
    b: &OnLine,
    p: usize,
    q: usize,
    canon: &impl Fn(NodeId) -> NodeId,
) -> bool {
    let on_line = |pin: usize| NodeId::three_planes(Canon3::three([p, q, pin]));
    match (a, b) {
        (Located::Class { pin: x, .. }, OnLine::Class { pin: y, .. }) => x == y,
        (Located::Pierce { name: x, .. }, OnLine::Pierce { name: y, .. }) => {
            same_name(canon, *x, *y)
        }
        (Located::Class { pin, .. }, OnLine::Pierce { name, .. }) => {
            same_name(canon, on_line(*pin), *name)
        }
        (Located::Pierce { name, .. }, OnLine::Class { pin, .. }) => {
            same_name(canon, *name, on_line(*pin))
        }
    }
}

/// **Is `at` within the closed extent an edge's two ends mark out on `L = P ∩ Q`?** — endpoints
/// included.
///
/// On an endpoint it is contained, checked by **identity**, because `order_along(x, x)` is not
/// defined to return 0. Otherwise it
/// is contained iff it lies between the two — opposite order signs — or a `0` says it *is* one of
/// them by a second name.
///
/// **Asked before the predicates, not after.** Identity is a *sufficient* condition for
/// containment, so answering it first skips both orientations. It is not the whole test: where four
/// planes meet, one point wears two pins, and `at` may be the group's representative while the edge
/// still remembers the other — which is what the `== 0` arms catch. Subsumed, not dropped; the
/// order between them is free.
///
/// **`ends` must have been located for the very `(p, q)` handed in here.** Each [`OnLine`]
/// carries a `dir_sign` — or a `(line, s)` — made for one plane pair, and asking about a point
/// located for a *different* pair silently compares two different lines. The type does not say so:
/// `OnLine` records no pair, and giving it one widens the vector the overlay's cover loop reads
/// millions of times. **Callers hold the pair beside the ends.**
///
/// **The point is a parameter, and that is what lets a caller hoist it.** The point asked about
/// is constant for every edge on one wall, so a caller locates it once per **wall pair** and every
/// edge there shares its Cramer parts. Taking a bare class instead would cap the sharing at one
/// edge's two endpoints.
///
/// `canon` is the alias table's representative ([`same_point`] reads it for names).
///
/// `None` is a description that could not be formed exactly, never a shape this cannot answer;
/// the callers turn it into [`crate::RejectReason::WitnessNotRational`].
#[inline]
pub(crate) fn closed_contains(
    jd: &Judge<'_, WorkingPlane>,
    p: usize,
    q: usize,
    at: &Located<'_>,
    ends: &[OnLine; 2],
    canon: &impl Fn(NodeId) -> NodeId,
) -> Option<bool> {
    let [l0, l1] = ends;
    if same_point(at, l0, p, q, canon) || same_point(at, l1, p, q, canon) {
        return Some(true);
    }
    let a = order_located(jd, p, q, at, l0)?;
    let b = order_located(jd, p, q, at, l1)?;
    Some(a == 0 || b == 0 || a != b)
}

/// Put a point on `L = P ∩ Q` into the form [`order_located`] takes.
///
/// **Infallible for a plane pin** — `Judge::point` and [`dir_sign`] are total — so a plane pin
/// never makes a comparison fail.
#[inline]
pub(crate) fn on_line(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    p: usize,
    q: usize,
    pt: PointOn,
) -> Option<OnLine> {
    match pt {
        PointOn::Class(pin) => Some(OnLine::Class {
            pin,
            ds: dir_sign(jd, p, q, pin),
        }),
        PointOn::Pierce(name) => Some(OnLine::Pierce {
            name,
            at: pierce_on(jd, cyls, name, p, q)?,
        }),
    }
}

/// Whether a pierce point's name puts it on the line `p ∩ q` — the pair the two locators are handed.
///
/// **A producer's invariant, asserted rather than trusted.** A pierce point is located as one
/// only on a line both planes of its own pair hold: the pair `{p, q}` itself, or another pair of
/// the classes holding that line (a pencil). A site that mints the point on a line names it by a
/// pair holding it, and a site that pins an end arriving under a name asks [`pin_for`], which
/// answers the quadric exactly where neither plane of the name cuts the line. The quadratic road
/// leans on it: the point's meet line is solved from the name's planes, and the axis two pierce
/// points are compared on comes from the line's (`stored_line_dir`) — one line, so one axis up to
/// sign, and the comparison reads coordinates, not the root's label. A pair that disagreed would
/// compare a point against a line it does not lie on. `false` for a three-plane name, which no
/// pierce arm hands in.
fn names_the_line(jd: &Judge<'_, WorkingPlane>, name: NodeId, p: usize, q: usize) -> bool {
    pierce_name(name).is_some_and(|(planes, ..)| pin_on_line(jd, p, q, &planes).is_none())
}

/// The point a cylinder pins on the line `p ∩ q`, solved — from its own pierce name, or for a point of
/// two cylinders' curve from the one the line gives it ([`pair_point_on_line`]).
fn pierce_on(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    name: NodeId,
    p: usize,
    q: usize,
) -> Option<Box<PierceAt>> {
    // A `match` and not a fallback: a further variant must light this up rather than
    // fall in with the three-plane one (`winding`'s `coord_key` states the rule).
    let stated = match name.kind() {
        NodeKind::Pierce { .. } => name,
        NodeKind::PairPoint { .. } => pair_point_on_line(jd, name, p, q)?,
        NodeKind::ThreePlane(_) => return None,
    };
    debug_assert!(
        names_the_line(jd, stated, p, q),
        "{stated:?} is not on {p} ∩ {q}"
    );
    let (_, cyl, _) = pierce_name(stated)?;
    PierceAt::of(jd, cyls.get(cyl)?, cyl, stated)
}

/// Put a point into the **first**-argument form — an [`on_line`] with the Cramer handle beside it.
///
/// **Infallible for a plane pin**, like [`on_line`].
#[inline]
pub(crate) fn locate<'j>(
    jd: &'j Judge<'j, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    p: usize,
    q: usize,
    pt: PointOn,
) -> Option<Located<'j>> {
    match pt {
        PointOn::Class(pin) => Some(Located::Class {
            pin,
            at: jd.point(p, q, pin),
        }),
        PointOn::Pierce(name) => Some(Located::Pierce {
            name,
            at: pierce_on(jd, cyls, name, p, q)?,
        }),
    }
}

/// **The order of two located points along `L = P ∩ Q`** — [`order_on`]'s road for a pair with a
/// pierce point, and the whole rule for a caller that hands its hoists in rather than rebuilding them.
///
/// The plane/plane test is the **first statement** on purpose: everything after it computes
/// the line's rational direction and a radical comparison, and the overlay asks this millions of
/// times on pairs that never reach there.
/// **Hot and cold are separate functions, and the profile is what says so.** With the
/// quadratic road in the same body the plane road stopped being inlined, and the arrangement's two
/// containment loops — 1.4M and 3.2M questions per 60-fin fold — **doubled**: collect 78→153ms
/// rotated, cover 49→100ms axis-aligned, with the trip counts unchanged. The same shape
/// `Judge::orient3d` uses for its own cheap route.
#[inline(always)]
pub(crate) fn order_located(
    jd: &Judge<'_, WorkingPlane>,
    p: usize,
    q: usize,
    a: &Located<'_>,
    b: &OnLine,
) -> Option<i8> {
    // `order_along(jd, p, q, i, j)` exactly: `ImplicitPoint::orient3d(j)` is
    // `Judge::orient3d(p, q, pin, j)` on the same four planes with the Cramer parts cached, and
    // `ds` is that call's `dir_sign` factor.
    if let (Located::Class { at, .. }, OnLine::Class { pin: j, ds, .. }) = (a, b) {
        return Some(at.orient3d(*j) * ds);
    }
    order_located_quad(jd, p, q, a, b)
}

/// [`order_located`]'s other road: anything a cylinder pins. Kept out of line so the plane road
/// above stays small enough to be.
///
/// **A pierce point against a plane pin is the plane road's own formula.** The plane road's
/// `at.orient3d(j) · ds` is «the side of the first point against `j`, times `dir_sign(p, q, j)`»
/// ([`order_pinned`]'s derivation — `j`'s orientation cancels as a square), and a pierce point has a
/// side of a plane too ([`PiercePoint::side`]). So the mixed pair reads no coordinate of the plane-pinned
/// point and no direction of the line: `(X, j) ↦ side_X(j) · ds_j` and `(i, X) ↦ −side_X(i) · ds_i`.
/// `None` where `side_X` has no description to read. Only two pierce points compare on a
/// coordinate axis through the `a + b√c` tower, below.
#[inline(never)]
fn order_located_quad(
    jd: &Judge<'_, WorkingPlane>,
    p: usize,
    q: usize,
    a: &Located<'_>,
    b: &OnLine,
) -> Option<i8> {
    use nacre_exact::quad::cmp_coord_branch;
    let (m1, m2, meets) = match (a, b) {
        // Unreachable — two plane-pinned points returned through the integer road above. Spelled
        // as a decline rather than a panic or a second rational comparison nobody would exercise.
        (Located::Class { .. }, OnLine::Class { .. }) => return None,
        (Located::Pierce { at, .. }, OnLine::Class { pin, ds }) => {
            return Some(at.side(jd, *pin)? * ds);
        }
        (Located::Class { pin, .. }, OnLine::Pierce { at, .. }) => {
            return Some(-at.side(jd, *pin)? * dir_sign(jd, p, q, *pin));
        }
        (Located::Pierce { at: a1, .. }, OnLine::Pierce { at: a2, .. }) => {
            match (a1.meet.exact(), a2.meet.exact()) {
                (Some(m1), Some(m2)) => (m1, m2, (&a1.meet, &a2.meet)),
                // A point with no exact meet is ordered by its interval box along the line's
                // stored direction — the same `sign((a − b)·d)` the exact arm reads per axis.
                _ => return jd.line_order(p, q, &a1.meet, &a2.meet),
            }
        }
    };
    // The axis is the first component the line's direction has, and the order along the line is
    // the order on that axis times that component's sign. The direction is the rational one:
    // on an axis where the true component is `0` every point of the line has the same coordinate,
    // so an axis picked off the rounded plane caches there reads two distinct points as one.
    let d = stored_line_dir(jd, p, q)?;
    let (k, dsign) = (0..3).find_map(|k| {
        let s = d[k].sign().signum();
        (s != 0).then_some((k, s))
    })?;
    let order = cmp_coord_branch(m1, m2, k).signum() * dsign;
    // The box road's convention (`sign((a − b)·d)` along the stored direction), checked against
    // the exact one wherever both answer — the road a pair with a nameless point takes, so a
    // difference between the two would order such a point against its named neighbours wrongly.
    debug_assert!(
        jd.line_order(p, q, meets.0, meets.1)
            .is_none_or(|b| b == order),
        "the interval order along a line disagrees with the exact one"
    );
    Some(order)
}
