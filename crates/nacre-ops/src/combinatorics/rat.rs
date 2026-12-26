use super::*;
/// **Do these two exact 4-vectors describe one plane, and does `b`'s normal point the same way?**
///
/// `Some(+1)` same plane same sense, `Some(-1)` same plane opposite sense, `None` different planes
/// (or overflow). The comparison is cross-multiplication against a nonzero component — the idiom
/// [`nacre_exact::quad::plane_plane_cylinder`]'s parallel arm already uses ("coincident iff the
/// full 4-vectors are proportional"), spelled once here for this crate.
pub(super) fn plane_sense(a: &[nacre_exact::Rat; 4], b: &[nacre_exact::Rat; 4]) -> Option<i8> {
    let zero = nacre_exact::Rat::from_int(0);
    let i = (0..3).find(|&k| a[k] != zero)?;
    if b[i] == zero {
        return None;
    }
    for j in 0..4 {
        if b[j].checked_mul(a[i])? != a[j].checked_mul(b[i])? {
            return None;
        }
    }
    Some(if (a[i] > zero) == (b[i] > zero) {
        1
    } else {
        -1
    })
}

/// **An operand vertex's own pierce name, restated in this arrangement's class space.**
///
/// The vertex names its point by its place about its cylinder (`Vertex::Pierce`'s `rank`); a
/// class name says which crossing along its classes' meet line (`QuadRoot`). So the restatement
/// solves that meet on the class statements, ranks its crossings about the cylinder
/// ([`nacre_exact::quad::seam_ranked`]) and names the one at the vertex's rank by its place on the
/// line. The given handles may be surfaces that merged into a class under a different
/// representative, and with the opposite sign — which only the correspondence has to see: the
/// rank reads neither the planes' order nor their signs.
///
/// The rank is read in the statement of the handle the vertex names
/// ([`crate::planes::stated_in_class`]) — it counts from that statement's seam, and a class may hold
/// handles whose seams differ; the meet line is the two planes' alone, so the place on it names the
/// same point whichever statement of the surface solved it.
///
/// `None` where a handle answers to no candidate (or to both), where the vertex's cylinder is not
/// this class's surface, or where the class meet has no crossing at the rank.
pub(crate) fn pierce_name_from_def(
    model: &Model,
    jd: &Judge<'_, WorkingPlane>,
    v: Handle<Vertex>,
    cyl: usize,
    class: &crate::planes::WorkingCyl,
    candidates: &[usize],
) -> Option<NodeId> {
    let nacre_topo::Vertex::Pierce {
        planes,
        cylinder,
        rank,
    } = *model.vertex(v)
    else {
        return None;
    };
    // The statement the vertex's `rank` is written in: its own handle's.
    let own = crate::planes::stated_in_class(model, class, cylinder)?;
    // Which candidate class each stored handle *is*. A proportional statement is the match;
    // its sign no longer matters.
    let mut seen: [Option<usize>; 2] = [None, None];
    for (i, &h) in planes.iter().enumerate() {
        let c = crate::planes::world_narrow(model, h).ok()?;
        for &k in candidates {
            // A candidate with no narrow description cannot be this handle's class and is passed
            // over — the corner's other planes still decide; a handle none answers to leaves
            // `seen` empty and the corner unnamed below.
            let Some(kc) = jd.world_rat(k) else {
                continue;
            };
            if plane_sense(&c, &kc).is_none() {
                continue;
            }
            if seen[i].is_some() {
                return None; // one handle answering to both classes is not a correspondence
            }
            seen[i] = Some(k);
        }
    }
    let (k0, k1) = (seen[0]?, seen[1]?);
    if k0 == k1 {
        return None;
    }
    let def = &own;
    let (o, m) = (def.origin(), def.dir());
    let meet = nacre_exact::quad::plane_plane_cylinder(
        &jd.world_rat(k0)?,
        &jd.world_rat(k1)?,
        &o,
        &m,
        def.r2(),
    )?;
    let root = match &meet {
        nacre_exact::quad::CylinderMeet::Tangent { .. } => QuadRoot::Double,
        nacre_exact::quad::CylinderMeet::Pair { s, .. } => {
            let lo = s[0];
            let (_, at) = nacre_exact::quad::seam_ranked(meet.clone(), &o, &m, &def.ref_dir())?
                .into_iter()
                .nth(usize::from(rank))?;
            if at.checked_sub(&lo)?.sign() == nacre_exact::Orient::Zero {
                QuadRoot::Lo
            } else {
                QuadRoot::Hi
            }
        }
        _ => return None,
    };
    if rank != 0 && root == QuadRoot::Double {
        return None;
    }
    Some(NodeId::pierce(k0, k1, cyl, root))
}

/// **Where a cylinder's axis meets a plane class** — the centre of the circle that cylinder traces
/// on the plane, exact.
///
/// It is rational **whatever way the axis points**: the class has rational coefficients or this
/// forms nothing, and the meet is one division. That is why a circle can always name a witness of
/// its own where a *ring* cannot — a ring's corners are pierce points and carry radicals.
///
/// It takes the cylinder's **statement**, not an arrangement element: the coplanar merge asks
/// the same question of a `Bound::Circle` it is carrying into a merged region, and one spelling
/// serves both.
///
/// It lives here, among the class readings, because its consumers are in other
/// modules and it belongs to none: `nesting`'s witness supply asks it for a circle's own point, the
/// arrangement's mixed-class net for the circle to measure against a ruling, and the ring box
/// ([`ring_box_points_hp`]) for an arc's radial ends. The meet is
/// [`nacre_exact::axis_plane_meet`], the one spelling of «where a plane meets an axis».
/// Keeping it inside `nesting` would have meant either a second spelling or opening that module's
/// witness atoms, and both are the shape those atoms were made private to prevent.
///
/// **It answers why when it cannot** ([`CentreFail`]). A class along the axis meets it nowhere,
/// and that is not width: such a class carries no circle of that cylinder, so the stage that put
/// one there and the class disagree. The meet is formed first: it fails only where the class runs
/// along the axis or on width, so the class's relation to the axis — asked as the other readers of
/// a section on a class ask it (`planes::class_carries_circle`, `nacre_exact::axis_relation`) — is
/// needed only to tell those two apart, and the common road skips the relation's integer lift.
pub(crate) fn circle_centre_rat(
    jd: &Judge<'_, WorkingPlane>,
    wc: usize,
    def: &nacre_topo::CylinderRat,
) -> Result<[nacre_exact::Rat; 3], CentreFail> {
    let plane = jd
        .world_rat(wc)
        .ok_or_else(|| CentreFail::from(jd.planes[wc].world_absent_cause()))?;
    let dir = def.dir();
    if let Some(p) = nacre_exact::axis_plane_meet(&plane, &def.origin(), &dir) {
        return Ok(p);
    }
    if nacre_exact::axis_relation(&[plane[0], plane[1], plane[2]], &dir)
        == nacre_exact::AxisRelation::Along
    {
        Err(CentreFail::Along)
    } else {
        Err(CentreFail::Width)
    }
}

/// **Why [`circle_centre_rat`] formed no centre.**
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CentreFail {
    /// The class runs along the cylinder's axis: it carries no circle of that cylinder, so the
    /// stage that put one there and the class disagree.
    Along,
    /// The class has no rational world statement — geometry.
    Unstated,
    /// A world statement `Rat` cannot hold, or the meet's arithmetic past `i128` — width.
    Width,
}

impl From<nacre_topo::WorldFail> for CentreFail {
    fn from(f: nacre_topo::WorldFail) -> Self {
        match f {
            nacre_topo::WorldFail::Unstated => Self::Unstated,
            nacre_topo::WorldFail::Width => Self::Width,
        }
    }
}

impl CentreFail {
    /// **What a witness whose centre this is says** — the one table from cause to name. A class
    /// along the axis is a defect, raised rather than said
    /// ([`RejectReason::CylinderStagesDisagree`]); geometry is [`Said::Silent`] and width
    /// [`Said::Unformed`].
    ///
    /// **Silent is the class's own truth here** ([`WorkingPlane::world_absent_cause`]), where
    /// [`Said::undecided`] reads the gate's records: there a class recorded silent about any
    /// cylinder is `Silent` whatever stopped its statement, and a class with no statement on a
    /// table with no records is `Unformed`.
    pub(crate) fn said(self) -> Result<Said, RejectReason> {
        match self {
            Self::Along => Err(RejectReason::CylinderStagesDisagree),
            Self::Unstated => Ok(Said::Silent),
            Self::Width => Ok(Said::Unformed),
        }
    }

    /// The refusal of a reader that stops on this cause — [`Self::said`]'s, named by the one rule
    /// ([`Said::reason`]).
    pub(crate) fn reason(self) -> RejectReason {
        self.said().map_or_else(|r| r, Said::reason)
    }
}

/// **How the line `a ∩ b` of two plane classes meets a cylinder** — the meet
/// [`nacre_exact::quad::plane_plane_cylinder`] answers for the two classes' world statements, its
/// `Pair` roots the two points [`NodeId::pierce`] names on that line. `None` where a class has no
/// world statement or the arithmetic runs out.
///
/// The self-touch verdict asks it of a face's circle — a hole or a cap disk's outer bound — along an
/// edge's line ([`segment_meets_face`]).
pub(crate) fn class_line_meets_cylinder(
    jd: &Judge<'_, WorkingPlane>,
    a: usize,
    b: usize,
    def: &nacre_topo::CylinderRat,
) -> Option<nacre_exact::quad::CylinderMeet> {
    let (ca, cb) = (jd.world_rat(a)?, jd.world_rat(b)?);
    nacre_exact::quad::plane_plane_cylinder(&ca, &cb, &def.origin(), &def.dir(), def.r2())
}

/// A node's exact coordinates: the rational meet of its three classes' descriptions. `None` when
/// any class lacks a narrow rational description — the caller declines rather than guessing.
///
/// **This reads the identity directly rather than going through [`three_plane_name`]**, because
/// it is one of the two places whose answer for a second variant is *its own*: a pierce point's
/// coordinate is `a + b√c`, not a rational meet, so this `match` is where that decision belongs —
/// not behind a door whose one answer is "no three-plane name, nothing to give".
///
/// **A pierce node's `None` is a type fact, not a width decline** — the vessel is rational and
/// the coordinate is not, so no amount of precision reaches it. Resist answering `Some` for a
/// tangency because *its* coordinate happens to be rational: a function right for one root and not
/// the other is the "sometimes right" trap.
///
/// **So a caller must not read that `None` as a width decline** (`WitnessNotRational`, "a
/// wider rational would lift this", is **false** for a pierce point).
/// `arrangement::split_circles` asks it of both ends of every segment and uses the answer only as
/// a filter; the order along the segment is asked without it.
pub(crate) fn node_coords_rat(
    jd: &Judge<'_, WorkingPlane>,
    n: NodeId,
) -> Option<[nacre_exact::Rat; 3]> {
    match n.kind() {
        NodeKind::Pierce { .. } | NodeKind::PairPoint { .. } => None,
        NodeKind::ThreePlane(t) => nacre_exact::three_planes_rat([
            jd.world_rat(t[0])?,
            jd.world_rat(t[1])?,
            jd.world_rat(t[2])?,
        ]),
    }
}

/// Where a point of two cylinders' curve is, by the operation's table of them
/// ([`Judge::pair_point`]) — `None` for a name of another kind.
pub(crate) fn pair_point_at<'a>(
    jd: &Judge<'a, WorkingPlane>,
    n: NodeId,
) -> Option<&'a [nacre_exact::NumDef; 3]> {
    let NodeKind::PairPoint { cyls, rank } = n.kind() else {
        return None;
    };
    jd.pair_point(cyls, rank)
}

/// Whether two stated points are one point.
pub(crate) fn same_place(p: &[nacre_exact::NumDef; 3], q: &[nacre_exact::NumDef; 3]) -> bool {
    p.iter().zip(q).all(|(a, b)| a.cmp_value(b).is_eq())
}

/// Whether `n` is a point of two cylinders' curve.
pub(crate) fn is_pair_point(n: NodeId) -> bool {
    matches!(n.kind(), NodeKind::PairPoint { .. })
}

/// The ruling of the cylinder `def`, class `cyl`, that `n` is on ([`stated_coords`]).
pub(crate) fn node_ruling(
    jd: &Judge<'_, WorkingPlane>,
    cyl: usize,
    def: &nacre_topo::CylinderRat,
    n: NodeId,
) -> Option<nacre_exact::cylinder_pair::Ruling> {
    let at = stated_coords(jd, cyl, def, n)?;
    Some(nacre_exact::cylinder_pair::Frame::new(def).ruling_of(&at).0)
}

/// [`arc_span`] of the arc `lo → hi` of cylinder `cyl` at the stated point `at`, for an arc with an
/// end on two cylinders' curve: every point by its ruling. `None` as there, or where an end is not
/// stated.
pub(crate) fn arc_span_stated(
    jd: &Judge<'_, WorkingPlane>,
    cyl: usize,
    def: &nacre_topo::CylinderRat,
    [lo, hi]: [NodeId; 2],
    at: &[nacre_exact::NumDef; 3],
) -> Option<ArcSpan> {
    let root = nacre_exact::cylinder_pair::Frame::new(def).ruling_of(at).0;
    let (e_lo, e_hi) = (
        node_ruling(jd, cyl, def, lo)?,
        node_ruling(jd, cyl, def, hi)?,
    );
    let ends = if lo == hi {
        ArcEnds::Closed(&e_lo)
    } else {
        ArcEnds::Open(&e_lo, &e_hi)
    };
    span_about_seam(ends, &root, |p, q| Some(p.about_seam(q)))
}

/// **The point a name states, whatever kind it is** — a pierce point's cylinder is `cyl`, stated as
/// `def`. `None` where a plane of the name has no narrow world statement or the arithmetic overflows.
pub(crate) fn stated_coords(
    jd: &Judge<'_, WorkingPlane>,
    cyl: usize,
    def: &nacre_topo::CylinderRat,
    n: NodeId,
) -> Option<[nacre_exact::NumDef; 3]> {
    match n.kind() {
        NodeKind::Pierce { .. } => {
            let (meet, s) = pierce_meet(jd, cyl, def, n)?.into_exact()?;
            Some(meet.stated_at(&s))
        }
        NodeKind::ThreePlane(_) | NodeKind::PairPoint { .. } => stated_off_pierce(jd, n),
    }
}

/// [`stated_coords`] of a name no single cylinder's root is in; `None` for a pierce point.
fn stated_off_pierce(jd: &Judge<'_, WorkingPlane>, n: NodeId) -> Option<[nacre_exact::NumDef; 3]> {
    match n.kind() {
        NodeKind::ThreePlane(_) => Some(node_coords_rat(jd, n)?.map(nacre_exact::NumDef::from)),
        NodeKind::PairPoint { .. } => pair_point_at(jd, n).cloned(),
        NodeKind::Pierce { .. } => None,
    }
}

/// [`stated_coords`], a pierce point's cylinder looked up by its name.
pub(crate) fn stated_node(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    n: NodeId,
) -> Option<[nacre_exact::NumDef; 3]> {
    match pierce_name(n) {
        Some((_, cyl, _)) => stated_coords(jd, cyl, &cyls.get(cyl)?.def, n),
        None => stated_off_pierce(jd, n),
    }
}

/// Whether a ring's corners name a class the gate proved silent about some cylinder — the rings
/// whose corners have no rational coordinates for the gate's own reason
/// ([`crate::planes::WorkingCyl::is_silent`]).
pub(crate) fn names_a_silent_class(cyls: &[crate::planes::WorkingCyl], rb: &[RingEdge]) -> bool {
    rb.iter()
        .any(|e| three_plane_name(e.node).is_some_and(|t| crate::planes::silent_among(cyls, &t)))
}

/// **The box an arc on class `wc` lies in** — the box of its piece ([`crate::planes::lateral_box`]
/// of the axis band its section sweeps × the arc's angle): the arc's own reach on each axis, each
/// end stated exactly. The band is
/// [`crate::planes::trace_band`]'s — the circle's own station `[t, t]` across the axis, `t ± Δ` on
/// an oblique section, whose points rise and fall along the axis as they go round.
/// [`crate::planes::Theta::Whole`] is the whole section, whose box is `r·|e_k⊥|` about its centre on
/// axis `k` widened by the band. `None` for a class or circle with no exact description.
pub(crate) fn arc_box(
    jd: &Judge<'_, WorkingPlane>,
    wc: usize,
    def: &nacre_topo::CylinderRat,
    theta: crate::planes::Theta,
) -> Option<crate::planes::LateralBox> {
    let band = crate::planes::trace_band(&jd.world_rat(wc)?, def)?;
    crate::planes::lateral_box(
        def,
        &crate::planes::Footprint {
            span: Some(band),
            theta,
        },
    )
}

/// **A contribution's angular extent as the two radial vectors [`crate::planes::RimArc`] speaks**
/// — its ends realized and taken from the axis: `p − centre` with its part along `axis` taken off,
/// the radial a [`crate::planes::RimArc`] is made of. Across the axis the ends sit at the centre's
/// height and nothing is taken off; on an oblique section they rise and fall about it, and the
/// axial part would be counted again by the angular extent, which adds the band along the axis on
/// its own.
///
/// `ends` run counter-clockwise about the cylinder's axis — the convention `RimArc` carries, so
/// no reordering: a contribution's own order (`arrangement::CircleTrace::arc` states it), or a
/// ring edge's travel when it is counter-clockwise ([`ArcCarrier::ccw`]) and reversed when not. A node with
/// no rational coordinate (a `Wide` meet, a pierce whose root is irrational) gives
/// [`crate::planes::Theta::Whole`] rather than a guess, and so do two ends that are one node — a
/// closed edge runs the whole turn.
pub(crate) fn rim_arc_of(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    centre: &[nacre_exact::Rat; 3],
    axis: &[nacre_exact::Rat; 3],
    ends: [NodeId; 2],
) -> crate::planes::Theta {
    if ends[0] == ends[1] {
        return crate::planes::Theta::Whole;
    }
    let radial = |node: NodeId| -> Option<[nacre_exact::Rat; 3]> {
        let p = node_coords_rat(jd, node).or_else(|| pierce_coords_rat(jd, cyls, node))?;
        let v = nacre_exact::vec_sub_rat(&p, centre)?;
        nacre_exact::off_axis_rat(&v, axis)
    };
    (|| {
        Some(crate::planes::Theta::Arc(crate::planes::RimArc {
            from: radial(ends[0])?,
            to: radial(ends[1])?,
        }))
    })()
    .unwrap_or(crate::planes::Theta::Whole)
}

/// **The box of an arc edge on class `wc`, `ends` counter-clockwise about the axis** — the arc's
/// own ([`arc_box`] over its angle, [`rim_arc_of`] about the circle's centre on `wc`), or its
/// whole circle's where the arc's own cannot be formed, which holds it too. `None` where neither
/// has an exact description.
pub(crate) fn arc_edge_box(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    wc: usize,
    def: &nacre_topo::CylinderRat,
    ends: [NodeId; 2],
) -> Option<crate::planes::LateralBox> {
    let theta = circle_centre_rat(jd, wc, def)
        .ok()
        .map_or(crate::planes::Theta::Whole, |c| {
            rim_arc_of(jd, cyls, &c, &def.dir(), ends)
        });
    arc_box(jd, wc, def, theta).or_else(|| arc_box(jd, wc, def, crate::planes::Theta::Whole))
}

/// **Points whose box holds a ring**, in the judge's interval arithmetic — every corner, whatever
/// names it ([`node_point_hp`]), and for every arc the corners of its box ([`arc_edge_box`]). A
/// straight edge lies in its two corners' hull and an arc in its box, so the ring lies in the hull
/// of these points, and a point outside their box on some axis is outside the ring. **The arc's
/// ends are read about the axis**: a ring edge runs `node → to`, counter-clockwise about the axis
/// when [`ArcCarrier::ccw`] says so; read the other way they would name the complementary arc,
/// whose box is not a bound on this one. `wc` is the ring's class. `None` for a point the precision could not separate, or a class or
/// circle with no exact description.
///
/// Read backwards on a plate whose arc bulges past its corners' hull, the box proves a ray clear
/// of a face it passes through;
/// `a_pin_under_a_bulging_arc_is_inside_its_box_and_the_walk_places_it` locks the reading.
pub(crate) fn ring_box_points_hp(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    wc: usize,
    rb: &[RingEdge],
) -> Option<Vec<[nacre_exact::HpBounded; 3]>> {
    let prec = jd.standard.prec;
    let mut out = Vec::with_capacity(rb.len());
    for e in rb {
        out.push(node_point_hp(jd, cyls, e.node)?);
        if let Carrier::Arc(ac) = &e.carrier {
            let ends = if ac.ccw {
                [e.node, e.to]
            } else {
                [e.to, e.node]
            };
            let b = arc_edge_box(jd, cyls, wc, &ac.def, ends)?;
            let lo = [b.lo[0].hp(prec)?, b.lo[1].hp(prec)?, b.lo[2].hp(prec)?];
            let hi = [b.hi[0].hp(prec)?, b.hi[1].hp(prec)?, b.hi[2].hp(prec)?];
            out.extend((0..8usize).map(|bits| {
                std::array::from_fn(|k| if bits >> k & 1 == 0 { &lo[k] } else { &hi[k] }.clone())
            }));
        }
    }
    Some(out)
}

/// **Is `p` outside the box that holds the ring?** — then it is outside the ring. The box is
/// [`ring_box_points_hp`]'s — every corner whatever names it, and every arc's own box — in the
/// judge's interval arithmetic, and `p` is an interval too (a coordinate witness exactly, a corner
/// on a class with no world statement as its witness triangles' meet). A comparison whose interval
/// straddles zero proves nothing, and the answer is then `false`.
fn outside_ring_box(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    wc: usize,
    p: &[nacre_exact::HpBounded; 3],
    rb: &[RingEdge],
) -> bool {
    let Some(points) = ring_box_points_hp(jd, cyls, wc, rb) else {
        return false;
    };
    let prec = jd.standard.prec;
    (0..3).any(|k| {
        let signs: Vec<Option<bool>> = points
            .iter()
            .map(|x| p[k].sub(&x[k], prec).sign())
            .collect();
        signs.iter().all(|s| *s == Some(true)) || signs.iter().all(|s| *s == Some(false))
    })
}

/// **What a ring's box says of a point** where a class the gate passed silent names its corners or
/// the point — the question intervals answer with no chart to walk: outside the ring's box
/// ([`outside_ring_box`]) is [`Said::Out`]; anything else is the gate's undecidedness,
/// [`Said::Silent`]. A name the ray road ([`every_ray`]) could not read asks it alone
/// ([`silent_name_by_box`]): its point is an interval, and an interval origin has no rational ray
/// plane to solve an arc step against. A coordinate reads it first, as the filter before the walk
/// ([`rational_ring_side`]).
pub(crate) fn ring_box_says(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    wc: usize,
    p: &[nacre_exact::HpBounded; 3],
    rb: &[RingEdge],
) -> Said {
    if outside_ring_box(jd, cyls, wc, p, rb) {
        Said::Out
    } else {
        Said::Silent
    }
}

/// [`ring_box_says`] for a **name** holding a class the gate passed silent: such a name has no
/// rational coordinates, so no coordinate witness stands behind it, and it is asked as its
/// interval ([`node_point_hp`]).
pub(crate) fn silent_name_by_box(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    wc: usize,
    n: NodeId,
    rb: &[RingEdge],
) -> Said {
    match node_point_hp(jd, cyls, n) {
        Some(x) => ring_box_says(jd, cyls, wc, &x, rb),
        None => Said::Silent,
    }
}

/// **A node of a plane face as an interval** — [`Judge::three_hp`] for three planes,
/// [`PiercePoint::point_hp`] for a pierce point — exact or, with a plane of no world statement
/// among its two, an interval box ([`PiercePoint::Bounded`]). `None` for a meet the precision could
/// not separate, a pierce point no box states (a tangency on the interval road, a named meet that
/// fails its exact solve), or a cylinder missing from the table. A point of two cylinders' curve is the
/// interval of its stated coordinates.
pub(crate) fn node_point_hp(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    n: NodeId,
) -> Option<[nacre_exact::HpBounded; 3]> {
    match n.kind() {
        NodeKind::ThreePlane(t) => jd.three_hp(t, jd.standard.prec),
        NodeKind::PairPoint { .. } => {
            nacre_exact::NumDef::hp_all(pair_point_at(jd, n)?, jd.standard.prec)?
                .try_into()
                .ok()
        }
        NodeKind::Pierce { cyl, .. } => pierce_meet(jd, cyl, &cyls.get(cyl)?.def, n)?.point_hp(jd),
    }
}

/// **What a question that could not be stated exactly is refused as**, given the classes it read —
/// [`Said::undecided`]'s answer, named by the one rule ([`Said::reason`]).
pub(crate) fn undecided_reason(
    cyls: &[crate::planes::WorkingCyl],
    classes: &[usize],
) -> RejectReason {
    Said::undecided(cyls, classes).reason()
}

/// **The sign of a rational plane `a·x + b·y + c·z + d` at an interval point** — `Some(true)` when
/// positive, `None` when the interval straddles zero.
pub(crate) fn plane_sign_hp(
    plane: &[nacre_exact::Rat; 4],
    x: &[nacre_exact::HpBounded; 3],
    prec: usize,
) -> Option<bool> {
    use nacre_exact::HpBounded;
    let normal = [0, 1, 2].map(|k| HpBounded::of_rat(plane[k], prec));
    nacre_exact::dot3_hp(&normal, x, prec)
        .add(&HpBounded::of_rat(plane[3], prec), prec)
        .sign()
}

/// **A realized coordinate for a node of a plane face** — the `f64` sibling of
/// [`node_coords_rat`] and [`pierce_point`], which each answer for one variant only. `None` for a
/// point of two cylinders' curve.
///
/// **It lives here because the `match` does.** It dispatches on a [`NodeId`]'s variant exactly as
/// [`node_point_hp`] beside it does, and the two roads it dispatches between are already both here,
/// so this is where the third question about the same name belongs.
///
/// `cfg(test)` only while the audit is its one consumer. The seam table's `Vertex` minting
/// asks for the same pair of roads and will want it in production.
#[cfg(test)]
pub(crate) fn node_point_approx(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    n: NodeId,
) -> Option<[f64; 3]> {
    match n.kind() {
        NodeKind::ThreePlane(t) => nacre_geom::intersect::three_planes(
            &jd.planes[t[0]].plane,
            &jd.planes[t[1]].plane,
            &jd.planes[t[2]].plane,
        )
        .map(|p| p.as_array()),
        NodeKind::Pierce { cyl, .. } => pierce_point(jd, cyl, &cyls[cyl].def, n),
        NodeKind::PairPoint { .. } => None,
    }
}

/// **A pierce node's realized coordinate, derived from the name.**
///
/// The sibling of [`node_coords_rat`] for the other variant, and the two return types *are* the
/// distinction: a pierce coordinate is `a + b√c`, so the rational vessel next door cannot hold it
/// and only the cache can.
///
/// **It re-solves from the name rather than taking the producer's `(line, s)`** — the truth is
/// the definition and the coordinate is its cache. That is also what makes canonicalization
/// load-bearing: a name whose root failed to follow its pair through the sort designates the
/// *other* crossing, and the point moves where a test can see it.
///
/// **Strict about a tangency.** `Double` is answered only by `Tangent` and `Lo`/`Hi` only by
/// `Pair`, and the mismatches are `None` rather than a nearest guess — so a second name for a
/// tangency's one point is unrepresentable here, not merely discouraged.
///
/// `def` must be the cylinder class `n` names; the caller holds the class table's row and this has
/// no way to look one up, so `cyl` comes with it and the two are checked against the name rather
/// than promised — a mismatched pair would otherwise realize a real point of the *wrong* cylinder.
/// `None` is a three-plane node, a class with no rational description, a root the meet does not
/// have, or checked-`Rat` overflow.
pub(crate) fn pierce_point(
    jd: &Judge<'_, WorkingPlane>,
    cyl: usize,
    def: &nacre_topo::CylinderRat,
    n: NodeId,
) -> Option<[f64; 3]> {
    let (line, s) = pierce_meet(jd, cyl, def, n)?.into_exact()?;
    Some(nacre_exact::quad::branch_point_approx(&line, &s))
}

/// **The exact half of [`pierce_point`]** — the `(line, s)` the name designates, before it is
/// realized.
///
/// «the definition is the truth, the coordinate a cache»: the pair *is* the point and the `[f64;
/// 3]` beside it is its
/// realization, so the two are one function split in the middle rather than two solves. Every
/// exact question about a pierce point — its order along the line, its side of a plane, its θ about
/// the seam — takes this and never the realization.
/// **A pierce corner as a rational point, when it is one** — the meet line's point at its root,
/// for a root [`nacre_exact::quad::QuadVal::as_rat`] can state (a wall through or perpendicular
/// to the axis, a tangent wall's double root); `None` for any other corner or name.
///
/// A **supply of rational points**, not a coordinate vessel: [`node_coords_rat`]'s `None` for a
/// pierce node is a type fact ("the coordinate is `a + b√c`") that its callers route on, and it must
/// stay so. This answers a different question — "is there a rational point *here*?" — and is total
/// over its input: the witness supplies leave a corner it cannot state off their probe lists, the way
/// [`edge_interior_points`] abstains per edge, and the named reading of a vertex
/// ([`named_point_in_face`]) reads that point where it has one and another road where it has not. A
/// half-cylinder prism's cap has two corners, both pierce, both rational, and no other point.
pub(crate) fn pierce_coords_rat(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    n: NodeId,
) -> Option<[nacre_exact::Rat; 3]> {
    let (_, cyl, _) = pierce_name(n)?;
    let (line, s) = pierce_meet(jd, cyl, &cyls.get(cyl)?.def, n)?.into_exact()?;
    line.point_at(s.as_rat()?)
}
/// **Every rational point that names the interior of this *straight* ring edge** — the one rule,
/// with one arm per way the two ends can be described.
///
/// **One sentence, which must not be four spellings.** "A chord's midpoint" and "an edge's
/// interior point" are one rule — a chord rule refuses `Carrier::Arc` in as many words, so both
/// are *a point inside a straight edge*, differing only in how the ends are named. Spelled per
/// supply, it leaves a road with no edge witness at all, and a planar component whose every
/// corner grazes then has nothing left to say and refuses `NoClearRay` where the shape's truth is
/// `SelfTouchingResult`.
///
/// | arm | the ends | why it is inside |
/// |---|---|---|
/// | [`conjugate_midpoint`] | one solve's two roots (`Lo`/`Hi`) | the shared `mid`, `disc > 0` |
/// | [`pierce_ends_between`] | two solves on one line | a rational verified strictly between |
/// | [`rational_ends_midpoint`] | both rational | the midpoint of two rationals |
///
/// **An iterator, not an `Option`, and that is load-bearing.** The first two arms **both** match
/// a conjugate-rooted edge — the two roots share the plane pair and the cylinder, so `pierce_meet`
/// hands each end the same line, which is all the second arm asks — and they name **different**
/// points (a shared `mid` against a realized-then-verified midpoint). Folding them into one answer
/// would delete a witness silently.
///
/// **Measured over the lib + census corpus**, because the argument above is read off the
/// guards and a reader should not have to re-derive it: **284** edges where the first two arms both
/// answer and **0** where the first answers alone — so a fold to "the first arm that matches" would
/// drop 284 points. Those two are **stable across runs**; the other two are not, because proptest
/// fixtures reach this function, so they are given as orders: ~2·10³ edges where only the second arm
/// answers, and **~10⁴** where only the third — by a wide margin the
/// largest supply. (Three runs of the same tree: 10,963 / 13,027 / 11,075 for the third.)
///
/// **The order**: conjugate, then between, then the rational midpoint (which is disjoint
/// from both — a pierce end is not rational).
///
/// **Every arm lands *on* the edge**, which is what lets the component road wrap these in
/// [`Probe::Coord`]: that type's invariant is a point **on** the boundary, and an interior witness
/// "could be separated from the boundary by another component's wall".
pub(crate) fn edge_interior_points(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    e: &RingEdge,
) -> impl Iterator<Item = [nacre_exact::Rat; 3]> {
    [
        conjugate_midpoint(jd, cyls, e),
        pierce_ends_between(jd, cyls, e),
        rational_ends_midpoint(jd, e),
    ]
    .into_iter()
    .flatten()
}

/// **Arm b of [`edge_interior_points`] — a rational point strictly inside a straight edge whose
/// two ends are pierce corners on one line.** The chord witness needs the two ends to be one
/// solve's two roots; a cap's
/// section between the rulings of two *coaxial* cylinders — a bore inside a fillet, cut by a wall
/// within both radii — has its ends on two solves, one radical each, and every corner of that cell
/// irrational. Both ends still lie on one rational line (the pair `{wc, wall}`'s meet, the same
/// parametrization from either solve), so a **rational parameter between the two** names a point
/// of the edge's interior exactly: chosen by the realized midpoint, then **verified** against each
/// end in its own radical ([`rational_between`]). `None` for any other edge shape, or when the
/// two solves do not parametrize one line.
pub(crate) fn pierce_ends_between(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    e: &RingEdge,
) -> Option<[nacre_exact::Rat; 3]> {
    if !matches!(e.carrier, Carrier::Plane { .. }) {
        return None;
    }
    let (pa, ca, _) = pierce_name(e.node)?;
    let (pb, cb, _) = pierce_name(e.to)?;
    if pa != pb {
        return None;
    }
    let (la, sa) = pierce_meet(jd, ca, &cyls.get(ca)?.def, e.node)?.into_exact()?;
    let (lb, sb) = pierce_meet(jd, cb, &cyls.get(cb)?.def, e.to)?.into_exact()?;
    if la.base() != lb.base() || la.dir() != lb.dir() {
        return None;
    }
    la.point_at(rational_between(&sa, &sb)?)
}

/// A rational strictly between two quadratic values that need not share a radical: the realized
/// midpoint, taken exactly as the `f64` it is (`Rat::try_from_f64`), then **verified** against
/// each end in that end's own radical — a comparison with a rational is always formable. If the
/// midpoint lands outside (ends closer than the realization resolves), a few bisections toward
/// the realized interval's middle are tried; `None` when none is inside.
fn rational_between(
    a: &nacre_exact::quad::QuadVal,
    b: &nacre_exact::quad::QuadVal,
) -> Option<nacre_exact::Rat> {
    use nacre_exact::{Orient, Rat, quad::QuadVal};
    let (mut lo, mut hi) = (a.to_f64_approx(), b.to_f64_approx());
    if lo > hi {
        std::mem::swap(&mut lo, &mut hi);
    }
    let inside = |t: Rat| -> Option<bool> {
        let q = QuadVal::from_rat(t);
        let da = q.checked_sub(a)?.sign();
        let db = q.checked_sub(b)?.sign();
        // strictly between: on opposite sides of the two ends
        Some(matches!(
            (da, db),
            (Orient::Positive, Orient::Negative) | (Orient::Negative, Orient::Positive)
        ))
    };
    let mut mid = (lo + hi) / 2.0;
    for _ in 0..8 {
        let t = Rat::try_from_f64(mid)?;
        if inside(t)? {
            return Some(t);
        }
        // the realization put it outside: pull toward the interval's middle
        mid = (mid + (lo + hi) / 2.0) / 2.0;
    }
    None
}

/// **Every rational point a ring edge offers a witness supply** — its start corner, then the points
/// its interior names ([`edge_interior_points`]).
///
/// **The whole per-edge chain, in one place**, so that `nesting`'s witness supply and its
/// diagnostic twin do not each hold a copy — the interior half being one rule would still leave
/// the *corner* half written twice. The order: the corner first — rational if the node has
/// a three-plane name, else the pierce root's coordinates — then the interior arms.
///
/// **The component road one dimension up does not call this**: it already offers every corner as
/// a [`Probe::Named`], which is exact without coordinates at all, so it takes
/// [`edge_interior_points`] alone rather than minting a second description of a point it has.
pub(crate) fn edge_witness_points(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    e: &RingEdge,
) -> impl Iterator<Item = [nacre_exact::Rat; 3]> {
    node_coords_rat(jd, e.node)
        .or_else(|| pierce_coords_rat(jd, cyls, e.node))
        .into_iter()
        .chain(edge_interior_points(jd, cyls, e))
}

/// **Arm a of [`edge_interior_points`] — the midpoint of a ring edge whose two ends are one
/// solve's two roots** — rational, exactly, and strictly between them.
///
/// **A chord names its own middle.** `plane_plane_cylinder` builds the pair as
/// `lo = (mid, −half, disc)` and `hi = (mid, +half, disc)` — **one `mid`, shared** — so a segment
/// whose ends are that pair has `base + s.a()·dir` for its midpoint whichever end is asked, with
/// no second solve and no approximation. `disc > 0` for a `Pair`, so it is strictly inside.
///
/// **Conjugacy is a question about names, not values**: the two ends must carry the same canonical
/// plane pair, the same cylinder, and the two roots. That is also what keeps a *piece* of a chord
/// out — an edge cut short by another feature has a different node at one end, and
/// `split_at_crossings` states that "whether a crossing is on this segment is the caller's
/// question", which this answers by refusing to guess.
pub(crate) fn conjugate_midpoint(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    e: &RingEdge,
) -> Option<[nacre_exact::Rat; 3]> {
    use QuadRoot::{Hi, Lo};
    let (pa, ca, ra) = pierce_name(e.node)?;
    let (pb, cb, rb) = pierce_name(e.to)?;
    if pa != pb || ca != cb || !matches!((ra, rb), (Lo, Hi) | (Hi, Lo)) {
        return None;
    }
    // **The edge must *be* the segment between its ends, and an arc is not.** Two ends can
    // be one solve's two roots and still be joined by a **curve**: a plane cutting a circle names
    // both crossings, and *either* arc between them carries that same pair of names. The chord's
    // midpoint is then a point strictly inside the circle and **not on this ring at all** — and a
    // point off the ring is not a witness for it, since containment is read from a point *of* `a`
    // and a point in `a`'s interior answers a different question wherever `b` nests inside it.
    // Measured over the whole lib suite: 120 acceptances, **not one** curved carrier — an
    // all-arc ring is answered by `ring_own_circle` one arm up, and every ring that reaches here
    // offered two straight chords. The guard states the precondition; it does not describe a
    // population.
    if matches!(e.carrier, Carrier::Arc(_)) {
        return None;
    }
    let def = &cyls.get(ca)?.def;
    let (line, s) = pierce_meet(jd, ca, def, e.node)?.into_exact()?;
    let p = line.point_at(s.a())?;
    // **Asserted where the fact is made, not where it is consumed.** Both claims this
    // function rests on are checkable here and nowhere cheaper: that `MeetLine`'s `base`/`dir`
    // really do parameterize the two planes' meet (so `base + t·dir` is on both), and that the
    // shared `a()` lands **strictly between** the two roots (so it is strictly inside the
    // cylinder, which is what `disc > 0` buys). A producer change that broke either would
    // otherwise surface as a wrong containment answer two layers up.
    debug_assert!(
        [pa[0], pa[1]].iter().all(|&k| {
            jd.world_rat(k)
                .is_none_or(|c| nacre_exact::plane_side_rat(&c, &p) == nacre_exact::Orient::Zero)
        }),
        "a chord midpoint is on both of its planes"
    );
    debug_assert_eq!(
        nacre_exact::quad::cylinder_radial_side(&p, &def.origin(), &def.dir(), def.r2()),
        nacre_exact::Orient::Negative,
        "a chord midpoint is strictly inside the cylinder"
    );
    Some(p)
}

/// **The midpoint of a straight ring edge whose two ends are rational** — the arm the
/// other two never covered, because both of them start by asking for a pierce name.
///
/// The plainest case there is, and the one a planar component is made of: two three-plane corners
/// joined by a straight step. Its midpoint is the average of two rationals, exact, and strictly
/// between the ends, so it is a point of the edge's interior — on the ring, which is what a
/// witness for the ring has to be.
fn rational_ends_midpoint(
    jd: &Judge<'_, WorkingPlane>,
    e: &RingEdge,
) -> Option<[nacre_exact::Rat; 3]> {
    if !matches!(e.carrier, Carrier::Plane { .. }) {
        return None;
    }
    let (a, b) = (node_coords_rat(jd, e.node)?, node_coords_rat(jd, e.to)?);
    let half = nacre_exact::Rat::new(1, 2)?;
    let p = nacre_exact::vec_scale_rat(&nacre_exact::vec_add_rat(&a, &b)?, half)?;
    // Asserted where the fact is made: the two ends share the two planes this edge rides, so the
    // midpoint is on both of them. The same postcondition `conjugate_midpoint` states below, in the
    // vocabulary this arm's ends come in.
    debug_assert!(
        {
            let shared = three_plane_name(e.node)
                .zip(three_plane_name(e.to))
                .map(|(x, y)| x.into_iter().filter(|k| y.contains(k)).collect::<Vec<_>>());
            shared.is_none_or(|ks| {
                ks.iter().all(|&k| {
                    jd.world_rat(k).is_none_or(|c| {
                        nacre_exact::plane_side_rat(&c, &p) == nacre_exact::Orient::Zero
                    })
                })
            })
        },
        "an edge midpoint is on the planes its two ends share"
    );
    Some(p)
}

/// **A pierce node's meet, re-solved from its name** ([`PiercePoint`]) — the two classes' world
/// coefficients and the cylinder, never a producer's coordinate.
///
/// `None` is a three-plane node — a point on a cylinder is represented on the cylinder (`Aliases`'
/// `rep_rank`: a pierce name outranks a three-plane one), so a ruling's or an arc's end is a pierce
/// name; only a hand-built fixture hands one in, and `arc_at` and `coord_key` ask the kind first
/// regardless — or one of [`Judge::pierce`]'s causes. Of those, the cylinder gate refuses a `Wide`
/// name before any arrangement; an overflow is reachable (long decimals at a small scale) and is the
/// one cause `WitnessNotRational`, the name most callers give this `None`, is true of.
///
/// Measured over the suite, the census and the ignored sweep: no cause fires on the product road —
/// the only hits are the first cause, from `a_circle_meeting_a_ruling_is_refused_by_name`'s
/// hand-built ruling.
///
/// A point of two cylinders' curve ([`NodeKind::PairPoint`]) is no pierce point and `None` as well:
/// where it is, is [`pair_point_at`]'s, which a caller that can hold one asks first.
pub(crate) fn pierce_meet(
    jd: &Judge<'_, WorkingPlane>,
    cyl: usize,
    def: &nacre_topo::CylinderRat,
    n: NodeId,
) -> Option<PiercePoint> {
    let (planes, root) = match n.kind() {
        NodeKind::Pierce {
            planes,
            cyl: named,
            root,
        } => {
            debug_assert_eq!(
                named, cyl,
                "the def handed in is not the cylinder the name says"
            );
            (planes, root)
        }
        NodeKind::ThreePlane(_) | NodeKind::PairPoint { .. } => return None,
    };
    jd.pierce(planes, cyl, def, root)
}

/// **A node as the point a cylinder question reads** — a three-plane corner, a pierce point, or a point
/// of its curve with another cylinder.
/// The key [`loop_winding`]'s lexicographic scan orders by, and the points a circle's order reads
/// off interval boxes. An arc's own minimum is ordered in the same currency: it is the pierce point
/// of the cap plane, a plane through the axis, and the cylinder (`winding`'s `arc_extremum_winding`), though
/// no ring node stands there.
///
/// **The arms are not widths of one thing, they are *kinds*.** A three-plane node is
/// the rational meet of three planes; a pierce node's coordinate is `a + b√c` and no rational
/// vessel holds it; a pair point's is a root of a higher degree, stated as an expression. That is why
/// this is an enum and not a `[Rat; 3]` with a decline: the later arms are not a precision failure to be
/// lifted, they are different numbers.
pub(crate) enum NodePoint {
    /// The three classes, handed to `Judge::cmp_coord` — which keeps its toleranced ladder and its
    /// escalation.
    Three([usize; 3]),
    /// The point a plane pair cuts out of a cylinder: `base + s·dir` with `s = a + b√c`.
    /// Boxed: this arm is an order of magnitude wider than a name, and a ring of names is the
    /// common case.
    Pierce(Box<PiercePoint>),
    /// A point of two cylinders' curve, by its coordinates.
    Stated(Box<[nacre_exact::NumDef; 3]>),
}

impl NodePoint {
    /// Node `n` as a point of a question about cylinder `cyl` — `None` for a point of
    /// other cylinders or one no meet states ([`pierce_meet`]).
    pub(crate) fn on(
        jd: &Judge<'_, WorkingPlane>,
        cyl: usize,
        def: &nacre_topo::CylinderRat,
        n: NodeId,
    ) -> Option<NodePoint> {
        match n.kind() {
            NodeKind::ThreePlane(t) => Some(NodePoint::Three(t)),
            NodeKind::Pierce { cyl: c, .. } if c == cyl => {
                pierce_meet(jd, cyl, def, n).map(|p| NodePoint::Pierce(Box::new(p)))
            }
            NodeKind::PairPoint { cyls, .. } if cyls.contains(&cyl) => {
                Some(NodePoint::Stated(Box::new(pair_point_at(jd, n)?.clone())))
            }
            NodeKind::Pierce { .. } | NodeKind::PairPoint { .. } => None,
        }
    }

    /// The point the judge reads.
    pub(crate) fn point(&self) -> nacre_judge::cylinder::CylPoint<'_> {
        use nacre_judge::cylinder::CylPoint;
        match self {
            NodePoint::Three(t) => CylPoint::Three(*t),
            NodePoint::Pierce(p) => CylPoint::Pierce(p),
            NodePoint::Stated(at) => CylPoint::Stated(at),
        }
    }
}

/// **The plane whose section of the cylinder places pierce point `n` along its generator** — a
/// plane of the point's name not along the axis ([`crate::planes::section_plane`]). The point lies
/// on that plane's section, so on the generator through the point the section stands exactly at the
/// point. `None` for a three-plane name, a name with no such plane, or a plane with no world
/// statement.
///
/// The name need not carry the wall whose ruling the point is on (a station the sweep minted
/// does). A corner the operand named (`Pierce{[cap, t], Double}`, a fillet's tangent corner) lies
/// on that ruling too when the wall contains it, and is placed the same way: by its cap.
pub(crate) fn section_of(
    jd: &Judge<'_, WorkingPlane>,
    def: &nacre_topo::CylinderRat,
    n: NodeId,
) -> Option<[nacre_exact::Rat; 4]> {
    let (planes, _, _) = pierce_name(n)?;
    crate::planes::section_plane(planes.iter().filter_map(|&c| jd.world_rat(c)), def)
}

/// **Which of two points on one generator of cylinder `k` stands higher along its axis** — the
/// order of their sections ([`section_of`]) on that generator, asked of `a` as a [`ChartPoint`]
/// ([`ChartPoint::order`] — with no generator where the two sections are apart or one plane, and on
/// the generator through `a`, [`exact_point`], where they cross or touch). `None` where a point has
/// no section, or the order needs `a`'s generator and `a` has no exact point.
pub(crate) fn height_order_on_generator(
    jd: &Judge<'_, WorkingPlane>,
    k: usize,
    def: &nacre_topo::CylinderRat,
    a: NodeId,
    b: NodeId,
) -> Option<core::cmp::Ordering> {
    if [a, b]
        .iter()
        .any(|n| matches!(n.kind(), NodeKind::PairPoint { .. }))
    {
        // The points stand on one generator, so along the axis is along it.
        let m = def.dir().map(nacre_exact::NumDef::from);
        let height = |n: NodeId| -> Option<nacre_exact::NumDef> {
            let p = stated_coords(jd, k, def, n)?;
            Some(p[0].mul(&m[0]).add(&p[1].mul(&m[1])).add(&p[2].mul(&m[2])))
        };
        return Some(height(a)?.cmp_value(&height(b)?));
    }
    let realize = || exact_point(jd, k, def, a).ok();
    ChartPoint::lazy(section_of(jd, def, a)?, &realize).order(&section_of(jd, def, b)?, def)
}

/// Whether a node is a pierce point one of whose planes has no world statement — the population
/// the interval readings below are for, and the only one.
pub(crate) fn names_a_nameless_plane(jd: &Judge<'_, WorkingPlane>, n: NodeId) -> bool {
    pierce_name(n).is_some_and(|(planes, _, _)| planes.iter().any(|&c| jd.planes[c].world.is_err()))
}

/// **Is `n` strictly inside the counter-clockwise arc `lo → hi`**, three points of cylinder `cyl`
/// read from their interval boxes: travelling counter-clockwise about the axis `m`, `(lo, n, hi)` is
/// in that order exactly when `m · ((n − lo) × (hi − lo)) > 0` — the sign of the triangle's turn
/// about the axis ([`Judge::circle_turn`] — `n` need not share the arc's height). `None` where the
/// boxes cannot say (two names for one point among them, or too little precision); the interval twin of the name road's
/// `circular_order`, and asked only where a point has no exact meet.
///
/// **`lo == hi` is the closed arc** — the circle a single node cuts, its whole turn from that
/// node back to it — and every other point of the circle is inside it: `n` is inside exactly when
/// it is not the node, which the boxes say by being apart (`None` when they cannot prove it).
pub(crate) fn between_on_circle_hp(
    jd: &Judge<'_, WorkingPlane>,
    cyl: usize,
    def: &nacre_topo::CylinderRat,
    lo: NodeId,
    hi: NodeId,
    n: NodeId,
) -> Option<bool> {
    let (a, b) = (
        NodePoint::on(jd, cyl, def, lo)?,
        NodePoint::on(jd, cyl, def, n)?,
    );
    if lo == hi {
        if n == lo {
            return Some(false);
        }
        return jd.points_apart(a.point(), b.point()).then_some(true);
    }
    let c = NodePoint::on(jd, cyl, def, hi)?;
    jd.circle_turn(def, a.point(), b.point(), c.point())
}

/// **A plane's normal in primitive form** — divided by the gcd of its own three components.
///
/// **The canonicalisation that made the name narrow was over *four* coefficients, and a
/// reader of three does not inherit it.** A [`nacre_exact::PlaneName`] is normalised by
/// clearing denominators, dividing out the **content of all four**, and fixing a sign; so the
/// normal `(a, b, c)` keeps a factor of `gcd(a,b,c) / gcd(a,b,c,d)`. For an axis-aligned class at
/// an offset that needs a long decimal — `z = s`, coefficients `(0, 0, D, −N)` with `gcd(D,N) = 1`
/// — that leftover factor is exactly **the offset's denominator**, and it can be arbitrarily
/// large while the plane itself is the plainest one there is.
///
/// The rescale is by a **positive** rational, so every direction derived from the normal is
/// unchanged and only the width moves: over the distinct class normals sampled from this corpus,
/// the widest component fell from a median of 51 bits to **1**.
///
/// **Total.** Class coefficients arrive as a canonical *integer* 4-vector ([`Judge::world_rat`] is
/// `PlaneName::narrow()`), so the gcd is an integer one and the
/// division is exact. A component that is somehow not an integer is returned untouched rather than
/// guessed at — the structural argument can rot without this quietly changing an answer.
fn primitive_normal(n: &[nacre_exact::Rat; 3]) -> [nacre_exact::Rat; 3] {
    // `unsigned_abs` rather than `abs`: the latter panics on `i128::MIN`, and a panic is a worse
    // answer than the wide arithmetic this exists to avoid.
    fn gcd(a: u128, b: u128) -> u128 {
        let (mut a, mut b) = (a, b);
        while b != 0 {
            let t = a % b;
            a = b;
            b = t;
        }
        a
    }
    let mut g = 0u128;
    for c in n.iter() {
        if c.denom() != 1 {
            return *n;
        }
        g = gcd(g, c.numer().unsigned_abs());
    }
    // `g == 0` is the zero normal (no plane, and `of_normal` says so); `g == 1` is already
    // primitive. Both leave the statement alone, and so does the one `u128` that has no `i128`
    // (a lone `i128::MIN` component) — declining to divide is never wrong here.
    let Ok(g) = i128::try_from(g).map(|g| g.max(1)) else {
        return *n;
    };
    if g == 1 {
        return *n;
    }
    core::array::from_fn(|k| nacre_exact::Rat::from_int(n[k].numer() / g))
}

/// **A rational 2D chart of a plane**, for the walk over a ring with an arc or a corner that is not
/// rational ([`point_in_mixed_ring`]) and for the in-plane steps that mint cap witnesses
/// (`witnesses::ring_interior_candidates`). A polygon of rational corners is not read here: it
/// needs neither, and reads its plane's own coordinates ([`plane_polygon_side`]).
///
/// `e₁ = ê_k × n` for the first basis axis giving a nonzero cross, `e₂ = n × e₁`. The chart is
/// deliberately **not** orthonormal: crossing parity is invariant under any affine isomorphism of
/// the plane, and demanding unit vectors would need square roots that leave the rationals. One
/// copy of this rule for its two readers, because the walk abstains where a corner sits on its ray,
/// and a second frame moves which corners do.
///
/// **"Not orthonormal" is not "not orthogonal", and three cheaper charts die on the
/// difference.** `e₁·e₂ = e₁·(n × e₁) = 0`, so this is an **orthogonal, non-unit frame
/// of the plane** — and that is what makes [`Self::axes`]'s sentence ("the parity walks its ray
/// along `e₁`") a true statement about the *world*: in a skew frame the direction of "y fixed, x
/// increasing" is not `e₁`. Measured refutations, so the next reader does not re-derive them:
/// - **Drop a coordinate** (`e₁ = ê_i`, `e₂ = ê_j`, zero arithmetic) for every reader, the polygon
///   too: census **398 → 389 rows**, `arcwalls rrect-box` and `roundplate` — rings the walk reads —
///   falling to `NoClearRay`. Parity is affine-invariant but the walk's **abstentions are not**,
///   and the dropped axes leave a tilted plane as directions. With only the polygon dropping
///   ([`plane_polygon_side`]) the census is unchanged, so those rows are the walk's and the
///   witnesses'.
/// - **`e₂ = ê_k`** (zero arithmetic, `e₁` untouched, and on the plane `p·e₂_old = |n|²p_k + n_k·d`
///   is a *positive affine* image of `p_k`, so every comparison and `orient2d` sign is identical):
///   refuted because `witnesses::ring_interior_candidates` walks these axes as **3-D directions in
///   the plane** to mint cap witnesses, and `ê_k·n = n_k ≠ 0` leaves it. An axis here is a
///   direction, not only a coordinate functional.
/// - **`e₂ = ê_j × n`** (degree 1 in `n`, so no squaring, and it *is* in the plane): not
///   orthogonal to `e₁`, so it rotates the ray's level set — the same axis the first one died on.
///
/// ⇒ the only change that provably moves nothing is a **positive rescale** of `n`, which is what
/// [`primitive_normal`] does.
pub(crate) struct Chart2dRat {
    e1: [nacre_exact::Rat; 3],
    e2: [nacre_exact::Rat; 3],
}

impl Chart2dRat {
    /// The chart of the plane with normal `n`. `None` on a zero normal, or when `e₂ = n × e₁`
    /// leaves `i128` — which after [`primitive_normal`] means the **primitive** normal is itself
    /// past ~2⁶³, not that a spurious factor rode in on it.
    ///
    /// **The rescale is first, and it changes no direction**: `ê_k × n` cannot overflow (its
    /// factors are 0 and 1) and parallelism is scale-invariant, so `k` is the same index either
    /// way, and both axes come out along the same directions — only narrower. What the corpus meets
    /// without it is width, never geometry: an axis-aligned class at an offset with a long decimal
    /// carries that offset's denominator in its normal, and `e₂` squares it.
    pub(crate) fn of_normal(n: &[nacre_exact::Rat; 3]) -> Option<Self> {
        let zero = nacre_exact::Rat::from_int(0);
        let basis = |k: usize| -> [nacre_exact::Rat; 3] {
            let mut e = [zero; 3];
            e[k] = nacre_exact::Rat::from_int(1);
            e
        };
        let n = &primitive_normal(n);
        let e1 = (0..3)
            .filter_map(|k| nacre_exact::cross3_rat(&basis(k), n))
            .find(|e| e.iter().any(|c| *c != zero))?;
        let e2 = nacre_exact::cross3_rat(n, &e1)?;
        Some(Chart2dRat { e1, e2 })
    }

    /// The chart of the plane with normal `n` and `p`'s coordinates in it — `None` where either
    /// leaves `Rat` (or `n` is zero).
    pub(crate) fn with_point(
        n: &[nacre_exact::Rat; 3],
        p: &[nacre_exact::Rat; 3],
    ) -> Option<(Self, [nacre_exact::Rat; 2])> {
        let chart = Self::of_normal(n)?;
        let q = chart.project(p)?;
        Some((chart, q))
    }

    /// A point's chart coordinates.
    pub(crate) fn project(&self, p: &[nacre_exact::Rat; 3]) -> Option<[nacre_exact::Rat; 2]> {
        Some([
            nacre_exact::dot_rat(p, &self.e1)?,
            nacre_exact::dot_rat(p, &self.e2)?,
        ])
    }

    /// The chart's two in-plane axes — the mixed-ring parity walks its ray along `e1` (one
    /// decision rule with this chart, not a second spelling of a basis).
    pub(crate) fn axes(&self) -> (&[nacre_exact::Rat; 3], &[nacre_exact::Rat; 3]) {
        (&self.e1, &self.e2)
    }
}

/// **Where `p` is against the polygon of rational `corners` on the plane `plane`** — inside,
/// outside or on it, read in the plane's **own coordinates**: the first coordinate `k` whose normal
/// component is nonzero is dropped, and the other two go to
/// [`nacre_geom::intersect::point_in_ring_2d_rat`]. `None` only for a zero normal.
///
/// **Why a dropped coordinate and not [`Chart2dRat`]**: inside, outside and on the boundary are
/// invariant under any injective linear map of the plane, and dropping `k` is one where `n_k ≠ 0`
/// (its kernel `ê_k` leaves the plane). The polygon reading abstains nowhere — a corner on the ray
/// is decided by the half-open rule — so the frame cannot move an answer, as it moves the walk's
/// abstentions. The coordinates are the stored ones, so nothing is formed that could leave `Rat`,
/// and every sign is [`nacre_exact::orient2d_rat`]'s, which is total.
///
/// **`p` and the corners lie on the plane.** Off it the two projections differ (the chart's is
/// orthogonal, this one runs along `ê_k`); every caller asks of a point on the class it reads, and
/// a debug build checks each one.
pub(crate) fn plane_polygon_side(
    plane: &[nacre_exact::Rat; 4],
    p: &[nacre_exact::Rat; 3],
    corners: &[[nacre_exact::Rat; 3]],
) -> Option<nacre_geom::intersect::RingSide> {
    let zero = nacre_exact::Rat::from_int(0);
    let n = [plane[0], plane[1], plane[2]];
    let k = (0..3).find(|&k| n[k] != zero)?;
    debug_assert!(
        core::iter::once(p)
            .chain(corners)
            .all(|x| nacre_exact::plane_side_rat(plane, x) == nacre_exact::Orient::Zero),
        "a polygon is read of points on its plane"
    );
    #[cfg(test)]
    super::polygon_probe::note(&n, p, corners);
    let drop = |x: &[nacre_exact::Rat; 3]| [x[(k + 1) % 3], x[(k + 2) % 3]];
    let ring: Vec<_> = corners.iter().map(drop).collect();
    Some(nacre_geom::intersect::point_in_ring_2d_rat(drop(p), &ring))
}
