use super::*;
use nacre_geom::intersect::RingSide;
/// **Is the point `p` inside this component**, asked along the ray `p + t·dir` — the coordinate
/// twin of [`point_in_component`].
///
/// **Two roads, one crossing rule.** The two differ only in how the *point* arrives: a
/// three-plane name (exact without coordinates, so it survives a rotated class) or rational
/// coordinates (the only thing a curved component can offer, since none of its faces carries a
/// vertex). Everything they ask about a **face** — a circle's radial side, a band's roots and
/// axial span, the abandon-on-boundary policy — is the same rule and is called, not restated.
/// Restating it is how the two would come to disagree about a graze.
///
/// **What is measured, and what is owed.** `an_enclosed_cylindrical_void_is_a_cavity` is the
/// fixture that makes this road say `true`, and it goes red if the road is stubbed to `false` —
/// two *disjoint* bodies would not, since their answer is "outside" whatever the road does.
///
/// The **curved** arm is barely loaded from here: this road is entered a handful of times in
/// the suite and mostly looks at no cylinder face at all (the other component is all planes —
/// the void fixture's is a box); where it does (`two_cylinders_with_coplanar_caps_fuse_apart`)
/// the ray misses. Nor can a fixture with parallel axes do better: the gate refuses any boolean
/// whose two cylinders' faces it cannot prove apart (spans and arcs), so a ray from one
/// cap's centre crosses the other lateral **0 or 2 times** and the parity is the same. What loads the lateral
/// road ([`lateral_face_crossings`]) is the **named** road's probes — the crossing
/// census's corner Commons, whose vertex rays cross the other half's panel — and the lattice
/// oracle on the through-boss; a real `k = 1` from a coordinate probe wants a ∥ wall inside the
/// strip — a population the gate **serves** rather than refuses (a crossing or a
/// tangency), so what owes this arm a fixture is the rulings road, not a refusal.
///
/// [`Said::In`] or [`Said::Out`] decide; [`Said::Abstain`] is a ray that grazed, and
/// [`Said::Silent`] one stopped by a class the gate passed silent — a face on such a class it could
/// not show it misses, or a crossing that neither the box nor the walk of a ring that class names
/// could place; [`Said::Unformed`] one that needed a value past `Rat` — the ray's own planes, a
/// crossing, a face's reading. In each the caller has other directions to try, and names the
/// list it runs out by ([`WitnessTally`]).
pub(crate) fn point_in_faces_rat(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    p: &[nacre_exact::Rat; 3],
    dir: &[nacre_exact::Rat; 3],
    faces: &[CompFace],
) -> Result<Said, BoolError> {
    use nacre_exact::Rat;
    let zero = Rat::from_int(0);
    if dir.iter().all(|c| *c == zero) {
        return Err(reject(RejectReason::DegenerateWitness));
    }
    // The half this road counts is **ahead** of the origin, so its cut plane's negative side is
    // `dir·(x − p) > 0` — the mirror of the named road, which counts behind. Either half has the
    // same parity; what matters is that one road picks one.
    let Some(ahead) = (|| {
        let n = [
            zero.checked_sub(dir[0])?,
            zero.checked_sub(dir[1])?,
            zero.checked_sub(dir[2])?,
        ];
        Some([
            n[0],
            n[1],
            n[2],
            zero.checked_sub(nacre_exact::dot3_rat(&n, p)?)?,
        ])
    })() else {
        return Ok(Said::Unformed);
    };
    let Some(line) = planes_through_line(p, dir) else {
        return Ok(Said::Unformed);
    };

    let mut count = 0usize;
    for f in faces {
        let q = match &f.surf {
            CompSurf::Cylinder(def) => {
                // A circle or polygon outer on a cylinder face has no producer; refusing to
                // guess costs the caller another direction, never a wrong answer.
                let BoundEdges::Lateral(loops) = &f.outer else {
                    return Ok(Said::Abstain);
                };
                match lateral_face_crossings(jd, [&line[0], &line[1]], def, loops, &ahead) {
                    Some(CurvedHit::Counted(k)) => {
                        count += k;
                        continue;
                    }
                    Some(CurvedHit::Graze) | None => return Ok(Said::Abstain),
                }
            }
            CompSurf::Plane(q) => *q,
        };
        // **The face is read by its cause.** A class with no world statement — one the gate proved
        // silent about the cylinders — has no rational crossing with the ray, so the one question
        // its interval answers is whether the ray misses the face: every corner strictly to one
        // side of a plane through the ray, or strictly behind its origin ([`ray_misses_face`]).
        // What that cannot show — the ray may well cross the face — this ray cannot count, and
        // another direction may miss it. A face on a stated plane whose outline a silent class
        // names has an exact crossing, and is read like any stated face below; the ring that class
        // names is read inside the one coordinate reading of a ring, by its box and then its walk.
        let Some(coeffs) = jd.world_rat(q) else {
            let unstated = crate::planes::silent_among(cyls, &[q])
                || std::iter::once(&f.outer)
                    .chain(&f.inner)
                    .any(|b| matches!(b, BoundEdges::Ring(r) if names_a_silent_class(cyls, r)));
            if !unstated {
                return Ok(Said::Unformed);
            }
            if ray_misses_face(jd, cyls, q, &line, &ahead, f) {
                continue;
            }
            return Ok(Said::Silent);
        };
        let n = [coeffs[0], coeffs[1], coeffs[2]];
        let (Some(nd), Some(residual)) = (
            nacre_exact::dot3_rat(&n, dir),
            nacre_exact::dot3_rat(&n, p).and_then(|v| v.checked_add(coeffs[3])),
        ) else {
            return Ok(Said::Unformed);
        };
        // **Parallel is the origin's question, not the ray's.** `nd == 0` and a nonzero
        // residual is a plain miss. `nd == 0` with a zero residual is the ray lying **in** this
        // plane, where it never passes from one side of the face to the other — zero crossings —
        // *unless* the origin is on the face itself, and then "is the origin inside the component"
        // has no answer. That is exactly the `t == 0` policy below, so the two are one arm: a
        // coplanar ray is the origin's own crossing.
        let t = if nd == zero {
            if residual != zero {
                continue;
            }
            zero
        } else {
            let Some(t) = (|| -> Option<Rat> {
                zero.checked_sub(residual)?
                    .checked_mul(Rat::new(nd.denom(), nd.numer())?)
            })() else {
                return Ok(Said::Unformed);
            };
            t
        };
        if t < zero {
            continue; // behind the origin
        }
        let Some(x) = (|| -> Option<[Rat; 3]> {
            let mut x = *p;
            for k in 0..3 {
                x[k] = x[k].checked_add(t.checked_mul(dir[k])?)?;
            }
            Some(x)
        })() else {
            return Ok(Said::Unformed);
        };
        // The face is read by the one coordinate reading of a face ([`rational_point_in_face`]); a
        // ring a silent class names is read there by its box and then its walk, and what neither
        // can place leaves this ray to the gate's undecidedness.
        let material = match rational_point_in_face(jd, cyls, q, &x, f)? {
            Said::In => true,
            Said::Out => false,
            why @ (Said::Unformed | Said::Silent | Said::Abstain) => return Ok(why),
        };
        if t == zero {
            // The crossing is the ray's own origin — either the ray meets this plane there, or it
            // lies in it. On the face's material the query sits on the component's boundary, where
            // "inside" has no answer; off it, the plane is touched (or run along) at points
            // outside the face and counts for nothing.
            if material {
                return Ok(Said::Abstain);
            }
            continue;
        }
        if material {
            count += 1;
        }
    }
    Ok(if count % 2 == 1 { Said::In } else { Said::Out })
}

/// **Does the ray miss this face, provably?** — the points whose box holds the face's outline, in
/// the judge's interval arithmetic ([`ring_box_points_hp`]), all strictly on one side of either
/// plane through the ray (`line`: the ray's line misses the outline's hull), or all strictly on the
/// positive side of `ahead` (behind the origin, the half this road does not count). `false` — not
/// shown, not "crossed" — for an outline that is not a ring or a point the precision could not
/// separate. `q` is the face's class.
fn ray_misses_face(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    q: usize,
    line: &[[nacre_exact::Rat; 4]; 2],
    ahead: &[nacre_exact::Rat; 4],
    f: &CompFace,
) -> bool {
    let BoundEdges::Ring(r) = &f.outer else {
        return false;
    };
    let Some(corners) = ring_box_points_hp(jd, cyls, q, r) else {
        return false;
    };
    let prec = jd.standard.prec;
    let one_side = |plane: &[nacre_exact::Rat; 4]| {
        let signs: Vec<Option<bool>> = corners
            .iter()
            .map(|x| plane_sign_hp(plane, x, prec))
            .collect();
        signs.iter().all(|s| *s == Some(true)) || signs.iter().all(|s| *s == Some(false))
    };
    one_side(&line[0])
        || one_side(&line[1])
        || corners
            .iter()
            .all(|x| plane_sign_hp(ahead, x, prec) == Some(true))
}

/// **Where `p` is against this circle** — inside its disk, outside, or on the circle.
///
/// It takes **coordinates** — the coordinate road's reading. The rule is `cylinder_radial_side`'s, a
/// circle bound being `cylinder ∩ plane`, so "inside the disk" is "inside the cylinder's radius";
/// a named point asks the judge's radial side ([`named_point_in_disk`]), which reads the same rule
/// at the name's exact point.
pub(crate) fn point_in_disk(p: &[nacre_exact::Rat; 3], def: &nacre_topo::CylinderDef) -> RingSide {
    match nacre_exact::cylinder_radial_side(p, &def.origin(), &def.dir(), def.r2()) {
        nacre_exact::Orient::Negative => RingSide::Inside,
        nacre_exact::Orient::Positive => RingSide::Outside,
        nacre_exact::Orient::Zero => RingSide::OnBoundary,
    }
}

/// **What the rational point `p` on class `wc` says of this ring as a witness** — [`rational_ring_side`]
/// read as one witness reads it: `In` or `Out`; a point on the ring cannot rank itself and
/// [`Said::Abstain`]s; what keeps the reading from saying is said as it said it. The 2-D coordinate
/// witness (`nesting`) asks it of a cell, and the one coordinate reading of a face
/// ([`rational_point_in_face`]) of each of the face's rings.
pub(crate) fn rational_point_in_ring(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    wc: usize,
    p: &[nacre_exact::Rat; 3],
    ring: &[RingEdge],
) -> Result<Said, BoolError> {
    Ok(rational_ring_side(jd, cyls, wc, p, ring)?.said())
}

/// What a reading of a point against a ring or a face says — [`rational_ring_side`]'s,
/// [`named_point_in_face`]'s.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RingRead {
    /// Where the point is.
    At(RingSide),
    /// Why the reading could not say, as one witness would say it.
    Cannot(Said),
}

impl RingRead {
    /// **The reading as one witness says it** — `In` or `Out`; a point on the boundary cannot rank
    /// itself and abstains; what kept the reading from saying is said as it said it.
    pub(crate) fn said(self) -> Said {
        match self {
            RingRead::At(RingSide::Inside) => Said::In,
            RingRead::At(RingSide::Outside) => Said::Out,
            RingRead::At(RingSide::OnBoundary) => Said::Abstain,
            RingRead::Cannot(said) => said,
        }
    }
}

/// **Where the rational point `p` on class `wc` is against this ring** — the one exact reading of a
/// coordinate against a ring: inside, outside or on it ([`RingRead::At`]), or what keeps it from
/// saying ([`RingRead::Cannot`]). The one witness reading ([`rational_point_in_ring`]) and the named
/// reading of a point ([`named_point_in_face`]) both ask it.
///
/// It says [`RingRead::Cannot`] when it cannot place the point, named by why: [`Said::Silent`] for
/// a ring whose corners name a class the gate passed silent, [`Said::Unformed`] for one with a
/// three-plane corner no exact meet spells, or for a value that could not be formed — a class with
/// no rational description, the chart past `Rat` — and [`Said::Abstain`] where the walk over exact
/// corners abstains (a point on a mixed ring among its causes — the walk does not tell it from a
/// graze). `Err` is a producer defect, a ring below the floor ([`ring_below_floor`]).
/// **The order is the rule; the cause that knows itself speaks first.**
/// 1. A ring a silent class names has no rational corners, for the gate's own reason, and the
///    point outside its box is outside it ([`ring_box_says`]) — an answer that needs no chart.
/// 2. A ring below the floor ([`ring_below_floor`]) is no boundary: the polygon walk would answer
///    `Outside` by contract and make it invisible. A ring with an arc reaches the floor at two
///    edges — a lens, a chord and its arc, a half-disc cap — and is read below: refusing it at
///    three edges refuses six census cells for being what they are, a boss straddling a bore and an
///    annulus profile in each of the three operations (measured).
/// 3. The chart is formed here, once per ring, so its overflow has one name on both roads.
/// 4. A ring with a pierce corner, an arc step or a three-plane corner no exact meet spells takes
///    the walk ([`point_in_mixed_ring`]), which reads such a corner as the judge's box for it.
/// 5. Every other ring is a polygon of rational corners in the class's chart
///    ([`nacre_geom::intersect::point_in_ring_2d_rat`] — half-open in y, so a corner on the ray is
///    decided rather than abstained on), and a point on the polygon is on it.
pub(crate) fn rational_ring_side(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    wc: usize,
    p: &[nacre_exact::Rat; 3],
    ring: &[RingEdge],
) -> Result<RingRead, BoolError> {
    let silent = names_a_silent_class(cyls, ring);
    if silent {
        let prec = jd.standard.prec;
        let ph = p.map(|v| nacre_exact::HpBounded::of_rat(v, prec));
        if let Said::Out = ring_box_says(jd, cyls, wc, &ph, ring) {
            return Ok(RingRead::At(RingSide::Outside));
        }
    }
    let unspelled = ring
        .iter()
        .any(|e| three_plane_name(e.node).is_some() && node_coords_rat(jd, e.node).is_none());
    // What a reading that could not say is named by: the reason a corner has no exact value —
    // the gate's undecidedness first, then a value past the rational vessel — and only a ring of
    // exact corners abstains for the point's own sake.
    let cannot = |own: Said| {
        RingRead::Cannot(if silent {
            Said::Silent
        } else if unspelled {
            Said::Unformed
        } else {
            own
        })
    };
    let mixed = ring_is_mixed(ring);
    if ring_below_floor(ring) {
        return Err(reject(RejectReason::DegenerateRing));
    }
    let Some(coeffs) = jd.world_rat(wc) else {
        return Ok(cannot(Said::Unformed));
    };
    let Some((chart, p2)) = Chart2dRat::of_normal(&[coeffs[0], coeffs[1], coeffs[2]])
        .and_then(|chart| chart.project(p).map(|p2| (chart, p2)))
    else {
        return Ok(cannot(Said::Unformed));
    };
    if mixed || unspelled {
        #[expect(
            clippy::disallowed_methods,
            reason = "the one coordinate reading of a ring: its walk"
        )]
        let inside = point_in_mixed_ring(jd, cyls, &coeffs, p, ring);
        return Ok(match inside {
            Some(true) => RingRead::At(RingSide::Inside),
            Some(false) => RingRead::At(RingSide::Outside),
            None => cannot(Said::Abstain),
        });
    }
    let nodes: Vec<NodeId> = ring.iter().map(|e| e.node).collect();
    let Some(ring2) = chart.ring(jd, &nodes) else {
        return Ok(RingRead::Cannot(Said::Unformed));
    };
    Ok(RingRead::At(nacre_geom::intersect::point_in_ring_2d_rat(
        p2, &ring2,
    )))
}

/// **Where the rational point `x` on class `q` is against the plane face `f`** — the one coordinate
/// reading of a face. Each bound answers by its kind — a ring by the one coordinate reading of a
/// ring ([`rational_point_in_ring`]), a circle by its radial side ([`point_in_disk`]) — and
/// [`material_of`] combines them. The 3-D coordinate ray ([`point_in_faces_rat`]) asks it of the
/// face its crossing lands on, and the coordinate probe supply ([`coord_probes`]) of every
/// candidate point, taking only [`Said::In`].
///
/// [`Said::In`] or [`Said::Out`] is the face's material. Otherwise the answer is what the first
/// bound that could not tell said — [`Said::Abstain`] for a point on a bound or a lateral loop
/// (loops bound a cylinder, never a plane), and a ring's own `Abstain`, `Silent` or `Unformed` as
/// it said it; what each costs is the reader's to decide. `Err` is the ring reading's, a producer
/// defect.
pub(crate) fn rational_point_in_face(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    q: usize,
    x: &[nacre_exact::Rat; 3],
    f: &CompFace,
) -> Result<Said, BoolError> {
    let mut why = Said::Abstain;
    let side = material_of(f, |b| {
        Ok(match b {
            BoundEdges::Ring(r) => match rational_point_in_ring(jd, cyls, q, x, r)? {
                Said::In => Some(RingSide::Inside),
                Said::Out => Some(RingSide::Outside),
                said => {
                    why = said;
                    None
                }
            },
            BoundEdges::Circle(def) => Some(point_in_disk(x, def)),
            BoundEdges::Lateral(_) => None,
        })
    })?;
    Ok(match decided(side) {
        Some(true) => Said::In,
        Some(false) => Said::Out,
        None => why,
    })
}

/// **Where the point named `n` is against the disk `def` bounds**, on a plane through both — the
/// caller has shown the point on the disk's plane.
///
/// **On a class the gate proved this cylinder beside, outside — exactly.** Every lateral face
/// of the cylinder lies strictly on one side of that class's plane, so its rims and the disks
/// they bound do too, and the point, on the plane, is off the disk whatever else names it. This
/// needs nothing of where the point came from, which is why every reader of a named point takes
/// it. **A pierce name of the disk's own cylinder is on the circle, by its name**: it lies on that
/// cylinder and on the disk's plane, and their meet is the circle. Otherwise the point's radial
/// side answers ([`Judge::radial_side`](nacre_judge::predicate::Judge::radial_side)) — exactly for a
/// three-plane meet of stated planes or a pierce point of another cylinder (one `a + b√c` sign), by
/// its proved box where a plane of its name has no world statement; `None` where neither can say.
pub(crate) fn named_point_in_disk(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    n: NodeId,
    def: &nacre_topo::CylinderDef,
) -> Option<RingSide> {
    let planes = name_planes(n);
    if cyls
        .iter()
        .find(|cy| cy.def == *def)
        .is_some_and(|cy| planes.iter().any(|&k| cy.beside(k).is_some()))
    {
        return Some(RingSide::Outside);
    }
    if let Some((_, cyl, _)) = pierce_name(n) {
        if cyls.get(cyl).is_some_and(|cy| cy.def == *def) {
            return Some(RingSide::OnBoundary);
        }
    }
    use nacre_judge::cylinder::CylPoint;
    let side = match n.kind() {
        NodeKind::ThreePlane(t) => jd.radial_side(CylPoint::Three(t), def),
        NodeKind::Pierce { cyl, .. } => {
            let at = pierce_meet(jd, cyl, &cyls.get(cyl)?.def, n)?;
            jd.radial_side(CylPoint::Pierce(&at), def)
        }
    }?;
    Some(match side {
        nacre_exact::Orient::Negative => RingSide::Inside,
        nacre_exact::Orient::Positive => RingSide::Outside,
        nacre_exact::Orient::Zero => RingSide::OnBoundary,
    })
}

/// **Where the point named `n` is against the lateral face `loops` bound on `def`** — the lateral
/// arm of [`named_point_in_face`]: `Outside` off the cylinder's surface, otherwise the loops'
/// parity at the point ([`loop_parity`]); `None` where the point cannot be stated on the chart.
fn named_point_on_lateral(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    n: NodeId,
    def: &nacre_topo::CylinderDef,
    loops: &[LateralLoop],
) -> Option<RingSide> {
    match named_point_in_disk(jd, cyls, n, def)? {
        RingSide::OnBoundary => {}
        RingSide::Inside | RingSide::Outside => return Some(RingSide::Outside),
    }
    let (section, meet, s) = point_on_cylinder(jd, cyls, n, def)?;
    loop_parity(jd, def, loops, &ChartPoint::realized(section, meet, s))
}

/// **A point of the cylinder `def` as the chart reads it** — a plane whose section it lies on, and a
/// line and a root on it ([`ChartPoint`]'s three). A pierce name of this cylinder is its own meet
/// ([`pierce_meet`]) on its name's section ([`section_of`]); any other point with rational
/// coordinates is where the plane touching the
/// cylinder along its ruling meets the plane across the axis at its height — a tangent meet,
/// whose one root is rational because the point lies on the cylinder. `None` where the point has
/// neither, or the arithmetic runs out.
fn point_on_cylinder(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    n: NodeId,
    def: &nacre_topo::CylinderDef,
) -> Option<(
    [nacre_exact::Rat; 4],
    nacre_exact::quad::MeetLine,
    nacre_exact::quad::QuadVal,
)> {
    use nacre_exact::Rat;
    if let Some((_, c, _)) = pierce_name(n)
        && cyls.get(c).is_some_and(|cy| cy.def == *def)
    {
        let (meet, s) = pierce_meet(jd, c, def, n)?.into_exact()?;
        return Some((section_of(jd, def, n)?, meet, s));
    }
    let p = node_coords_rat(jd, n).or_else(|| pierce_coords_rat(jd, cyls, n))?;
    let (o, m) = (def.origin(), def.dir());
    let mut w = [Rat::from_int(0); 3];
    for i in 0..3 {
        w[i] = p[i].checked_sub(o[i])?;
    }
    let mm = nacre_exact::dot3_rat(&m, &m)?;
    let t = nacre_exact::dot3_rat(&m, &w)?.checked_mul(Rat::new(mm.denom(), mm.numer())?)?;
    ruling_point_at(def, &p, t)
}

/// **The point of cylinder `def` on the ruling through `at`, at axis parameter `t`, as the chart
/// states it** — the plane across the axis at `t` ([`rim_plane`]), and the line where it meets the
/// plane touching the cylinder along that ruling (through `at`, its normal `at`'s offset square to
/// the axis) with that line's one root: a tangent meet, the root rational because `at` lies on the
/// cylinder. The one construction of a ruling's point at a height — a rational point of the
/// cylinder at its own height ([`point_on_cylinder`]), a ruling piece's middle
/// ([`ruling_meets_lateral`]). `None` where the arithmetic runs out or `at` is off the cylinder.
fn ruling_point_at(
    def: &nacre_topo::CylinderDef,
    at: &[nacre_exact::Rat; 3],
    t: nacre_exact::Rat,
) -> Option<(
    [nacre_exact::Rat; 4],
    nacre_exact::quad::MeetLine,
    nacre_exact::quad::QuadVal,
)> {
    use nacre_exact::quad::{CylinderMeet, QuadVal};
    let (o, m, r2) = (def.origin(), def.dir(), def.r2());
    let mut w = [nacre_exact::Rat::from_int(0); 3];
    for i in 0..3 {
        w[i] = at[i].checked_sub(o[i])?;
    }
    let touching = nacre_exact::plane_from_point_normal(nacre_exact::off_axis_rat(&w, &m)?, *at)?;
    let rim = rim_plane(def, t)?;
    match nacre_exact::quad::plane_plane_cylinder(&touching, &rim, &o, &m, r2)? {
        CylinderMeet::Tangent { line, s } => Some((rim, line, QuadVal::from_rat(s))),
        _ => None,
    }
}

/// **Where along the axis the point named `n` stands, `n` a point of the cylinder `def`** — its
/// axis parameter `(x − o)·m / (m·m)` ([`crate::planes::axis_param_of_plane`]'s scale), off the
/// point as [`point_on_cylinder`] states it. `None` where that statement is missing or the
/// arithmetic runs out.
pub(crate) fn axis_param_on_cylinder(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    n: NodeId,
    def: &nacre_topo::CylinderDef,
) -> Option<nacre_exact::quad::QuadVal> {
    use nacre_exact::quad::QuadVal;
    use nacre_exact::{Rat, dot3_rat};
    let (_, meet, s) = point_on_cylinder(jd, cyls, n, def)?;
    let (o, m) = (def.origin(), def.dir());
    let base = meet.base();
    let mut rel = [Rat::from_int(0); 3];
    for k in 0..3 {
        rel[k] = base[k].checked_sub(o[k])?;
    }
    let mm = dot3_rat(&m, &m)?;
    let inv = Rat::new(mm.denom(), mm.numer())?;
    QuadVal::from_rat(dot3_rat(&rel, &m)?.checked_mul(inv)?)
        .checked_add(&s.checked_mul_rat(dot3_rat(&meet.dir(), &m)?.checked_mul(inv)?)?)
}

/// [`lateral_face_crossings`] for a probe ray named by three plane classes: it states the ray's
/// two planes and the "behind" cut plane from the class table and hands them over.
///
/// `Err` is the abandon-this-ray answer, and says why: [`Said::Silent`] for a ray on a class the
/// gate passed silent, which has no statement to count with, [`Said::Abstain`] for the rest —
/// a graze, a `Wide` name, arithmetic that cannot answer.
fn curved_count(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    a: usize,
    b: usize,
    c: usize,
    def: &nacre_topo::CylinderDef,
    loops: &[LateralLoop],
) -> Result<usize, Said> {
    // **A ray on a plane the gate proved the whole cylinder beside crosses none of it.** The ray
    // lies in both `a` and `b`; if the gate recorded this cylinder beside either
    // ([`crate::planes::WorkingCyl::beside`] — by its boxes or by the axis's distance), the count is
    // zero. A class with no world statement reaches here only that way: nothing below can state
    // it. The record and not a second asking of the boxes: those exist only when the boolean has a
    // nameless class, so a shortcut on them would answer for a named ray depending on an unrelated
    // class, and would miss the axis-distance proof.
    if let Some(cy) = cyls.iter().find(|cy| cy.def == *def)
        && (cy.beside(a).is_some() || cy.beside(b).is_some())
    {
        return Ok(0);
    }
    // A class with no rational description and no such proof: this ray cannot be counted, and the
    // caller casts the next one.
    let Some(((ca, cb), cc)) = jd.world_rat(a).zip(jd.world_rat(b)).zip(jd.world_rat(c)) else {
        return Err(if crate::planes::silent_among(cyls, &[a, b, c]) {
            Said::Silent
        } else {
            Said::Abstain
        });
    };
    // The cut plane through the ray's origin, its normal the line's direction `stored_line_dir` —
    // the direction `order_along` orders the plane faces of this same ray by, so its negative side
    // is the half their `fwd == 1` counts, behind the query. A parity is one half's: the cross of
    // the canonical `world_rat` normals is not that direction (`order_pinned`'s doc), and counted
    // by it, 334 of the suite's 627 rays counted the lateral faces on the other half.
    let Some(half) = (|| {
        let d = stored_line_dir(jd, a, b)?;
        let at = nacre_exact::three_planes_rat([ca, cb, cc])?;
        let d0 = nacre_exact::Rat::from_int(0).checked_sub(nacre_exact::dot3_rat(&d, &at)?)?;
        Some([d[0], d[1], d[2], d0])
    })() else {
        return Err(Said::Abstain);
    };
    match lateral_face_crossings(jd, [&ca, &cb], def, loops, &half) {
        Some(CurvedHit::Counted(k)) => Ok(k),
        Some(CurvedHit::Graze) | None => Err(Said::Abstain),
    }
}

/// A rim's plane restated with the **axis** as its normal — `[m, −m·(o + t·m)]`, so
/// [`nacre_exact::quad::plane_side`] at a point of the cylinder is the sign of `z − t` along
/// the axis. The loops road builds it for every ⊥ class it meets.
fn rim_plane(def: &nacre_topo::CylinderDef, t: nacre_exact::Rat) -> Option<[nacre_exact::Rat; 4]> {
    let (o, m) = (def.origin(), def.dir());
    let mut d0 = nacre_exact::Rat::from_int(0);
    for k in 0..3 {
        let at = o[k].checked_add(t.checked_mul(m[k])?)?;
        d0 = d0.checked_sub(m[k].checked_mul(at)?)?;
    }
    Some([m[0], m[1], m[2], d0])
}

/// **A point of a lateral's chart, as [`loop_parity`] asks it** — the plane whose section the
/// point lies on (one not along the axis), and the point itself as a line and a root on it
/// ([`nacre_exact::quad::plane_plane_cylinder`]'s `(line, s)`), which is read only for its
/// **generator** and realized the first time a question needs it.
///
/// **Why the generator is lazy.** Every height question about the point is the order of its section
/// against a curve's ([`ChartPoint::order`]), and two sections that neither cross nor touch keep one
/// order on every generator, so it needs no point at all — and realizing a point is checked `i128`
/// arithmetic that a small model with long decimals overflows while the order, exact in `BigInt`,
/// does not.
pub(crate) struct ChartPoint<'a> {
    section: [nacre_exact::Rat; 4],
    at: core::cell::OnceCell<Option<(nacre_exact::quad::MeetLine, nacre_exact::quad::QuadVal)>>,
    realize:
        Option<&'a dyn Fn() -> Option<(nacre_exact::quad::MeetLine, nacre_exact::quad::QuadVal)>>,
}

impl<'a> ChartPoint<'a> {
    /// A point already realized, on the plane `section`.
    pub(crate) fn realized(
        section: [nacre_exact::Rat; 4],
        line: nacre_exact::quad::MeetLine,
        s: nacre_exact::quad::QuadVal,
    ) -> Self {
        Self {
            section,
            at: core::cell::OnceCell::from(Some((line, s))),
            realize: None,
        }
    }

    /// A point on the plane `section` that `realize` states when a question needs it.
    pub(crate) fn lazy(
        section: [nacre_exact::Rat; 4],
        realize: &'a dyn Fn() -> Option<(nacre_exact::quad::MeetLine, nacre_exact::quad::QuadVal)>,
    ) -> Self {
        Self {
            section,
            at: core::cell::OnceCell::new(),
            realize: Some(realize),
        }
    }

    /// Whether a question needed the point and it could not be stated — the width of the
    /// arithmetic, not the geometry.
    pub(crate) fn unrealizable(&self) -> bool {
        matches!(self.at.get(), Some(None))
    }

    /// The point, realized once; `None` where it cannot be stated.
    pub(crate) fn generator(
        &self,
    ) -> Option<&(nacre_exact::quad::MeetLine, nacre_exact::quad::QuadVal)> {
        self.at
            .get_or_init(|| self.realize.and_then(|f| f()))
            .as_ref()
    }

    /// **Where the point stands to the section of `curve` on its own generator** — `Less` below it,
    /// `Equal` on it, `Greater` above: the one height order of two sections
    /// ([`nacre_exact::quad::section_height_order`]). Asked with the point's generator where it is
    /// realized, and with none only where the two sections are apart or one plane — asked with none,
    /// two sections that touch read as strictly ordered, and a point at the touch is on the curve.
    /// `None` for a curve along the axis or a point that cannot be realized when it is needed.
    pub(crate) fn order(
        &self,
        curve: &[nacre_exact::Rat; 4],
        def: &nacre_topo::CylinderDef,
    ) -> Option<core::cmp::Ordering> {
        use nacre_exact::quad::{
            SectionMeet, SectionOrder, Toward, section_height_order, section_meet,
        };
        // A point that failed to realize is asked as an unrealized one: the generator is needed
        // exactly where the sections meet, and there the failure answers `None` again.
        let at = match self.at.get() {
            Some(Some(at)) => Some(at),
            Some(None) | None => match section_meet(&self.section, curve, def)? {
                SectionMeet::Apart | SectionMeet::Same => None,
                SectionMeet::Touch | SectionMeet::Cross => Some(self.generator()?),
            },
        };
        match section_height_order(
            &self.section,
            curve,
            def,
            at.map(|(l, s)| (l, s)),
            Toward::At,
        )? {
            SectionOrder::Ordered(o) => Some(o),
            SectionOrder::Crosses => None,
        }
    }
}

/// **Is the cylinder point `x` on the lateral face these loops bound?** — the parity of the
/// ray up the axis from `x` against the boundary loops, on the chart `(θ, z)`.
///
/// The rule is the planar rings' half-open rule read on this chart. A whole rim is crossed iff it
/// is above `x` on `x`'s generator. A ring's **arc** (a CCW span in θ on a section) is crossed iff
/// it is above `x` and `θ_x` is in its span — with a span end exactly at `θ_x` counted by the end
/// the arc *leaves upward* (`+θ`): `lo` counts, `hi` does not
/// ([`nacre_geom::intersect::ray_step_crossing`]`(Zero, ±, ±)`), and the ruling at that corner
/// runs along the ray and never counts. A **ruling** piece is crossed by nothing; `x` on it is
/// the boundary — asked first whether `x` is on the ruling's line at all, so its ends' heights are
/// read only for a point on it. Every comparison is one the arrangement already owns: a height by
/// the one order of two sections ([`ChartPoint::order`] — a rim's or an arc's plane, a ruling end's
/// section [`section_of`]), `θ` by [`arc_span`], a ruling by its own carrier
/// (`plane_side(plane) == 0 ∧ ruling_side_signed(plane) == side`, against the plane its side was
/// measured against — the predicate `crossing_on_ruling` names stations with). An arc below `x`
/// needs no `θ`, and a rim apart from `x`'s section needs no point at all.
///
/// `OnBoundary` = `x` on a rim, an arc or a ruling of the face. `None` = a zero-span arc inside
/// `arc_span`, a ruling `x` lies on whose end no section places, a plane carrier, a curve with no
/// world statement, checked arithmetic running out, or a point that could not be realized where a
/// question needed it.
pub(crate) fn loop_parity(
    jd: &Judge<'_, WorkingPlane>,
    def: &nacre_topo::CylinderDef,
    loops: &[LateralLoop],
    x: &ChartPoint<'_>,
) -> Option<RingSide> {
    use core::cmp::Ordering::{Equal, Greater, Less};
    use nacre_exact::Orient;
    use nacre_exact::quad::plane_side;
    // Where `x` stands to the curve on plane class `c`: `Less` below it — the ray up the axis
    // crosses it — `Equal` on it.
    let against = |c: usize| -> Option<core::cmp::Ordering> { x.order(&jd.world_rat(c)?, def) };
    let mut crossings = 0usize;
    for lp in loops {
        match lp {
            LateralLoop::Rim(c) => match against(*c)? {
                Less => crossings += 1,
                Greater => {}
                Equal => return Some(RingSide::OnBoundary),
            },
            LateralLoop::Ring(edges) => {
                for e in edges {
                    match &e.carrier {
                        Carrier::Arc(arc) => {
                            let side = against(arc.plane)?;
                            if side == Greater {
                                continue; // the arc is below the point
                            }
                            let (lo_nd, hi_nd) = if arc.ccw {
                                (e.node, e.to)
                            } else {
                                (e.to, e.node)
                            };
                            let e_lo = pierce_meet(jd, arc.cyl, &arc.def, lo_nd)?.into_exact()?;
                            let e_hi = pierce_meet(jd, arc.cyl, &arc.def, hi_nd)?.into_exact()?;
                            let ends = if lo_nd == hi_nd {
                                ArcEnds::Closed(&e_lo)
                            } else {
                                ArcEnds::Open(&e_lo, &e_hi)
                            };
                            let Some(span) = arc_span(&arc.def, ends, x.generator()?) else {
                                // A zero-span arc (two ends at one place) or arithmetic out.
                                return None;
                            };
                            if side == Equal {
                                // At the arc's own height: on the arc iff within its closed span.
                                if span == ArcSpan::Outside {
                                    continue;
                                }
                                return Some(RingSide::OnBoundary);
                            }
                            // Half-open `[lo, hi)`: a closed arc's node is its `lo`, counted once.
                            if matches!(span, ArcSpan::Inside | ArcSpan::AtLo | ArcSpan::AtBothEnds)
                            {
                                crossings += 1;
                            }
                        }
                        Carrier::Ruling(rl) => {
                            // The plane the ruling's `side` was measured against, carried — not
                            // the corner name's ∥ class, which can be another plane through the
                            // same line — and the signed side, which answers `0` for a tangent
                            // one; arithmetic out abstains like everywhere here. Off its line,
                            // `x` is nowhere on the piece, whatever its heights.
                            let w = jd.world_rat(rl.plane)?;
                            let (meet, s) = x.generator()?;
                            if plane_side(&w, meet, s) != Orient::Zero
                                || ruling_side_signed(&w, def, (meet, s))? != rl.side
                            {
                                continue;
                            }
                            // Between the piece's two ends on its generator, ends included: on
                            // it. Each end stands on its section ([`section_of`]), so `x` is
                            // between them where it is on neither end's far side — at or above
                            // one and at or below the other.
                            let end = |n: NodeId| x.order(&section_of(jd, def, n)?, def);
                            let (s0, s1) = (end(e.node)?, end(e.to)?);
                            if (s0 != Less && s1 != Greater) || (s1 != Less && s0 != Greater) {
                                return Some(RingSide::OnBoundary);
                            }
                        }
                        Carrier::Plane { .. } => {
                            return None;
                        }
                    }
                }
            }
        }
    }
    Some(if crossings % 2 == 1 {
        RingSide::Inside
    } else {
        RingSide::Outside
    })
}

/// **Where the line `line[0] ∩ line[1]` crosses one lateral face, and how many of those lie on
/// the half the caller is counting.**
///
/// **One copy, two roads.** The named-point probe and the coordinate-point road both state
/// their ray as *two rational planes*, so both ask this. Writing the arms twice is how the two
/// would come to disagree about a graze. A `half` is a rational plane through the ray's origin,
/// and a crossing counts exactly when it is on that plane's **negative** side — so each road
/// states its own half and nothing here has a front or a back: the named road's normal is the
/// line's direction [`stored_line_dir`], the one [`order_along`] orders the ray's plane faces by
/// (so it counts **behind** the query, as their `fwd == 1` does), the coordinate road's is `−dir`
/// (**ahead** of the origin). Only the half reads a sense — the roots are points, so which way
/// the meet line of `line` runs does not change a count.
///
/// Each root asks the face by [`loop_parity`] **before** the half — a root off the face is not
/// a crossing whichever side it is on, and a root on the face at the ray's own origin is the
/// query on the other component's surface (`Graze`). Read as loops, not as a band's two rims
/// taken for an axial span (the crossing between them iff on opposite sides of the two rim
/// planes): the two say the same thing on a band — measured identical on 2,180 lattice rays,
/// every root and every graze — and the loops also read a panel, a chain rim or a hole, where the
/// span has nothing to say.
///
/// `None` is a crossing pair whose roots `Rat` cannot carry — an honest decline, never a guess.
pub(crate) fn lateral_face_crossings(
    jd: &Judge<'_, WorkingPlane>,
    line: [&[nacre_exact::Rat; 4]; 2],
    def: &nacre_topo::CylinderDef,
    loops: &[LateralLoop],
    half: &[nacre_exact::Rat; 4],
) -> Option<CurvedHit> {
    use nacre_exact::Orient;
    use nacre_exact::quad::{CylinderMeet, LineShape, QuadVal};
    // A shape that carries no value is answered past `Rat`'s width; a crossing pair needs its roots.
    let meet = match nacre_exact::quad::line_meet_exact(line[0], line[1], def) {
        Ok(meet) => meet,
        Err(LineShape::AxisParallelMiss | LineShape::Miss) => return Some(CurvedHit::Counted(0)),
        Err(
            LineShape::Tangent
            | LineShape::OnRuling
            | LineShape::CoincidentPlanes
            | LineShape::ParallelPlanes,
        ) => return Some(CurvedHit::Graze),
        Err(LineShape::Pair) => return None,
    };
    let (meet, roots): (_, [QuadVal; 2]) = match meet {
        CylinderMeet::Pair { line, s } => (line, s),
        CylinderMeet::Tangent { .. } | CylinderMeet::OnRuling(_) => {
            return Some(CurvedHit::Graze);
        }
        CylinderMeet::AxisParallelMiss(_) | CylinderMeet::Miss(_) => {
            return Some(CurvedHit::Counted(0));
        }
        CylinderMeet::CoincidentPlanes | CylinderMeet::ParallelPlanes => {
            return Some(CurvedHit::Graze);
        }
    };
    // A meet with roots is no line along the axis, so one of its two planes is not along it either.
    let Some(section) = crate::planes::section_plane([*line[0], *line[1]], def) else {
        return Some(CurvedHit::Graze);
    };
    let mut count = 0usize;
    for s in &roots {
        match loop_parity(
            jd,
            def,
            loops,
            &ChartPoint::realized(section, meet.clone(), *s),
        ) {
            // On the boundary, a zero-span arc, an unreadable loop, arithmetic out: this ray
            // cannot count this face — the banded arm's `Graze` on a rim, generalized.
            None | Some(RingSide::OnBoundary) => return Some(CurvedHit::Graze),
            Some(RingSide::Outside) => continue,
            Some(RingSide::Inside) => match nacre_exact::quad::plane_side(half, &meet, s) {
                Orient::Zero => return Some(CurvedHit::Graze),
                Orient::Negative => count += 1,
                Orient::Positive => {}
            },
        }
    }
    Some(CurvedHit::Counted(count))
}

/// **Does the open segment of the ruling `sr` records on `def` between the points `ends` meet the
/// interior of the lateral face `loops` bounds?** — the self-touch question for an edge two plane
/// faces of one solid share along that solid's own lateral.
///
/// Along a ruling only the face's arcs and rims can change whether a point is on the face (a
/// ruling of the face at that angle makes the whole run its boundary), so the segment is cut at
/// their axis parameters and one point per piece — at the piece's middle height — is asked by
/// [`loop_parity`]. A piece inside answers for the edge; a piece on the boundary abstains, and
/// so does the edge unless another piece is inside.
///
/// The line is the gate's record's own ([`crate::planes::SharedRuling::at`]): neither wall's
/// coefficients are read for it, so a wall with no world statement asks as a named one does. The
/// piece's point is where the plane touching the cylinder along the line meets that height's rim
/// plane — a tangent meet, its one root rational because the record's point lies on the cylinder.
///
/// **What a `true` stands on** is that one point: it lies on the edge and strictly inside the
/// face, which is the proposition whole. So the ends' heights must be exact — they are read
/// where a plane of each end's name crosses **this ruling**, not the axis (a plane naming the end
/// may be slanted, and where it meets the axis says nothing of the end; ☐ no input names one so —
/// over the suite's 7,380 ends, two per call, the two readings agree, and the census's two and the
/// ignored sweep's ten as well) — while the cut heights,
/// the face's rims and arcs read off their planes where they cross this ruling, only
/// decide which points are asked:
/// wrong there, a touch can be missed, never invented. ☐ No input yet where the cut changes the
/// answer — an arc of the face crossing the edge's line meets the two walls there too, and the
/// arrangement makes that point a vertex, so the edge already ends at it; asking a piece at a time
/// keeps the question «does the open segment meet the interior» rather than leaning on that.
///
/// `None` is a point on the face's boundary, an end with no named plane across the ruling, a loop
/// the road cannot read, or arithmetic out — the guard calling this abstains then, it does not
/// refuse.
pub(crate) fn ruling_meets_lateral(
    jd: &Judge<'_, WorkingPlane>,
    def: &nacre_topo::CylinderDef,
    loops: &[LateralLoop],
    sr: &crate::planes::SharedRuling,
    ends: [NodeId; 2],
) -> Option<bool> {
    use nacre_exact::{Rat, dot3_rat};
    let (o, m) = (def.origin(), def.dir());
    let base = sr.at;
    // The ruling's point, as an axis parameter: `m·(base − o) / m·m`.
    let mm = dot3_rat(&m, &m)?;
    let mut d = [Rat::from_int(0); 3];
    for k in 0..3 {
        d[k] = base[k].checked_sub(o[k])?;
    }
    let at_base = dot3_rat(&m, &d)?.checked_mul(Rat::new(mm.denom(), mm.numer())?)?;
    // Where a plane crosses this ruling — a rim's, an arc's (a circle's and a section's alike), or
    // one an end is named by.
    let on_ruling = |c: usize| -> Option<Rat> {
        let t = nacre_exact::axis_param_of_plane(&jd.world_rat(c)?, &base, &m)?;
        at_base.checked_add(t)
    };
    // An end's height: a plane of its name across the ruling meets it at the end.
    let z_of = |n: NodeId| -> Option<Rat> {
        let planes: Vec<usize> = match (three_plane_name(n), pierce_name(n)) {
            (Some(t), _) => t.to_vec(),
            (None, Some((p, _, _))) => p.to_vec(),
            (None, None) => return None,
        };
        planes.into_iter().find_map(on_ruling)
    };
    let (a, b) = (z_of(ends[0])?, z_of(ends[1])?);
    let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
    let mut ts = vec![lo, hi];
    for lp in loops {
        match lp {
            LateralLoop::Rim(c) => ts.push(on_ruling(*c)?),
            LateralLoop::Ring(edges) => {
                for e in edges {
                    if let Carrier::Arc(arc) = &e.carrier {
                        ts.push(on_ruling(arc.plane)?);
                    }
                }
            }
        }
    }
    ts.retain(|t| *t >= lo && *t <= hi);
    ts.sort();
    ts.dedup();
    let half = Rat::new(1, 2)?;
    let mut abstained = false;
    for piece in ts.windows(2) {
        let mid = piece[0].checked_add(piece[1])?.checked_mul(half)?;
        let (rim, line, s) = ruling_point_at(def, &base, mid)?;
        match loop_parity(jd, def, loops, &ChartPoint::realized(rim, line, s)) {
            Some(RingSide::Inside) => return Some(true),
            Some(RingSide::Outside) => {}
            Some(RingSide::OnBoundary) | None => abstained = true,
        }
    }
    (!abstained).then_some(false)
}

/// **How an edge meets a lateral face** — [`segment_meets_lateral`]'s answer.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum EdgeOnLateral {
    /// The open segment does not meet the face's closed region.
    Clear,
    /// The segment runs along a ruling the gate recorded, and a piece of it is inside the face.
    AlongRuling,
    /// The segment's line meets the face at these points, strictly between the edge's ends: the
    /// roots of the line on the cylinder, named on the edge's two planes, each with where it lies —
    /// inside the face or on its boundary. Never empty.
    AtRoots(Vec<(NodeId, RingSide)>),
}

/// **Does the open segment `(u, v)` of the line `p ∩ w` meet the closed region of the lateral face
/// `loops` bound on cylinder `cyl`?** — the self-touch question for a straight edge and a lateral
/// face of one solid the edge does not bound, `p` and `w` the edge's two plane faces.
///
/// One question, read by how the line meets the cylinder. A line the gate recorded on the cylinder
/// (a [`crate::planes::SharedRuling`] of the two planes) runs along a ruling and is asked piece by
/// piece ([`ruling_meets_lateral`]). Any other line meets the surface at its roots — two, or one
/// for a tangent line — and a root counts when it lies strictly between the edge's ends (an end on
/// the face is the vertex's question, [`named_point_in_face`]) and on the face or its boundary
/// ([`loop_parity`]); the roots that count are the answer, so the caller can say which of them are
/// another question's. A line that misses the cylinder meets nothing.
///
/// `None` is what cannot be read and found no root that counts: a line on the surface the gate did
/// not record, a pair without a world statement or past `Rat`, an end the line does not pin
/// ([`end_on_line`]), a root that cannot be ordered against the ends or placed by the loops — a
/// root that cannot be read leaves the other one asked.
pub(crate) fn segment_meets_lateral(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    cyl: usize,
    loops: &[LateralLoop],
    [p, w]: [usize; 2],
    [u, v]: [NodeId; 2],
) -> Option<EdgeOnLateral> {
    use nacre_judge::cylinder::LineMeet;
    let cy = cyls.get(cyl)?;
    if let Some(sr) = cy.shared_of(p, w) {
        return ruling_meets_lateral(jd, &cy.def, loops, sr, [u, v]).map(|meets| {
            if meets {
                EdgeOnLateral::AlongRuling
            } else {
                EdgeOnLateral::Clear
            }
        });
    }
    let roots = match jd.line_meet(p, w, &cy.def, false) {
        LineMeet::Pair(_) => vec![QuadRoot::Lo, QuadRoot::Hi],
        LineMeet::Tangent(..) => vec![QuadRoot::Double],
        LineMeet::Miss | LineMeet::AxisParallelMiss => return Some(EdgeOnLateral::Clear),
        LineMeet::CoincidentPlanes
        | LineMeet::ParallelPlanes
        | LineMeet::OnRuling(_)
        | LineMeet::Undecided
        | LineMeet::Wide
        | LineMeet::Overflow => return None,
    };
    let (hu, hv) = (end_on_line(jd, p, w, u)?, end_on_line(jd, p, w, v)?);
    let mut abstained = false;
    let mut on_face = Vec::new();
    for root in roots {
        let at = NodeId::pierce(p, w, cyl, root);
        let here = PointOn::Pierce(at);
        let (Some(a), Some(b)) = (
            order_on(jd, cyls, p, w, hu, here),
            order_on(jd, cyls, p, w, here, hv),
        ) else {
            abstained = true;
            continue;
        };
        // Strictly between the ends: the same nonzero order on both sides.
        if a == 0 || a != b {
            continue;
        }
        let Some((section, meet, s)) = point_on_cylinder(jd, cyls, at, &cy.def) else {
            abstained = true;
            continue;
        };
        match loop_parity(jd, &cy.def, loops, &ChartPoint::realized(section, meet, s)) {
            Some(side @ (RingSide::Inside | RingSide::OnBoundary)) => on_face.push((at, side)),
            Some(RingSide::Outside) => {}
            None => abstained = true,
        }
    }
    if !on_face.is_empty() {
        Some(EdgeOnLateral::AtRoots(on_face))
    } else {
        (!abstained).then_some(EdgeOnLateral::Clear)
    }
}

/// A component as its faces, each boundary already carrying its edges' walls.
pub(crate) type ComponentFaces = Vec<CompFace>;

/// **Where the point named `n` is against the face `f`** — inside it, outside it, or on its
/// boundary; `None` where a bound could not tell. On a plane face `n` lies on the face's class and
/// its name need not carry it. The self-touch point arm asks every vertex here, whatever kind its
/// name is, of plane and lateral faces alike, and [`point_in_component`] its probe triples (plane
/// faces only — it counts a lateral by its own arm, `curved_count`).
///
/// **A lateral face** — the point is on it when it lies on the cylinder's surface
/// ([`named_point_in_disk`]'s radius reading says `OnBoundary`) and inside or on the boundary of
/// the face's loops ([`loop_parity`]), the point stated on the chart as
/// [`point_on_cylinder`] states it. Off the surface is `Outside`; a point the reading cannot state
/// is `None`.
///
/// **On a plane face, one reading by what the point carries, whatever kind its name is.**
/// - **A circle** — [`named_point_in_disk`].
/// - **A ring** — the point's rational coordinates, where it has them (a three-plane meet, or a
///   pierce name's rational root — [`pierce_coords_rat`]), by the one coordinate reading of a ring
///   ([`rational_ring_side`]), up to its boundary. Where there are none or that reading cannot say,
///   the ring — a polygon, a mixed ring, a lens — is asked by a ray cast from the name
///   ([`every_ray`] — along `q`'s meet with each plane of the name, so on classes with no rational
///   description too), its refusal read as [`ray_refusal`] reads it: a ray whose origin lies on
///   the ring is a point on the boundary, rays that could not be cast, walked or valued leave it
///   unknown.
///
/// **A name holding a class the gate passed silent** has no rational coordinates, so where a ring
/// bound says nothing it is asked the one question its interval answers — whether it stands
/// outside the ring's box ([`silent_name_by_box`], the rule the 2-D witnesses read).
pub(crate) fn named_point_in_face(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    n: NodeId,
    f: &CompFace,
) -> Result<RingRead, BoolError> {
    // What keeps a point with no reading of its own from being placed — the gate's silence where
    // its name holds a class the gate passed silent, else a value past the rational vessel.
    let unstated = || RingRead::Cannot(Said::undecided(cyls, &name_planes(n)));
    // The face's surface picks the reading, not the shape of its bound: a plane face can carry a
    // rim placeholder (`BoundEdges::Lateral` with no loops), which the loops would read as a
    // confident «outside».
    let q = match &f.surf {
        CompSurf::Plane(q) => *q,
        CompSurf::Cylinder(def) => {
            let BoundEdges::Lateral(loops) = &f.outer else {
                return Ok(RingRead::Cannot(Said::Abstain));
            };
            return Ok(
                named_point_on_lateral(jd, cyls, n, def, loops).map_or_else(unstated, RingRead::At)
            );
        }
    };
    let silent = crate::planes::silent_among(cyls, &name_planes(n));
    // A ring by the point's rational coordinates, then by its rays, then — for a name holding a
    // silent class — by the ring's box; what none could say is named by the strongest cause.
    let ring_read = |r: &[RingEdge]| -> Result<RingRead, BoolError> {
        let mut why = WitnessTally::default();
        if let Some(x) = node_coords_rat(jd, n).or_else(|| pierce_coords_rat(jd, cyls, n)) {
            match rational_ring_side(jd, cyls, q, &x, r)? {
                RingRead::At(side) => return Ok(RingRead::At(side)),
                RingRead::Cannot(said) => why.note(&said),
            }
        }
        let by_ray = match every_ray(jd, cyls, q, n, r) {
            Ok(rays) => match rays.first() {
                Some(&inside) => RingRead::At(if inside {
                    RingSide::Inside
                } else {
                    RingSide::Outside
                }),
                None => RingRead::Cannot(Said::Abstain),
            },
            Err(e) => ray_refusal(e)?.read(),
        };
        match by_ray {
            RingRead::At(side) => return Ok(RingRead::At(side)),
            RingRead::Cannot(said) => why.note(&said),
        }
        if silent {
            match silent_name_by_box(jd, cyls, q, n, r) {
                Said::Out => return Ok(RingRead::At(RingSide::Outside)),
                said => why.note(&said),
            }
        }
        Ok(RingRead::Cannot(why.strongest().unwrap_or(Said::Abstain)))
    };
    let mut why = Said::Abstain;
    let side = material_of(f, |b| {
        let read = match b {
            BoundEdges::Ring(r) => ring_read(r)?,
            BoundEdges::Circle(def) => {
                named_point_in_disk(jd, cyls, n, def).map_or_else(unstated, RingRead::At)
            }
            // Loops on a plane face are the rim placeholder; they say nothing about the plane.
            BoundEdges::Lateral(_) => RingRead::Cannot(Said::Abstain),
        };
        Ok(match read {
            RingRead::At(side) => Some(side),
            RingRead::Cannot(said) => {
                why = said;
                None
            }
        })
    })?;
    Ok(side.map_or(RingRead::Cannot(why), RingRead::At))
}

pub(crate) fn point_in_component(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    query: [usize; 3],
    faces: &[CompFace],
) -> Result<Said, BoolError> {
    let mut vplanes = query.to_vec();
    vplanes.sort_unstable();
    vplanes.dedup();
    // One ray attempt along `L = a ∩ b`, located by the query point `{a,b,c}`. `In`/`Out` decide;
    // anything else is why the line was given up, and the caller tries the next plane pair.
    let attempt = |a: usize, b: usize, c: usize| -> Result<Said, BoolError> {
        let mut count = 0usize;
        for f in faces {
            // A cylindrical face is counted by its own arm — the crossings are roots of a
            // quadratic, not three-plane points, and "inside the face" is an axial span when
            // the face states one, a bare miss-oracle when it does not.
            if let CompSurf::Cylinder(def) = &f.surf {
                // A circle or polygon outer on a cylinder face has no producer; refusing
                // to guess costs the caller another node, never a wrong answer.
                let BoundEdges::Lateral(loops) = &f.outer else {
                    return Ok(Said::Abstain);
                };
                match curved_count(jd, cyls, a, b, c, def, loops) {
                    Ok(k) => {
                        count += k;
                        continue;
                    }
                    Err(said) => return Ok(said),
                }
            }
            let CompSurf::Plane(q) = &f.surf else {
                return Ok(Said::Abstain);
            };
            let q = *q;
            // Inside `q`'s material at the point `x`: inside the outer bound, outside every hole —
            // or why the face's reading could not say, as one witness says it (on the face's
            // boundary is no answer here: a non-generic probe is abandoned).
            let material = |x: [usize; 3]| {
                named_point_in_face(jd, cyls, NodeId::three_planes(Canon3::three(x)), f).map(|r| {
                    match r.said() {
                        Said::In => Ok(true),
                        Said::Out => Ok(false),
                        why => Err(why),
                    }
                })
            };
            if jd.plane_pair_dir_sign(a, b, q) == 0 {
                // `L` is parallel to `q` — and possibly **in** it, which is not the same thing.
                // A coplanar ray never passes from one side of this face to the other, so zero
                // crossings is the right count. What a bare `continue` would also swallow is the
                // *query*: if it lies on this face, "is the query inside the component" has no
                // answer at all, and skipping the face would answer it anyway. That is the same
                // proposition the `fwd == 0` arm below abandons for a transversal plane — one rule,
                // both spellings.
                //
                // A query on the face's material is a body standing on another's face: a
                // corner on it, or an edge resting along it
                // (`two_bodies_touching_at_a_corner_or_an_edge_build_in_either_order`). Such a
                // query's name need not carry `q` — it is the other body's corner — so `material`
                // reads it with a name that misses `q`, and the ray orders it by a plane of that
                // name that cuts the line (`pin_on_line`).
                let mut vq = [query[0], query[1], query[2]];
                vq.sort_unstable();
                #[expect(
                    clippy::disallowed_methods,
                    reason = "a point question: does the query lie on the face's plane `q`"
                )]
                let on_plane =
                    side_of(jd, &[], NodeId::three_planes(Canon3::three(vq)), q) == Some(0);
                if on_plane {
                    match material(vq)? {
                        Ok(false) => {}
                        Ok(true) => return Ok(Said::Abstain),
                        Err(why) => return Ok(why),
                    }
                }
                continue;
            }
            let mut x = [a, b, q];
            x.sort_unstable();
            let in_g = match material(x)? {
                Ok(in_g) => in_g,
                Err(why) => return Ok(why),
            };
            let fwd = order_along(jd, a, b, c, q);
            if fwd == 0 {
                // The crossing is the ray origin itself (query on plane `q`). Inside `q`'s
                // material ⇒ query on the component's surface ⇒ undecidable → abandon.
                if in_g {
                    return Ok(Said::Abstain);
                }
                continue;
            }
            // The half behind the query, the one `curved_count` counts the lateral faces on: a
            // parity is one half's, so every face of the ray counts the same half.
            if fwd == 1 && in_g {
                count += 1;
            }
        }
        Ok(if count % 2 == 1 { Said::In } else { Said::Out })
    };

    // Every plane pair of this query blocked: the node says the strongest cause any pair was stopped
    // by ([`WitnessTally`]) — the name the caller's list runs out by.
    let mut why = WitnessTally::default();
    for i in 0..vplanes.len() {
        for j in (i + 1)..vplanes.len() {
            let (a, b) = (vplanes[i], vplanes[j]);
            // Locator `c`: a plane of the query off the line `a ∩ b`, so `{a,b,c}` is the query.
            let Some(c) = pin_on_line(jd, a, b, &vplanes) else {
                continue;
            };
            match attempt(a, b, c)? {
                decided @ (Said::In | Said::Out) => return Ok(decided),
                blocked => why.note(&blocked),
            }
        }
    }
    Ok(why.strongest().unwrap_or(Said::Abstain))
}
