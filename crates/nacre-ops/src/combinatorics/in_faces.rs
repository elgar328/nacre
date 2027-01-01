use super::*;
use crate::planes::{AxisParam, WorldNum};
use nacre_exact::Num;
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
/// the ray misses. What loads the lateral road ([`lateral_face_crossings`]) is the **named** road's
/// probes — the crossing census's corner Commons, whose vertex rays cross the other half's panel —
/// and the lattice oracle on the through-boss.
///
/// [`Said::In`] or [`Said::Out`] decide; [`Said::Abstain`] is a ray that grazed, and
/// [`Said::Silent`] one stopped by a class the gate passed silent — a face on such a class it could
/// not show it misses, or a crossing that neither the box nor the walk of a ring that class names
/// could place; [`Said::Unformed`] one that needed a value past `Rat` — the ray's own planes, a
/// crossing, a face's reading. In each the caller has other directions to try, and names the
/// list it runs out by ([`WitnessTally`]).
pub(crate) fn point_in_faces_rat<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    p: &[N; 3],
    dir: &[N; 3],
    faces: &[CompFace<N>],
) -> Result<Said, BoolError> {
    if dir.iter().all(|c| c.is_nought()) {
        return Err(reject(RejectReason::DegenerateWitness));
    }
    // The half this road counts is **ahead** of the origin, so its cut plane's negative side is
    // `dir·(x − p) > 0` — the mirror of the named road, which counts behind. Either half has the
    // same parity; what matters is that one road picks one.
    let Some(ahead) = (|| nacre_exact::plane_coeffs_at(&nacre_exact::vec_neg(dir)?, p))() else {
        return Ok(Said::Unformed);
    };
    let Some(walls) = planes_through_line(p, dir) else {
        return Ok(Said::Unformed);
    };
    ray_in_faces(
        jd,
        cyls,
        &Ray {
            walls: &walls,
            base: p.clone(),
            dir: dir.clone(),
            start: Start::Base { ahead: &ahead },
        },
        faces,
    )
}

/// **Is the point `ray` starts from inside this component** — [`point_in_faces_rat`] for a point
/// whose place on its line is a radical.
pub(crate) fn root_in_faces<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    ray: &RootRay<N>,
    faces: &[CompFace<N>],
) -> Result<Said, BoolError> {
    ray_in_faces(
        jd,
        cyls,
        &Ray {
            walls: &ray.walls,
            base: ray.line.base(),
            dir: ray.line.dir(),
            start: Start::Root(ray),
        },
        faces,
    )
}

/// A ray as [`ray_in_faces`] reads it: the line `base + t·dir`, which two rational planes also
/// state, from a start on it.
struct Ray<'a, N: Num = nacre_exact::Rat> {
    walls: &'a [[N; 4]; 2],
    base: [N; 3],
    dir: [N; 3],
    start: Start<'a, N>,
}

/// Where on its line a [`Ray`] starts.
enum Start<'a, N: Num = nacre_exact::Rat> {
    /// At `t = 0`; `ahead` is the plane across the line there, the ray on its negative side.
    Base { ahead: &'a [N; 4] },
    /// At [`RootRay::from`], in the parameter of [`RootRay::line`].
    Root(&'a RootRay<N>),
}

impl<N: WorldNum> Ray<'_, N> {
    /// Where the parameter `t` is against the start. `None`: past `Rat`.
    fn about_start(&self, t: N) -> Option<core::cmp::Ordering> {
        match &self.start {
            Start::Base { .. } => Some(t.orient().into()),
            Start::Root(ray) => nacre_exact::quad::QuadVal::plain(t).cmp_value(&ray.from),
        }
    }

    /// The side of the start a crossing of the line with a cylinder is on, `Negative` ahead of it.
    fn half(
        &self,
        line: &nacre_exact::quad::MeetLine<N>,
        s: &nacre_exact::quad::QuadVal<N>,
    ) -> Option<nacre_exact::Orient> {
        match &self.start {
            Start::Base { ahead } => Some(nacre_exact::quad::plane_side(ahead, line, s)),
            Start::Root(ray) => {
                // The parameter of a meet is the two planes' alone, whichever cylinder is asked;
                // on two parameters the order would say nothing.
                let one = nacre_exact::same_all(&line.base(), &ray.line.base())
                    && nacre_exact::same_all(&line.dir(), &ray.line.dir());
                debug_assert!(one, "two planes' line under two parameters");
                one.then(|| ray.from.cmp_value(s).map(nacre_exact::Orient::from))
                    .flatten()
            }
        }
    }
}

/// **The one count behind a coordinate ray and a root's**: how many times it passes through the
/// component's faces, past its start.
fn ray_in_faces<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    ray: &Ray<'_, N>,
    faces: &[CompFace<N>],
) -> Result<Said, BoolError> {
    use core::cmp::Ordering;

    let zero = N::int(0);
    let Ray {
        walls: line,
        base: p,
        dir,
        ..
    } = ray;

    let mut count = 0usize;
    for f in faces {
        let q = match &f.surf {
            CompSurf::Cylinder(def) => {
                // A circle or polygon outer on a cylinder face has no producer; refusing to
                // guess costs the caller another direction, never a wrong answer.
                let BoundEdges::Lateral(loops) = &f.outer else {
                    return Ok(Said::Abstain);
                };
                let half = |meet: &_, s: &_| ray.half(meet, s);
                match lateral_face_crossings(jd, [&line[0], &line[1]], def, loops, half) {
                    Some(CurvedHit::Counted(k)) => {
                        count += k;
                        continue;
                    }
                    Some(CurvedHit::Graze) => return Ok(Said::Abstain),
                    None => return Ok(Said::Unformed),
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
            if ray_misses_face(jd, cyls, q, ray, f) {
                continue;
            }
            return Ok(Said::Silent);
        };
        let n = [coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()];
        let (Some(nd), Some(residual)) = (
            nacre_exact::dot(&n, dir),
            nacre_exact::dot(&n, p).and_then(|v| v.checked_add(&coeffs[3])),
        ) else {
            return Ok(Said::Unformed);
        };
        // **Parallel is the origin's question, not the ray's.** `nd == 0` and a nonzero
        // residual is a plain miss. `nd == 0` with a zero residual is the ray lying **in** this
        // plane, where it never passes from one side of the face to the other — zero crossings —
        // *unless* the origin is on the face itself, and then "is the origin inside the component"
        // has no answer. That is exactly the `t == 0` policy below, so the two are one arm: a
        // coplanar ray is the origin's own crossing. An origin with no rational coordinates is
        // not asked of the face: the ray misses the face, or this ray says nothing.
        let t = if nd.is_nought() {
            if !residual.is_nought() {
                continue;
            }
            if matches!(ray.start, Start::Root(_)) {
                if ray_misses_face(jd, cyls, q, ray, f) {
                    continue;
                }
                return Ok(Said::Abstain);
            }
            zero.clone()
        } else {
            let Some(t) =
                (|| -> Option<N> { zero.checked_sub(&residual)?.checked_mul(&nd.recip()?) })()
            else {
                return Ok(Said::Unformed);
            };
            t
        };
        let Some(place) = ray.about_start(t.clone()) else {
            return Ok(Said::Unformed);
        };
        if place == Ordering::Less {
            continue; // behind the origin
        }
        let Some(x) = (|| nacre_exact::vec_add(p, &nacre_exact::vec_scale(dir, &t)?))() else {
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
        if place == Ordering::Equal {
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
/// plane through the ray (the ray's line misses the outline's hull), or all strictly behind the
/// origin, the half this road does not count — asked where a rational plane parts the two halves,
/// so not of a ray that starts at a root. `false` — not shown, not "crossed" — for an outline that
/// is not a ring or a point the precision could not separate. `q` is the face's class.
fn ray_misses_face<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    q: usize,
    ray: &Ray<'_, N>,
    f: &CompFace<N>,
) -> bool {
    let BoundEdges::Ring(r) = &f.outer else {
        return false;
    };
    let Some(corners) = ring_box_points_hp(jd, cyls, q, r) else {
        return false;
    };
    let prec = jd.standard.prec;
    let one_side = |plane: &[N; 4]| {
        let signs: Vec<Option<bool>> = corners
            .iter()
            .map(|x| plane_sign_hp(plane, x, prec))
            .collect();
        signs.iter().all(|s| *s == Some(true)) || signs.iter().all(|s| *s == Some(false))
    };
    ray.walls.iter().any(one_side)
        || matches!(ray.start, Start::Base { ahead }
            if corners.iter().all(|x| plane_sign_hp(ahead, x, prec) == Some(true)))
}

/// **Where `p` is against this circle** — inside its disk, outside, or on the circle.
///
/// It takes **coordinates** — the coordinate road's reading. The rule is `cylinder_radial_side`'s, a
/// circle bound being `cylinder ∩ plane`, so "inside the disk" is "inside the cylinder's radius";
/// a named point asks the judge's radial side ([`named_point_in_disk`]), which reads the same rule
/// at the name's exact point.
pub(crate) fn point_in_disk<N: WorldNum>(p: &[N; 3], def: &nacre_exact::Cylinder<N>) -> RingSide {
    disk_side(nacre_exact::cylinder_radial_side(
        p,
        &def.origin(),
        &def.dir(),
        def.r2(),
    ))
}

/// [`point_in_disk`] of a stated point.
pub(crate) fn stated_point_in_disk<N: WorldNum>(
    p: &[nacre_exact::NumDef; 3],
    def: &nacre_exact::Cylinder<N>,
) -> RingSide {
    disk_side(nacre_exact::cylinder_radial_side_stated(
        p,
        &def.origin(),
        &def.dir(),
        def.r2(),
    ))
}

fn disk_side(radial: nacre_exact::Orient) -> RingSide {
    match radial {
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
pub(crate) fn rational_point_in_ring<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    wc: usize,
    p: &[N; 3],
    ring: &[RingEdge<N>],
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
/// no rational description, a walked ring's chart past `Rat` — and [`Said::Abstain`] where the walk
/// over exact corners abstains (a point on a mixed ring among its causes — the walk does not tell
/// it from a graze). `Err` is a producer defect, a ring below the floor ([`ring_below_floor`]).
/// **The order is the rule; the cause that knows itself speaks first.**
/// 1. A ring a silent class names has no rational corners, for the gate's own reason, and the
///    point outside its box is outside it ([`ring_box_says`]) — an answer that needs no chart.
/// 2. A ring below the floor ([`ring_below_floor`]) is no boundary: the polygon walk would answer
///    `Outside` by contract and make it invisible. A ring with an arc reaches the floor at two
///    edges — a lens, a chord and its arc, a half-disc cap — and is read below: refusing it at
///    three edges refuses six census cells for being what they are, a boss straddling a bore and an
///    annulus profile in each of the three operations (measured).
/// 3. A polygon of rational corners is read in the plane's own coordinates
///    ([`plane_polygon_side`] — half-open in y, so a corner on the ray is decided rather than
///    abstained on, and a point on the polygon is on it): this road always answers.
/// 4. Every other ring — a pierce corner, an arc step or a three-plane corner no exact meet
///    spells — takes the walk ([`point_in_mixed_ring`]), which reads such a corner as the judge's
///    box for it. The walk reads the class chart ([`Chart2dRat`]) in `Rat`, formed here once, so
///    a chart axis or a point past it is [`Said::Unformed`].
pub(crate) fn rational_ring_side<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    wc: usize,
    p: &[N; 3],
    ring: &[RingEdge<N>],
) -> Result<RingRead, BoolError> {
    let silent = names_a_silent_class(cyls, ring);
    if silent {
        let prec = jd.standard.prec;
        let ph = p.clone().map(|v| v.near(prec));
        if let Said::Out = ring_box_says(jd, cyls, wc, &ph, ring) {
            return Ok(RingRead::At(RingSide::Outside));
        }
    }
    let coords: Vec<Option<[N; 3]>> = ring.iter().map(|e| node_coords_rat(jd, e.node)).collect();
    let unspelled = ring
        .iter()
        .zip(&coords)
        .any(|(e, c)| three_plane_name(e.node).is_some() && c.is_none());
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
    if ring_has_pair_point(ring) {
        let at = p.clone().map(|x| x.stated());
        return stated_ring_side(jd, cyls, wc, &at, ring);
    }
    // A polygon: no arc, and every corner rational. With no pierce corner (`!mixed`), a corner
    // without coordinates is a three-plane one no exact meet spells — `node_coords_rat` names only
    // those two kinds — so what falls through to the walk is exactly the mixed and the unspelled.
    if !mixed && let Some(corners) = coords.into_iter().collect::<Option<Vec<_>>>() {
        return Ok(match plane_polygon_side(&coeffs, p, &corners) {
            Some(side) => RingRead::At(side),
            None => cannot(Said::Unformed),
        });
    }
    // The walk reads the class chart in `Rat`; formed here, a chart or a point past it is a value
    // that could not be formed rather than the walk's abstention.
    let Some((chart, q)) = Chart2dRat::with_point(
        &[coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()],
        p,
    ) else {
        return Ok(cannot(Said::Unformed));
    };
    #[expect(
        clippy::disallowed_methods,
        reason = "the one coordinate reading of a ring: its walk"
    )]
    let inside = point_in_mixed_ring(jd, cyls, &coeffs, &chart, q, ring);
    Ok(match inside {
        Some(true) => RingRead::At(RingSide::Inside),
        Some(false) => RingRead::At(RingSide::Outside),
        None => cannot(Said::Abstain),
    })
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
pub(crate) fn rational_point_in_face<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    q: usize,
    x: &[N; 3],
    f: &CompFace<N>,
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
pub(crate) fn named_point_in_disk<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    n: NodeId,
    def: &nacre_exact::Cylinder<N>,
) -> Option<RingSide> {
    let planes = name_planes(jd, n);
    if cyls
        .iter()
        .find(|cy| cy.def.same_numbers(def))
        .is_some_and(|cy| planes.iter().any(|&k| cy.beside(k).is_some()))
    {
        return Some(RingSide::Outside);
    }
    if let Some((_, cyl, _)) = pierce_name(n)
        && cyls.get(cyl).is_some_and(|cy| cy.def.same_numbers(def))
    {
        return Some(RingSide::OnBoundary);
    }
    use nacre_judge::cylinder::CylPoint;
    let side = match n.kind() {
        NodeKind::ThreePlane(t) => jd.radial_side(CylPoint::Three(t), def),
        NodeKind::PairPoint(p) => {
            let pair = &jd.pair_point(p)?.on;
            if pair
                .iter()
                .any(|&k| cyls.get(k).is_some_and(|cy| cy.def.same_numbers(def)))
            {
                return Some(RingSide::OnBoundary);
            }
            pair_point_at(jd, n).map(|at| {
                nacre_exact::cylinder_radial_side_stated(at, &def.origin(), &def.dir(), def.r2())
            })
        }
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
/// parity at the point ([`loop_parity`]); `Err` is why the point could not be placed.
fn named_point_on_lateral<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    n: NodeId,
    def: &nacre_exact::Cylinder<N>,
    loops: &[LateralLoop<N>],
) -> Result<RingSide, RejectReason> {
    match named_point_in_disk(jd, cyls, n, def)
        .ok_or_else(|| undecided_reason(cyls, &name_planes(jd, n)))?
    {
        RingSide::OnBoundary => {}
        RingSide::Inside | RingSide::Outside => return Ok(RingSide::Outside),
    }
    if let Some(at) = pair_point_at(jd, n) {
        let frame = nacre_exact::cylinder_pair::Frame::new(def);
        return loop_parity(jd, def, loops, &StatedPoint::new(def, &frame, at));
    }
    loop_parity(jd, def, loops, &point_on_cylinder(jd, cyls, n, def)?)
}

/// **A point of the cylinder `def` as the chart reads it** ([`ChartPoint`]) — a plane whose section
/// it lies on, and the point as a line and a root on it. A pierce name of this cylinder is its own
/// meet ([`pierce_meet`]) on its name's section ([`section_of`]) — or, where a plane of its name has
/// no world statement and the meet is an interval box, the name itself ([`ChartPoint::named`]); any
/// other point with rational coordinates is where the plane touching the cylinder along its ruling
/// meets the plane across the axis at its height ([`ruling_point_at`]). `Err` is why the point
/// cannot be stated: a description missing (the gate's silence, a value past `Rat`), a name with no
/// plane across the axis ([`section_unread`]), or the arithmetic.
fn point_on_cylinder<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    n: NodeId,
    def: &nacre_exact::Cylinder<N>,
) -> Result<ChartPoint<'static, N>, RejectReason> {
    let width = RejectReason::WitnessNotRational;
    if let Some((_, c, _)) = pierce_name(n)
        && cyls.get(c).is_some_and(|cy| cy.def.same_numbers(def))
    {
        // The name alone gives the table's answer: the gate passes a class with no world
        // statement only as silent.
        debug_assert_eq!(
            name_undecided(jd, n),
            undecided_reason(cyls, &name_planes(jd, n)),
            "a class with no world statement the gate did not pass as silent"
        );
        let section = section_of(jd, def, n).ok_or_else(|| section_unread(jd, n))?;
        return match pierce_meet(jd, c, def, n) {
            Some(PiercePoint::Exact(meet, s)) => Ok(ChartPoint::realized(section, meet, s)),
            Some(PiercePoint::Bounded { .. }) => Ok(ChartPoint::named(section, c, n)),
            None => Err(name_undecided(jd, n)),
        };
    }
    let p = node_coords_rat(jd, n)
        .or_else(|| pierce_coords_rat(jd, cyls, n))
        .ok_or_else(|| undecided_reason(cyls, &name_planes(jd, n)))?;
    let (o, m) = (def.origin(), def.dir());
    let w = nacre_exact::vec_sub(&p, &o).ok_or(width)?;
    let t = (|| {
        let mm = nacre_exact::dot(&m, &m)?;
        nacre_exact::dot(&m, &w)?.checked_mul(&mm.recip()?)
    })()
    .ok_or(width)?;
    let (rim, line, s) = ruling_point_at(def, &p, t).ok_or(width)?;
    Ok(ChartPoint::realized(rim, line, s))
}

/// **Why a pierce name of `def`'s cylinder has no section to place it by** ([`section_of`] answered
/// `None`): a plane of its name with no narrow world statement is that plane's silence or width
/// ([`name_undecided`]); a name whose planes are all stated has none across the axis — both run
/// along it — so nothing in the name pins the point's height.
fn section_unread<N: WorldNum>(jd: &Judge<'_, WorkingPlane<N>>, n: NodeId) -> RejectReason {
    if name_planes(jd, n)
        .iter()
        .all(|&c| jd.world_rat(c).is_some())
    {
        RejectReason::RingNaming
    } else {
        name_undecided(jd, n)
    }
}

/// **Why a question about name `n`'s point could not be stated exactly, read off the name alone** —
/// [`undecided_reason`]'s rule for a reader with no cylinder table: a plane of the name with no world
/// statement passed the gate only as silent about the cylinders (the gate refuses it otherwise), so
/// the cause is the gate's undecidedness; else the world holds the planes and `Rat` does not (a
/// `Wide` name, an overflow).
fn name_undecided<N: WorldNum>(jd: &Judge<'_, WorkingPlane<N>>, n: NodeId) -> RejectReason {
    if name_planes(jd, n)
        .iter()
        .any(|&c| jd.planes[c].world.is_err())
    {
        RejectReason::CylinderGateUndecided
    } else {
        RejectReason::WitnessNotRational
    }
}

/// **The point of cylinder `def` on the ruling through `at`, at axis parameter `t`, as the chart
/// states it** — the plane across the axis at `t` ([`rim_plane`]), and the line where it meets the
/// plane touching the cylinder along that ruling (through `at`, its normal `at`'s offset square to
/// the axis) with that line's one root: a tangent meet, the root rational because `at` lies on the
/// cylinder. The one construction of a ruling's point at a height — a rational point of the
/// cylinder at its own height ([`point_on_cylinder`]), a ruling piece's middle
/// ([`ruling_meets_lateral`]). `None` where the arithmetic runs out or `at` is off the cylinder.
fn ruling_point_at<N: WorldNum>(
    def: &nacre_exact::Cylinder<N>,
    at: &[N; 3],
    t: N,
) -> Option<(
    [N; 4],
    nacre_exact::quad::MeetLine<N>,
    nacre_exact::quad::QuadVal<N>,
)> {
    use nacre_exact::quad::{CylinderMeet, QuadVal};
    let (o, m, r2) = (def.origin(), def.dir(), def.r2());
    let w = nacre_exact::vec_sub(at, &o)?;
    let touching = nacre_exact::plane_through(&nacre_exact::off_axis(&w, &m)?, at)?;
    let rim = rim_plane(def, t)?;
    match nacre_exact::quad::plane_plane_cylinder(&touching, &rim, &o, &m, r2)? {
        CylinderMeet::Tangent { line, s } => Some((rim, line, QuadVal::plain(s))),
        _ => None,
    }
}

/// **Where along the axis the point named `n` stands, `n` a point of the cylinder `def`** — its
/// axis parameter `(x − o)·m / (m·m)` ([`crate::planes::axis_param_of_plane`]'s scale), off the
/// point as [`point_on_cylinder`] states it, or a point of two cylinders' curve as it is stated.
/// `None` where that statement is missing or the arithmetic runs out.
pub(crate) fn axis_param_on_cylinder<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    n: NodeId,
    def: &nacre_exact::Cylinder<N>,
) -> Option<AxisParam<N>> {
    use nacre_exact::dot;
    use nacre_exact::quad::QuadVal;
    if let Some(at) = pair_point_at(jd, n) {
        let height = nacre_exact::cylinder_pair::Frame::new(def).ruling_of(at).1;
        return Some(AxisParam::Stated(Box::new(height)));
    }
    let point = point_on_cylinder(jd, cyls, n, def).ok()?;
    let (meet, s) = point.generator()?;
    let (o, m) = (def.origin(), def.dir());
    let base = meet.base();
    let rel = nacre_exact::vec_sub(&base, &o)?;
    let mm = dot(&m, &m)?;
    let inv = mm.recip()?;
    QuadVal::plain(dot(&rel, &m)?.checked_mul(&inv)?)
        .checked_add(&s.scaled(&dot(&meet.dir(), &m)?.checked_mul(&inv)?)?)
        .map(AxisParam::Quad)
}

/// [`lateral_face_crossings`] for a probe ray named by three plane classes: it states the ray's
/// two planes and the "behind" cut plane from the class table and hands them over.
///
/// `Err` is the abandon-this-ray answer, and says why: [`Said::Silent`] for a ray on a class the
/// gate passed silent, which has no statement to count with, [`Said::Abstain`] for the rest —
/// a graze, a `Wide` name, arithmetic that cannot answer.
fn curved_count<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    a: usize,
    b: usize,
    c: usize,
    def: &nacre_exact::Cylinder<N>,
    loops: &[LateralLoop<N>],
) -> Result<usize, Said> {
    // **A ray on a plane the gate proved the whole cylinder beside crosses none of it.** The ray
    // lies in both `a` and `b`; if the gate recorded this cylinder beside either
    // ([`crate::planes::WorkingCyl::beside`] — by its boxes or by the axis's distance), the count is
    // zero. A class with no world statement reaches here only that way: nothing below can state
    // it. The record and not a second asking of the boxes: those exist only when the boolean has a
    // nameless class, so a shortcut on them would answer for a named ray depending on an unrelated
    // class, and would miss the axis-distance proof.
    if let Some(cy) = cyls.iter().find(|cy| cy.def.same_numbers(def))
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
        let at = N::meet([ca.clone(), cb.clone(), cc])?;
        nacre_exact::plane_coeffs_at(&d, &at)
    })() else {
        return Err(Said::Abstain);
    };
    let side = |meet: &_, s: &_| Some(nacre_exact::quad::plane_side(&half, meet, s));
    match lateral_face_crossings(jd, [&ca, &cb], def, loops, side) {
        Some(CurvedHit::Counted(k)) => Ok(k),
        Some(CurvedHit::Graze) | None => Err(Said::Abstain),
    }
}

/// A rim's plane restated with the **axis** as its normal — `[m, −m·(o + t·m)]`, so
/// [`nacre_exact::quad::plane_side`] at a point of the cylinder is the sign of `z − t` along
/// the axis. The loops road builds it for every ⊥ class it meets.
pub(super) fn rim_plane<N: WorldNum>(def: &nacre_exact::Cylinder<N>, t: N) -> Option<[N; 4]> {
    let (o, m) = (def.origin(), def.dir());
    let at = nacre_exact::vec_add(&o, &nacre_exact::vec_scale(&m, &t)?)?;
    nacre_exact::plane_coeffs_at(&m, &at)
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
///
/// **A point with no exact meet** — a pierce name one of whose planes has no world statement — has
/// no generator at all, and carries its name instead ([`ChartPoint::named`]): [`loop_parity`] asks
/// what needs the generator of the name's interval box (which proves a side, never an equality).
pub(crate) struct ChartPoint<'a, N: Num = nacre_exact::Rat> {
    section: [N; 4],
    at: core::cell::OnceCell<Option<ExactPoint<N>>>,
    realize: Option<&'a dyn Fn() -> Option<ExactPoint<N>>>,
    /// The pierce name and its cylinder, for a point with no exact meet.
    name: Option<(usize, NodeId)>,
}

impl<'a, N: WorldNum> ChartPoint<'a, N> {
    /// A point already realized, on the plane `section`.
    pub(crate) fn realized(
        section: [N; 4],
        line: nacre_exact::quad::MeetLine<N>,
        s: nacre_exact::quad::QuadVal<N>,
    ) -> Self {
        Self {
            section,
            at: core::cell::OnceCell::from(Some((line, s))),
            realize: None,
            name: None,
        }
    }

    /// The pierce name `n` of cylinder `cyl` on the plane `section`, a point with no exact meet.
    pub(crate) fn named(section: [N; 4], cyl: usize, n: NodeId) -> Self {
        Self {
            section,
            at: core::cell::OnceCell::from(None),
            realize: None,
            name: Some((cyl, n)),
        }
    }

    /// A point on the plane `section` that `realize` states when a question needs it.
    pub(crate) fn lazy(
        section: [N; 4],
        realize: &'a dyn Fn() -> Option<(
            nacre_exact::quad::MeetLine<N>,
            nacre_exact::quad::QuadVal<N>,
        )>,
    ) -> Self {
        Self {
            section,
            at: core::cell::OnceCell::new(),
            realize: Some(realize),
            name: None,
        }
    }

    /// Whether a question needed the point and it could not be stated — the width of the
    /// arithmetic, not the geometry. A named point ([`Self::named`]) is not: it has no exact
    /// meet for want of a world statement.
    pub(crate) fn unrealizable(&self) -> bool {
        self.name.is_none() && matches!(self.at.get(), Some(None))
    }

    /// **Why a question that needed the generator found none** — the gate's silence for a named
    /// point, the arithmetic's width for one that would not realize; `None` where the point has
    /// its generator.
    fn missing(&self) -> Option<RejectReason> {
        if self.generator().is_some() {
            None
        } else if self.name.is_some() {
            Some(RejectReason::CylinderGateUndecided)
        } else {
            Some(RejectReason::WitnessNotRational)
        }
    }

    /// The point, realized once; `None` where it cannot be stated.
    pub(crate) fn generator(
        &self,
    ) -> Option<&(
        nacre_exact::quad::MeetLine<N>,
        nacre_exact::quad::QuadVal<N>,
    )> {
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
        curve: &[N; 4],
        def: &nacre_exact::Cylinder<N>,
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
/// runs along the ray and never counts. A **branch** of a piece of two cylinders' curve is an arc of
/// its own height, counted the same way; on parallel axes the piece is a part of a ruling, crossed by
/// nothing and asked for `x` on it ([`OnLateral::on_upright`]). A **ruling** piece is crossed by
/// nothing; `x` on it is the boundary — asked first whether `x` is on the ruling's line at all, so its ends' heights are
/// read only for a point on it. Every comparison is one the arrangement already owns: a height by
/// the one order of two sections ([`ChartPoint::order`] — a rim's or an arc's plane, a ruling end's
/// section [`section_of`]), `θ` by [`arc_span`], a ruling by its own carrier
/// (`plane_side(plane) == 0 ∧ ruling_side_signed(plane) == side`, against the plane its side was
/// measured against — the predicate `crossing_on_ruling` names stations with). An arc below `x`
/// needs no `θ`, and a rim apart from `x`'s section needs no point at all. What answers the three
/// questions is how the point is held ([`OnLateral`]).
///
/// **A point with no exact meet** ([`ChartPoint::named`]) is asked the same rule: its heights are
/// orders of sections and need no generator; what does — `θ` against an open arc, the point on a
/// ruling's line — is read off its name's interval box ([`between_on_circle_hp`], whose turn
/// `m · ((n − lo) × (hi − lo))` drops every part along the axis, so `n` need not share the arc's
/// height; [`PiercePoint::side`] and [`PiercePoint::ruling_side`]). A box proves a side, never an
/// equality: at an arc's end, or on a ruling's line by no plane of its name, it cannot say. A closed
/// arc asks no `θ` — every point of its circle counts, its node included.
///
/// `OnBoundary` = `x` on a rim, an arc, a ruling or a piece of the face. `Err` is why it could not say: a
/// curve or an arc end with no world statement — the gate's silence, or a value past `Rat`
/// ([`crate::planes::WorkingPlane::world_absent`]); a point that needed its generator and has none
/// ([`ChartPoint::missing`]); a box that cannot part a point from an arc's end or a ruling's line
/// (`CylinderGateUndecided`); checked arithmetic running out (`WitnessNotRational` — a zero-span
/// arc, `arc_span`'s other `None`, is refused before a face is read); a ruling's end with no section
/// ([`section_unread`]); and what the earlier stages settled — a curve along the axis, a plane
/// carrier on a lateral loop (`CylinderStagesDisagree`).
pub(crate) fn loop_parity<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    loops: &[LateralLoop<N>],
    x: &impl OnLateral<N>,
) -> Result<RingSide, RejectReason> {
    use core::cmp::Ordering::{Equal, Greater, Less};
    let stated = |c: usize| jd.world_rat(c).ok_or_else(|| jd.planes[c].world_absent());
    let mut crossings = 0usize;
    for lp in loops {
        match lp {
            LateralLoop::Rim(c) => match x.height(def, &stated(*c)?)? {
                Less => crossings += 1,
                Greater => {}
                Equal => return Ok(RingSide::OnBoundary),
            },
            LateralLoop::Piece(piece) => {
                if let Some(up) = &piece.upright
                    && x.on_upright(def, up)?
                {
                    return Ok(RingSide::OnBoundary);
                }
                for branch in &piece.branches {
                    match x.about_branch(def, &piece.pair, branch)? {
                        None | Some((_, Greater)) => {}
                        Some((span, Less)) => crossings += usize::from(span.counts()),
                        Some((_, Equal)) => return Ok(RingSide::OnBoundary),
                    }
                }
            }
            LateralLoop::Ring(edges) => {
                for e in edges {
                    match &e.carrier {
                        Carrier::Arc(arc) => {
                            let side = x.height(def, &stated(arc.plane)?)?;
                            if side == Greater {
                                continue; // the arc is below the point
                            }
                            let (lo, hi) = if arc.ccw {
                                (e.node, e.to)
                            } else {
                                (e.to, e.node)
                            };
                            let span = x.about_arc(jd, arc, lo, hi)?;
                            if side == Equal {
                                // At the arc's own height: on the arc iff within its closed span.
                                if span == ArcSpan::Outside {
                                    continue;
                                }
                                return Ok(RingSide::OnBoundary);
                            }
                            // Half-open `[lo, hi)`: a closed arc's node is its `lo`, counted once.
                            if span.counts() {
                                crossings += 1;
                            }
                        }
                        Carrier::Ruling(rl) => {
                            // Off its line, `x` is nowhere on the piece, whatever its heights.
                            if !x.on_ruling_line(jd, def, rl, &stated(rl.plane)?)? {
                                continue;
                            }
                            // Between the piece's two ends on its generator, ends included: on
                            // it. Each end stands on its section ([`section_of`]), so `x` is
                            // between them where it is on neither end's far side — at or above
                            // one and at or below the other.
                            let end = |n: NodeId| {
                                if let Some(at) = pair_point_at(jd, n) {
                                    return x.along(def, at);
                                }
                                let section =
                                    section_of(jd, def, n).ok_or_else(|| section_unread(jd, n))?;
                                x.height(def, &section)
                            };
                            let (s0, s1) = (end(e.node)?, end(e.to)?);
                            if (s0 != Less && s1 != Greater) || (s1 != Less && s0 != Greater) {
                                return Ok(RingSide::OnBoundary);
                            }
                        }
                        Carrier::Plane { .. } => {
                            return Err(RejectReason::CylinderStagesDisagree);
                        }
                    }
                }
            }
        }
    }
    Ok(if crossings % 2 == 1 {
        RingSide::Inside
    } else {
        RingSide::Outside
    })
}

/// **What [`loop_parity`] asks of a point of a cylinder** — four questions, each answered by the
/// way the point is held. The walk over the loops is one, whatever holds the point.
pub(crate) trait OnLateral<N: Num = nacre_exact::Rat> {
    /// Where the point stands to the section of plane `w` on its own generator: `Less` below it —
    /// the ray up the axis crosses the section — `Equal` on it.
    fn height(
        &self,
        def: &nacre_exact::Cylinder<N>,
        w: &[N; 4],
    ) -> Result<core::cmp::Ordering, RejectReason>;

    /// Where the point stands along the axis to the stated point `at` of its own generator.
    fn along(
        &self,
        def: &nacre_exact::Cylinder<N>,
        at: &[nacre_exact::NumDef; 3],
    ) -> Result<core::cmp::Ordering, RejectReason>;

    /// Where the point's generator is about the span `lo → hi`, counter-clockwise, of `arc`: one
    /// node twice is the whole circle.
    fn about_arc(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        arc: &ArcCarrier<N>,
        lo: NodeId,
        hi: NodeId,
    ) -> Result<ArcSpan, RejectReason>;

    /// Is the point on the line of the ruling piece `rl`: on its plane `w` — the one `side` was
    /// measured against, carried, not the corner name's ∥ class, which can be another plane
    /// through the same line — and on its side, which is `0` for a tangent one.
    fn on_ruling_line(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        def: &nacre_exact::Cylinder<N>,
        rl: &RulingCarrier<N>,
        w: &[N; 4],
    ) -> Result<bool, RejectReason>;

    /// Where the point stands to `branch`, a crossing of its generator with the second cylinder of
    /// `pair`, as [`OnLateral::height`] says it; `None` where the branch is not over the generator.
    fn about_branch(
        &self,
        def: &nacre_exact::Cylinder<N>,
        pair: &nacre_exact::cylinder_pair::Pair<N>,
        branch: &PieceBranch,
    ) -> Result<Option<(ArcSpan, core::cmp::Ordering)>, RejectReason>;

    /// Is the point on `up`, its ends included? `up` is as `def` reads it.
    fn on_upright(
        &self,
        def: &nacre_exact::Cylinder<N>,
        up: &crate::planes::Upright,
    ) -> Result<bool, RejectReason>;
}

/// [`OnLateral::on_upright`] of a point stated: on the ruling `at`, at the height `z`.
pub(super) fn upright_holds(
    up: &crate::planes::Upright,
    at: &nacre_exact::cylinder_pair::Ruling,
    z: &nacre_exact::NumDef,
) -> bool {
    at.about_seam(&up.at).is_eq()
        && z.cmp_value(&up.heights[0]).is_ge()
        && z.cmp_value(&up.heights[1]).is_le()
}

/// The point the pierce name `n` stands for, exactly or as its box.
fn pierce_point<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyl: usize,
    def: &nacre_exact::Cylinder<N>,
    n: NodeId,
) -> Result<PiercePoint<N>, RejectReason> {
    pierce_meet(jd, cyl, def, n).ok_or_else(|| name_undecided(jd, n))
}

/// The exact point the end `n` of `arc` stands for — `CylinderGateUndecided` where its name has a
/// box alone.
pub(crate) fn arc_end<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    arc: &ArcCarrier<N>,
    n: NodeId,
) -> Result<
    (
        nacre_exact::quad::MeetLine<N>,
        nacre_exact::quad::QuadVal<N>,
    ),
    RejectReason,
> {
    pierce_point(jd, arc.cyl, &arc.def, n)?
        .into_exact()
        .ok_or(RejectReason::CylinderGateUndecided)
}

impl<N: WorldNum> OnLateral<N> for ChartPoint<'_, N> {
    /// A missing generator is the point's to name; with it, no order is a curve along the axis.
    fn height(
        &self,
        def: &nacre_exact::Cylinder<N>,
        w: &[N; 4],
    ) -> Result<core::cmp::Ordering, RejectReason> {
        self.order(w, def).ok_or_else(|| {
            self.missing()
                .unwrap_or(RejectReason::CylinderStagesDisagree)
        })
    }

    fn along(
        &self,
        def: &nacre_exact::Cylinder<N>,
        at: &[nacre_exact::NumDef; 3],
    ) -> Result<core::cmp::Ordering, RejectReason> {
        let (line, s) = self
            .generator()
            .ok_or_else(|| self.missing().unwrap_or(RejectReason::WitnessNotRational))?;
        let m = def.dir().map(|x| x.stated());
        Ok(nacre_exact::NumDef::dot(&line.stated_at(s), &m)
            .cmp_value(&nacre_exact::NumDef::dot(at, &m)))
    }

    fn about_arc(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        arc: &ArcCarrier<N>,
        lo: NodeId,
        hi: NodeId,
    ) -> Result<ArcSpan, RejectReason> {
        let width = RejectReason::WitnessNotRational;
        if let Some((k, n)) = self.name {
            // Closed: the whole circle, the node counted as its `lo`.
            let within = lo == hi
                || between_on_circle_hp(jd, k, &arc.def, lo, hi, n)
                    .ok_or(RejectReason::CylinderGateUndecided)?;
            return Ok(if within {
                ArcSpan::Inside
            } else {
                ArcSpan::Outside
            });
        }
        if is_pair_point(lo) || is_pair_point(hi) {
            let (line, s) = self
                .generator()
                .ok_or_else(|| self.missing().unwrap_or(width))?;
            return arc_span_stated(jd, arc.cyl, &arc.def, [lo, hi], &line.stated_at(s))
                .ok_or(width);
        }
        let (e_lo, e_hi) = (arc_end(jd, arc, lo)?, arc_end(jd, arc, hi)?);
        let ends = if lo == hi {
            ArcEnds::Closed(&e_lo)
        } else {
            ArcEnds::Open(&e_lo, &e_hi)
        };
        let at = self
            .generator()
            .ok_or_else(|| self.missing().unwrap_or(width))?;
        arc_span(&arc.def, ends, at).ok_or(width)
    }

    fn on_ruling_line(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        def: &nacre_exact::Cylinder<N>,
        rl: &RulingCarrier<N>,
        w: &[N; 4],
    ) -> Result<bool, RejectReason> {
        let width = RejectReason::WitnessNotRational;
        let silent = RejectReason::CylinderGateUndecided;
        if let Some((k, n)) = self.name {
            let point = pierce_point(jd, k, def, n)?;
            return match point.side(jd, rl.plane) {
                Some(0) => Ok(point.ruling_side(jd, rl.plane, def).ok_or(silent)? == rl.side),
                Some(_) => Ok(false),
                None => Err(silent),
            };
        }
        let (meet, s) = self
            .generator()
            .ok_or_else(|| self.missing().unwrap_or(width))?;
        if nacre_exact::quad::plane_side(w, meet, s) != nacre_exact::Orient::Zero {
            return Ok(false);
        }
        Ok(ruling_side_signed(w, def, (meet, s)).ok_or(width)? == rl.side)
    }

    fn about_branch(
        &self,
        def: &nacre_exact::Cylinder<N>,
        pair: &nacre_exact::cylinder_pair::Pair<N>,
        branch: &PieceBranch,
    ) -> Result<Option<(ArcSpan, core::cmp::Ordering)>, RejectReason> {
        let (line, s) = self
            .generator()
            .ok_or_else(|| self.missing().unwrap_or(RejectReason::WitnessNotRational))?;
        let frame = nacre_exact::cylinder_pair::Frame::new(def);
        let (at, _) = frame.ruling_of(&line.stated_at(s));
        let span = branch.over(&at)?;
        if span == ArcSpan::Outside {
            return Ok(None);
        }
        // The section is not along the axis and the branch is over the ruling, so both have a height.
        pair.section_beside_branch(
            &self.section,
            branch.upper,
            &at,
            nacre_exact::quad::Toward::At,
        )
        .map(|o| Some((span, o)))
        .ok_or(RejectReason::CylinderStagesDisagree)
    }

    fn on_upright(
        &self,
        def: &nacre_exact::Cylinder<N>,
        up: &crate::planes::Upright,
    ) -> Result<bool, RejectReason> {
        let (line, s) = self
            .generator()
            .ok_or_else(|| self.missing().unwrap_or(RejectReason::WitnessNotRational))?;
        let frame = nacre_exact::cylinder_pair::Frame::new(def);
        let (at, z) = frame.ruling_of(&line.stated_at(s));
        Ok(upright_holds(up, &at, &z))
    }
}

/// **Where the line `line[0] ∩ line[1]` crosses one lateral face, and how many of those lie on
/// the half the caller is counting.**
///
/// **One copy, two roads.** The named-point probe and the coordinate-point road both state
/// their ray as *two rational planes*, so both ask this. Writing the arms twice is how the two
/// would come to disagree about a graze. `half` says which side of the ray's origin a crossing is
/// on, and one counts exactly when that is **negative** — so each road states its own half and
/// nothing here has a front or a back: the named road asks the plane through the query along
/// the line's direction [`stored_line_dir`], the one [`order_along`] orders the ray's plane faces
/// by (so it counts **behind** the query, as their `fwd == 1` does), the coordinate road the plane
/// across `−dir` (**ahead** of the origin), and a ray from a root the order of the two roots. Only
/// the half reads a sense — the roots are points, so which way the meet line of `line` runs does
/// not change a count.
///
/// Each root asks the face by [`loop_parity`] **before** the half — a root off the face is not
/// a crossing whichever side it is on, and a root on the face at the ray's own origin is the
/// query on the other component's surface (`Graze`). Read as loops, not as a band's two rims
/// taken for an axial span (the crossing between them iff on opposite sides of the two rim
/// planes): the two say the same thing on a band — measured identical on 2,180 lattice rays,
/// every root and every graze — and the loops also read a panel, a chain rim or a hole, where the
/// span has nothing to say.
///
/// `None` is a crossing pair whose roots `Rat` cannot carry, or order against the origin — an
/// honest decline, never a guess.
pub(crate) fn lateral_face_crossings<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    line: [&[N; 4]; 2],
    def: &nacre_exact::Cylinder<N>,
    loops: &[LateralLoop<N>],
    half: impl Fn(
        &nacre_exact::quad::MeetLine<N>,
        &nacre_exact::quad::QuadVal<N>,
    ) -> Option<nacre_exact::Orient>,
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
    let (meet, roots): (_, [QuadVal<N>; 2]) = match meet {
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
    let Some(section) = crate::planes::section_plane([line[0].clone(), line[1].clone()], def)
    else {
        return Some(CurvedHit::Graze);
    };
    let mut count = 0usize;
    for s in &roots {
        match loop_parity(
            jd,
            def,
            loops,
            &ChartPoint::realized(section.clone(), meet.clone(), s.clone()),
        ) {
            // On the boundary, an unreadable loop, arithmetic out: this ray cannot count this
            // face — the banded arm's `Graze` on a rim, generalized.
            Err(_) | Ok(RingSide::OnBoundary) => return Some(CurvedHit::Graze),
            Ok(RingSide::Outside) => continue,
            Ok(RingSide::Inside) => match half(&meet, s)? {
                Orient::Zero => return Some(CurvedHit::Graze),
                Orient::Negative => count += 1,
                Orient::Positive => {}
            },
        }
    }
    Some(CurvedHit::Counted(count))
}

/// **Does the open segment between the points `ends` of the ruling through `at` on `def` meet the
/// closed region of the lateral face `loops` bounds?** — the self-touch question for an edge two plane
/// faces of one solid share along a ruling of that solid's own cylinder.
///
/// Along a ruling only the face's arcs and rims can change whether a point is on the face (a
/// ruling of the face at that angle makes the whole run its boundary), so the segment is cut at
/// their axis parameters and one point per piece — at the piece's middle height — is asked by
/// [`loop_parity`]. A piece inside answers `Inside`; else a piece on the boundary `OnBoundary`;
/// else every piece outside `Outside`.
///
/// The line is its point `at` — a gate's record ([`crate::planes::SharedRuling::at`]) or the base of
/// the exact meet that lies on the cylinder: neither wall's coefficients are read for it, so a wall
/// with no world statement asks as a named one does. The piece's point is where the plane touching
/// the cylinder along the line meets that height's rim plane ([`ruling_point_at`]).
///
/// **What an `Inside` stands on** is that one point: it lies on the edge and strictly inside the
/// face, which is the proposition whole. So the ends' heights must be exact — they are read
/// where a plane of each end's name crosses **this ruling**, not the axis (a plane naming the end
/// may be slanted, and where it meets the axis says nothing of the end; no input names one so —
/// over the suite's 7,380 ends, two per call, the two readings agree, and the census's two and the
/// ignored sweep's ten as well), or, where the name has no such plane, off the point's own statement
/// ([`stated_node`]: a corner of two walls along the axis that another cylinder ends) — while the cut heights, the face's rims and arcs read off their
/// planes where they cross this ruling, only decide which points are asked: wrong there, a touch
/// can be missed, never invented. No input yet where the cut changes the answer — an arc of the face
/// crossing the edge's line meets the two walls there too, and the arrangement makes that point a
/// vertex, so the edge already ends at it; asking a piece at a time keeps the question «does the
/// open segment meet the region» rather than leaning on that.
///
/// A piece of two cylinders' curve is a bound of the face, so an edge that meets it between its ends
/// is on the boundary there though the stretches on both sides of that point be outside, and is cut
/// there as at any other height.
///
/// `Err` is why it could not say, otherwise only where no piece answered `Inside` or `OnBoundary`: a
/// plane with no world statement (its silence or width), an end whose name has no plane across the
/// ruling and that has no statement of its own (`RingNaming`), a piece [`loop_parity`] cannot place,
/// checked arithmetic running out.
pub(crate) fn ruling_meets_lateral<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    def: &nacre_exact::Cylinder<N>,
    loops: &[LateralLoop<N>],
    at: [N; 3],
    ends: [NodeId; 2],
) -> Result<RingSide, RejectReason> {
    use nacre_exact::{NumDef, dot};
    let width = RejectReason::WitnessNotRational;
    let (o, m) = (def.origin(), def.dir());
    // The ruling's point, as an axis parameter: `m·(at − o) / m·m`.
    let at_base = (|| {
        let mm = dot(&m, &m)?;
        let d = nacre_exact::vec_sub(&at, &o)?;
        dot(&m, &d)?.checked_mul(&mm.recip()?)
    })()
    .ok_or(width)?;
    // Where plane class `c` crosses this ruling — a rim's, an arc's (a circle's and a section's
    // alike), or one an end is named by; `Ok(None)` for a plane along the axis, which crosses none.
    let on_ruling = |c: usize| -> Result<Option<N>, RejectReason> {
        let w = jd.world_rat(c).ok_or_else(|| jd.planes[c].world_absent())?;
        if nacre_exact::dot_sign(&[w[0].clone(), w[1].clone(), w[2].clone()], &m)
            == nacre_exact::Orient::Zero
        {
            return Ok(None);
        }
        nacre_exact::axis_param_of_plane(&w, &at, &m)
            .and_then(|t| at_base.checked_add(&t))
            .map(Some)
            .ok_or(width)
    };
    // A curve of the face crosses the ruling: its plane is not along the axis.
    let crossing = |c: usize| on_ruling(c)?.ok_or(RejectReason::CylinderStagesDisagree);
    let frame = nacre_exact::cylinder_pair::Frame::new(def);
    // An end's height: a plane of its name across the ruling meets it at the end.
    let z_of = |n: NodeId| -> Result<NumDef, RejectReason> {
        let mut why = RejectReason::RingNaming;
        for c in name_planes(jd, n) {
            match on_ruling(c) {
                Ok(Some(t)) => return Ok(t.stated()),
                Ok(None) => {}
                Err(e) => why = e,
            }
        }
        stated_node(jd, cyls, n)
            .map(|p| frame.ruling_of(&p).1)
            .ok_or(why)
    };
    let (a, b) = (z_of(ends[0])?, z_of(ends[1])?);
    let (lo, hi) = if a.cmp_value(&b).is_le() {
        (a, b)
    } else {
        (b, a)
    };
    let mut ts = vec![lo.clone(), hi.clone()];
    let mut boundary = false;
    for lp in loops {
        match lp {
            LateralLoop::Rim(c) => ts.push(crossing(*c)?.stated()),
            LateralLoop::Piece(piece) => {
                let on = frame.ruling_of(&at.clone().map(|x| x.stated())).0;
                for branch in &piece.branches {
                    // Met, not counted: an end of the branch is on it too.
                    if branch.over(&on)? == ArcSpan::Outside {
                        continue;
                    }
                    let z = piece
                        .pair
                        .height_on(branch.upper, &on)
                        .ok_or(RejectReason::CylinderStagesDisagree)?;
                    if z.cmp_value(&lo).is_gt() && z.cmp_value(&hi).is_lt() {
                        boundary = true;
                        ts.push(z);
                    }
                }
            }
            LateralLoop::Ring(edges) => {
                for e in edges {
                    if let Carrier::Arc(arc) = &e.carrier {
                        ts.push(crossing(arc.plane)?.stated());
                    }
                }
            }
        }
    }
    ts.retain(|t| t.cmp_value(&lo).is_ge() && t.cmp_value(&hi).is_le());
    ts.sort_by(|a, b| a.cmp_value(b));
    ts.dedup_by(|a, b| a.cmp_value(b).is_eq());
    let mut unread = None;
    for piece in ts.windows(2) {
        let read = NumDef::rational_between(&piece[0], &piece[1])
            .and_then(|mid| ruling_point_at(def, &at, N::of_rat(mid)))
            .ok_or(width)
            .and_then(|(rim, line, s)| {
                loop_parity(jd, def, loops, &ChartPoint::realized(rim, line, s))
            });
        match read {
            Ok(RingSide::Inside) => return Ok(RingSide::Inside),
            Ok(RingSide::OnBoundary) => boundary = true,
            Ok(RingSide::Outside) => {}
            Err(e) => unread = unread.or(Some(e)),
        }
    }
    match (boundary, unread) {
        (true, _) => Ok(RingSide::OnBoundary),
        (false, Some(e)) => Err(e),
        (false, None) => Ok(RingSide::Outside),
    }
}

/// **How an edge meets a lateral face** — [`segment_meets_lateral`]'s answer.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum EdgeOnLateral {
    /// The open segment does not meet the face's closed region.
    Clear,
    /// The segment runs along a ruling of the cylinder, and a piece of it is inside the face or on
    /// its boundary.
    AlongRuling,
    /// The segment's line meets the face at these points, strictly between the edge's ends: the
    /// roots of the line on the cylinder, named on the edge's two planes, each with where it lies —
    /// inside the face or on its boundary. Never empty. `unread` is why another root could not be
    /// placed, where one could not.
    AtRoots {
        roots: Vec<(NodeId, RingSide)>,
        unread: Option<RejectReason>,
    },
}

/// **Does the open segment `(u, v)` of the line `p ∩ w` meet the closed region of the lateral face
/// `loops` bound on cylinder `cyl`?** — the self-touch question for a straight edge and a lateral
/// face of one solid the edge does not bound, `p` and `w` the edge's two plane faces.
///
/// One question, read by how the line meets the cylinder. A line on the cylinder — one the gate
/// recorded (a [`crate::planes::SharedRuling`] of the two planes), or one the exact meet finds on
/// it — runs along a ruling and is asked piece by piece ([`ruling_meets_lateral`]). The line is read
/// with what the gate proved ([`lateral_line_meet`]): in a plane every lateral face lies beside it
/// meets none. Any other line meets the surface at its roots — two, or one for a tangent line — and a root counts when it lies strictly between the edge's ends (an end
/// on the face is the vertex's question, [`named_point_in_face`]) and on the face or its boundary
/// ([`loop_parity`]); the roots that count are the answer, so the caller can say which of them are
/// another question's. A line that misses the cylinder meets nothing.
///
/// `Err` is why it could not say, where no root counts: the gate's silence about a plane, a value
/// past `Rat`, an end the line does not pin (`RingNaming`), what an earlier stage settled (the
/// edge's two planes are one line's — `CylinderStagesDisagree`), a root the ends or the loops cannot
/// place. A root that cannot be read leaves the other one asked, and rides beside it.
pub(crate) fn segment_meets_lateral<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    cyl: usize,
    loops: &[LateralLoop<N>],
    [p, w]: [usize; 2],
    [u, v]: [NodeId; 2],
) -> Result<EdgeOnLateral, RejectReason> {
    use nacre_judge::cylinder::LineMeet;
    let cy = cyls.get(cyl).ok_or(RejectReason::CylinderStagesDisagree)?;
    let along = |at: [N; 3]| {
        ruling_meets_lateral(jd, cyls, &cy.def, loops, at, [u, v]).map(|side| match side {
            RingSide::Outside => EdgeOnLateral::Clear,
            RingSide::Inside | RingSide::OnBoundary => EdgeOnLateral::AlongRuling,
        })
    };
    if let Some(sr) = cy.shared_of(p, w) {
        return along(sr.at.clone());
    }
    let Some(meet) = lateral_line_meet(jd, cy, p, w) else {
        return Ok(EdgeOnLateral::Clear);
    };
    let roots = match meet {
        LineMeet::Pair(_) => vec![QuadRoot::Lo, QuadRoot::Hi],
        LineMeet::Tangent(..) => vec![QuadRoot::Double],
        LineMeet::Miss | LineMeet::AxisParallelMiss => return Ok(EdgeOnLateral::Clear),
        LineMeet::OnRuling(line) => return along(line.base()),
        LineMeet::Undecided => return Err(undecided_reason(cyls, &[p, w])),
        LineMeet::Wide | LineMeet::Overflow => return Err(RejectReason::WitnessNotRational),
        LineMeet::CoincidentPlanes | LineMeet::ParallelPlanes => {
            return Err(RejectReason::CylinderStagesDisagree);
        }
    };
    let pin = |n| end_on_line(jd, p, w, n).ok_or(RejectReason::RingNaming);
    let (hu, hv) = (pin(u)?, pin(v)?);
    let mut unread = None;
    let mut on_face = Vec::new();
    for root in roots {
        let at = NodeId::pierce(p, w, cyl, root);
        let here = PointOn::Pierce(at);
        let (Some(a), Some(b)) = (
            order_on(jd, cyls, p, w, hu, here),
            order_on(jd, cyls, p, w, here, hv),
        ) else {
            unread = unread.or(Some(undecided_reason(cyls, &[p, w])));
            continue;
        };
        // Strictly between the ends: the same nonzero order on both sides.
        if a == 0 || a != b {
            continue;
        }
        match point_on_cylinder(jd, cyls, at, &cy.def)
            .and_then(|x| loop_parity(jd, &cy.def, loops, &x))
        {
            Ok(side @ (RingSide::Inside | RingSide::OnBoundary)) => on_face.push((at, side)),
            Ok(RingSide::Outside) => {}
            Err(e) => unread = unread.or(Some(e)),
        }
    }
    match (on_face.is_empty(), unread) {
        (false, unread) => Ok(EdgeOnLateral::AtRoots {
            roots: on_face,
            unread,
        }),
        (true, Some(e)) => Err(e),
        (true, None) => Ok(EdgeOnLateral::Clear),
    }
}

/// A component as its faces, each boundary already carrying its edges' walls.
pub(crate) type ComponentFaces<N = nacre_exact::Rat> = Vec<CompFace<N>>;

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
pub(crate) fn named_point_in_face<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    n: NodeId,
    f: &CompFace<N>,
) -> Result<RingRead, BoolError> {
    // What keeps a point with no reading of its own from being placed — the gate's silence where
    // its name holds a class the gate passed silent, else a value past the rational vessel.
    let unstated = || RingRead::Cannot(Said::undecided(cyls, &name_planes(jd, n)));
    // The face's surface picks the reading, not the shape of its bound: a plane face can carry a
    // rim placeholder (`BoundEdges::Lateral` with no loops), which the loops would read as a
    // confident «outside».
    let q = match &f.surf {
        CompSurf::Plane(q) => *q,
        CompSurf::Cylinder(def) => {
            // A lateral face read with no lateral loops has no producer: the face reading settled
            // its bound's kind.
            let BoundEdges::Lateral(loops) = &f.outer else {
                return Err(reject(RejectReason::CylinderStagesDisagree));
            };
            // Width and the gate's silence are a reading's circumstance; anything else is an
            // earlier stage's fact broken, and raised.
            return match named_point_on_lateral(jd, cyls, n, def, loops) {
                Ok(side) => Ok(RingRead::At(side)),
                Err(RejectReason::WitnessNotRational) => Ok(RingRead::Cannot(Said::Unformed)),
                Err(RejectReason::CylinderGateUndecided) => Ok(RingRead::Cannot(Said::Silent)),
                Err(other) => Err(reject(other)),
            };
        }
    };
    let silent = crate::planes::silent_among(cyls, &name_planes(jd, n));
    // A ring by the point's rational coordinates, then by its rays, then — for a name holding a
    // silent class — by the ring's box; what none could say is named by the strongest cause.
    let ring_read = |r: &[RingEdge<N>]| -> Result<RingRead, BoolError> {
        let mut why = WitnessTally::default();
        // A point of two cylinders' curve, or a ring with one: the name casts no ray, and the ring
        // has no coordinates but stated ones.
        if is_pair_point(n) || ring_has_pair_point(r) {
            return match stated_node(jd, cyls, n) {
                Some(at) => stated_ring_side(jd, cyls, q, &at, r),
                None => Ok(unstated()),
            };
        }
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

pub(crate) fn point_in_component<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    query: [usize; 3],
    faces: &[CompFace<N>],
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

/// Where the ruling's point at axis parameter `t` is against the lateral face `loops` bound.
pub(crate) fn ruling_point_side<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    loops: &[LateralLoop<N>],
    at: &[N; 3],
    t: N,
) -> Result<RingSide, RejectReason> {
    let (rim, line, s) = ruling_point_at(def, at, t).ok_or(RejectReason::WitnessNotRational)?;
    loop_parity(jd, def, loops, &ChartPoint::realized(rim, line, s))
}
