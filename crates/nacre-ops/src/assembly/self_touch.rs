use super::*;
use crate::combinatorics::RingRead;
use crate::planes::WorldNum;
use nacre_exact::Num;
use nacre_geom::intersect::RingSide;
/// **What the tangency verdict needs, carried as one parameter** — the operation (the only thing
/// that decides `keep`), the stretches of tangent lines the gate's rows make
/// ([`tangent_stretches`]), and those of two cylinders the charts name. Empty for every boolean
/// without a tangency, which is almost all of
/// them.
#[derive(Clone, Copy)]
pub(crate) struct Tangencies<'a, N: Num = nacre_exact::Rat> {
    pub(crate) kind: BoolKind,
    pub(crate) stretches: &'a [TangentStretch<N>],
    /// The stretches two cylinders touch along where the result is the regions beyond the two
    /// surfaces alone, each side face running on ([`Pinch::LensAndFar`]). Known once the charts are
    /// walked, so empty before.
    pub(crate) sides: &'a [PieceName],
}

impl<'a, N: WorldNum> Tangencies<'a, N> {
    /// **The stretches along which the material falls apart under this operation, with how** — the
    /// one reading of a stretch under `kind`, which the arrangement asks to know where to draw a
    /// parting line (`WorkingCyl::parting`) and the verdict asks to judge ([`tangency_reject`]).
    pub(crate) fn pinches(&self) -> impl Iterator<Item = (&'a TangentStretch<N>, Pinch)> {
        let kind = self.kind;
        self.stretches
            .iter()
            .filter_map(move |t| Some((t, pinch(kind, &t.sectors)?)))
    }

    /// For the roads that assemble without a gate run (the band-road fixtures). The `kind` here
    /// is a placeholder, not a choice: with no stretch the verdict returns before reading it, which
    /// is why naming an operation at this one site is not the casework the rule forbids.
    #[cfg(test)]
    pub(crate) fn none() -> Self {
        Self {
            kind: BoolKind::Fuse,
            stretches: &[],
            sides: &[],
        }
    }
}

/// **A stretch of a tangent line round which the wall's plane and the cylinder are the only
/// surfaces** — the wall's class holds a face on each side of the line and the cylinder a face on
/// each side of it, whichever operand each is of. A valid solid meets a line with one face running
/// through it or two faces ending on it, so the four half-faces are all of both operands' there,
/// two apiece, and they say what the material is all round the line.
///
/// **No other piece of the line can hold a touch without an edge of the result on it.** Two opposite
/// regions kept alone have four half-faces in the result, two of the wall and two of the lateral,
/// and each is an operand's — so with the wall and the cylinder the only surfaces there the
/// operands hold all four. Where a third surface comes to the line, a half-face of it kept beside
/// them is an edge of the result, and the structure judges what meets on it: the self-touch check on
/// the edge and its ends, the shell guard where it is used four times.
///
/// **The gate's rows hold every half-face of a stretch**, though a row is written only for a wall
/// and a lateral of two solids: two apiece, each half-face of one solid is across the line's other
/// kind from one of the other's.
#[derive(Clone, Debug)]
pub(crate) struct TangentStretch<N: Num = nacre_exact::Rat> {
    pub(crate) wall: usize,
    pub(crate) cyl: usize,
    /// Closed, in the axis parameter.
    pub(crate) span: [nacre_exact::QuadVal<N>; 2],
    /// The regions round the line and who fills each, `(in_a, in_b)`: the wedge between the
    /// lateral and the plane on the line's `+τ` side ([`crate::planes::TangentReading::wall`]),
    /// the lens inside the cylinder, the wedge on the `−τ` side, the far side of the plane.
    pub(crate) sectors: [(bool, bool); 4],
}

/// **The stretches the gate's rows make** — a row says where its own wall face and its own lateral
/// face lie on each side of the line, and here the rows of one line are read together: cut at every
/// end of a half-face, a piece of the line holding all four halves is a stretch.
///
/// Nothing is dropped for being unread: a row the gate could not read refuses the boolean before
/// this, a width refuses here, and four half-faces that are no two valid solids' star are
/// [`RejectReason::CylinderGateUndecided`].
pub(crate) fn tangent_stretches<N: WorldNum>(
    rows: &[crate::planes::Tangency<N>],
) -> Result<Vec<TangentStretch<N>>, BoolError> {
    use crate::draft::{LineStar, Spoke};
    use core::cmp::Ordering;
    let mut out: Vec<TangentStretch<N>> = Vec::new();
    for (i, t) in rows.iter().enumerate() {
        let of_line = |r: &&crate::planes::Tangency<N>| r.wall == t.wall && r.cyl == t.cyl;
        if rows[..i].iter().any(|r| of_line(&r)) {
            continue;
        }
        let fail = |r| crate::reject_at(r, crate::RejectWhere::Point(t.reading.witness));
        let width = || fail(RejectReason::WitnessNotRational);
        // Counter-clockwise from the wall's `+τ` half, the lens side up.
        let mut halves: Vec<(usize, [nacre_exact::QuadVal<N>; 2], Spoke)> = Vec::new();
        for r in rows.iter().filter(of_line) {
            let lens = r.reading.lens_in_wall_solid;
            let boss = r.cyl_orient > 0;
            let ([wall_p, wall_m], [lateral_p, lateral_m]) = (&r.reading.wall, &r.reading.lateral);
            for (at, pieces, solid, material_ccw) in [
                (0, wall_p, r.wall_solid, lens),
                (1, lateral_p, r.cyl_solid, boss),
                (2, lateral_m, r.cyl_solid, !boss),
                (3, wall_m, r.wall_solid, !lens),
            ] {
                let spoke = Spoke {
                    solid,
                    material_ccw,
                };
                halves.extend(pieces.iter().map(|p| (at, p.clone(), spoke)));
            }
        }
        let mut cuts: Vec<nacre_exact::QuadVal<N>> = Vec::new();
        for x in halves.iter().flat_map(|(_, p, _)| p) {
            let mut at = Some(cuts.len());
            for (i, c) in cuts.iter().enumerate() {
                match x.cmp_value(c).ok_or_else(width)? {
                    Ordering::Greater => {}
                    Ordering::Equal => at = None,
                    Ordering::Less => at = at.map(|a| a.min(i)),
                }
            }
            if let Some(at) = at {
                cuts.insert(at, x.clone());
            }
        }
        for w in cuts.windows(2) {
            // One half-face is in several rows — once per face across the line.
            let mut spokes: [Vec<Spoke>; 4] = Default::default();
            for (at, p, s) in &halves {
                let lo = p[0].cmp_value(&w[0]).ok_or_else(width)?;
                let hi = w[1].cmp_value(&p[1]).ok_or_else(width)?;
                if lo.is_le() && hi.is_le() && !spokes[*at].contains(s) {
                    spokes[*at].push(*s);
                }
            }
            if spokes.iter().any(Vec::is_empty) {
                continue;
            }
            // A solid's lateral runs through the line where one face of it does: two lateral faces
            // of one solid on one cylinder share no edge (`push_edge` refuses an edge whose two
            // carriers are one cylinder). The knife is drawn by it, face by face
            // (`WorkingCyl::through`). Ends that do not compare deny nothing here.
            debug_assert!(
                [crate::planes::SolidSide::A, crate::planes::SolidSide::B]
                    .into_iter()
                    .all(|solid| {
                        let over = |pieces: &[[nacre_exact::QuadVal<N>; 2]]| {
                            pieces.iter().any(|p| {
                                p[0].cmp_value(&w[0]).is_none_or(Ordering::is_le)
                                    && w[1].cmp_value(&p[1]).is_none_or(Ordering::is_le)
                            })
                        };
                        let held = |at: usize| spokes[at].iter().any(|s| s.solid == solid);
                        !(held(1) && held(2))
                            || rows.iter().filter(of_line).any(|r| {
                                r.cyl_solid == solid && r.reading.lateral.iter().all(|p| over(p))
                            })
                    }),
                "a solid runs through the line where one of its faces does"
            );
            let sectors = LineStar::sectors_of(&spokes.concat())
                .and_then(|v| <[(bool, bool); 4]>::try_from(v).ok())
                .ok_or_else(|| fail(RejectReason::CylinderGateUndecided))?;
            out.push(TangentStretch {
                wall: t.wall,
                cyl: t.cyl,
                span: [w[0].clone(), w[1].clone()],
                sectors,
            });
        }
    }
    Ok(out)
}

/// **The shape the material near a tangent line falls into, when it falls apart** — [`pinch`]'s
/// answer, one variant per pair of opposite regions kept alone. Two surfaces touch along the line: a
/// wall and a cylinder, or two cylinders.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Pinch {
    /// The two wedges between the surfaces, which cannot reach each other.
    Wedges,
    /// The region beyond each surface, away from the other — of a wall and a cylinder the lens inside
    /// the cylinder and the far side of the wall — which meet only on the line.
    LensAndFar,
}

/// **Does the material near a tangent line fall into more than one piece, and which?** — the four
/// regions and their four adjacencies, of the sectors a stretch holds ([`TangentStretch::sectors`]) or
/// a chart reads beside another cylinder (`Chart::touch_pinch`): a wedge, the region beyond one
/// surface, the other wedge, the region beyond the other.
///
/// **The operation enters here and only here.** The wedges each touch the region beyond a surface
/// across that surface; the wedges meet each other, and the two regions beyond, along
/// the line itself and nowhere else. So the kept regions fall apart exactly as the two [`Pinch`]
/// variants say.
///
/// **The two wedges are read apart.** Where one operand's wall runs through the line and the
/// other's lateral does, both wedges are the same material; where each operand ends on the line —
/// a wall half and a lateral half apiece — they need not be.
pub(crate) fn pinch(kind: BoolKind, sectors: &[(bool, bool); 4]) -> Option<Pinch> {
    // Of a wall and a cylinder: the wedge on the wall's `+τ` side, the lens, the other wedge, the far
    // side.
    match sectors.map(|(a, b)| crate::draft::keep(kind, a, b)) {
        [true, false, true, false] => Some(Pinch::Wedges),
        [false, true, false, true] => Some(Pinch::LensAndFar),
        _ => None,
    }
}

/// **A tangency pinches the result when the material it leaves is two lumps that meet only along
/// the line — and both lumps end up in one solid.**
///
/// **Two lumps is not yet a defect.** A boss tangent to a wall *from outside* leaves the lens and
/// the far side, and the honest answer is **two solids touching along a line**, which the engine
/// produces (`Ok(2)`, `validate` clean, and it meshes). What makes it a defect is the two lumps
/// landing in **one** body — and the [`Pinch`] says how to read that:
///
/// - **The wedges** are both bounded by the wall and by the lateral. The arrangement draws the line
///   as an edge where it can (`WorkingCyl::parting` — the wall's knife and the chart's tangent
///   station), and an edge on the line is the structure's to judge: two uses of it in each of two
///   bodies, or four in one. Where the result has no edge on the
///   line over the whole stretch ([`line_is_an_edge`]) — the knife could not be an edge: it ends
///   inside the wall face, and the material passes round its end — one face still ties the wedges
///   into one component of the result, and the
///   verdict refuses. The knife runs wherever the lateral runs through the line
///   (`WorkingCyl::through`); a face that reading misses declines the trace instead.
/// - **The lens and the far side** are bounded one by the lateral and one by the wall, so no face
///   ties them and no edge is drawn: they are in one body exactly where the lateral face on the
///   stretch and the wall face on it are ([`one_body`]). That is the operands' doing elsewhere — a
///   boss standing in a notch, tangent to the notch's wall and overlapping the block beside it, or
///   a body round the line on three sides less the wedge between — and nothing else in the kernel
///   sees it. (Bodies are face components, each face joined round its boundary curves with the next
///   face on its material side.)
///
/// The ground is every stretch round which there is no other surface ([`TangentStretch`]).
///
/// **Two cylinders that touch along a line** come with the regions read already: the charts cut both
/// side faces where the wedges are kept alone — the line is then an edge over the whole stretch, and
/// the shell guard counts its uses — and name the stretches of the other shape
/// ([`Tangencies::sides`]), which have no edge either and are asked the same question.
pub(super) fn tangency_reject<N: WorldNum>(
    tg: &Tangencies<'_, N>,
    group_of: &[usize],
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    faces: &[LocalFace],
) -> Result<(), BoolError> {
    let touch = RejectReason::SelfTouchingResult;
    for (t, shape) in tg.pinches() {
        let together = match shape {
            Pinch::Wedges => !line_is_an_edge(jd, cyls, faces, t)?,
            Pinch::LensAndFar => {
                let classes = [ClassIx::Plane(t.wall), ClassIx::Cyl(t.cyl)];
                let at = || StretchPoint::of(jd, cyls, t);
                one_body(jd, cyls, faces, group_of, classes, at)?
            }
        };
        if together {
            return Err(refused_at(StretchPoint::of(jd, cyls, t), touch));
        }
    }
    for &name in tg.sides {
        let classes = name.cyls().map(ClassIx::Cyl);
        if one_body(jd, cyls, faces, group_of, classes, || {
            SidesPoint::of(cyls, name)
        })? {
            return Err(refused_at::<N>(SidesPoint::of(cyls, name), touch));
        }
    }
    Ok(())
}

/// **A point inside a stretch two faces touch along** — asked which faces of the two surfaces lie on
/// the stretch, and the witness of the refusals there.
trait TouchPoint<N: Num = nacre_exact::Rat> {
    fn refuse(&self, reason: RejectReason) -> BoolError;

    /// Does the face, one of the two surfaces', hold the point inside it?
    fn in_face(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        cyls: &[crate::planes::WorkingCyl<N>],
        lf: &LocalFace,
    ) -> Result<bool, BoolError>;
}

/// The refusal `reason`, at the point where there is one.
fn refused_at<N: WorldNum>(at: Option<impl TouchPoint<N>>, reason: RejectReason) -> BoolError {
    at.map_or_else(|| reject(reason), |at| at.refuse(reason))
}

/// A rational point inside a stretch of a wall's tangent line. `None` where it does not fit `Rat`.
struct StretchPoint<N: Num = nacre_exact::Rat> {
    /// The line's point at axis parameter `0`.
    foot: [N; 3],
    height: N,
    at: [N; 3],
}

impl<N: WorldNum> StretchPoint<N> {
    fn of(
        jd: &Judge<'_, WorkingPlane<N>>,
        cyls: &[crate::planes::WorkingCyl<N>],
        t: &TangentStretch<N>,
    ) -> Option<Self> {
        let def = &cyls[t.cyl].def;
        let foot = crate::planes::tangent_point(&jd.world_rat(t.wall)?, def)?;
        let [lo, hi] = t.span.each_ref().map(nacre_exact::NumDef::from);
        let height = N::of_rat(nacre_exact::NumDef::rational_between(&lo, &hi)?);
        let step = nacre_exact::vec_scale(&def.dir(), &height)?;
        let at = nacre_exact::vec_add(&foot, &step)?;
        Some(Self { foot, height, at })
    }
}

impl<N: WorldNum> TouchPoint<N> for StretchPoint<N> {
    fn refuse(&self, reason: RejectReason) -> BoolError {
        let at = Point3::from_array(self.at.clone().map(|x| x.to_f64()));
        crate::reject_at(reason, crate::RejectWhere::Point(at))
    }

    fn in_face(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        cyls: &[crate::planes::WorkingCyl<N>],
        lf: &LocalFace,
    ) -> Result<bool, BoolError> {
        use combinatorics::{BoundEdges, Said};
        // A face's edge may touch the open stretch at a point without the face ending there — a
        // round hole in the wall, tangent to the line — and this may be that point: then the face
        // is not read here, whichever of the two it is.
        let grazed = || self.refuse(Said::Abstain.reason());
        let cf = super::grouping::comp_face(jd, cyls, lf)?;
        match (lf.surf, &cf.outer) {
            (ClassIx::Plane(q), _) => {
                match combinatorics::rational_point_in_face(jd, cyls, q, &self.at, &cf)? {
                    Said::In => Ok(true),
                    Said::Out => Ok(false),
                    why => Err(self.refuse(why.reason())),
                }
            }
            (ClassIx::Cyl(k), BoundEdges::Lateral(loops)) => {
                let def = &cyls[k].def;
                match combinatorics::ruling_point_side(
                    jd,
                    def,
                    loops,
                    &self.foot,
                    self.height.clone(),
                )
                .map_err(|r| self.refuse(r))?
                {
                    RingSide::Inside => Ok(true),
                    RingSide::Outside => Ok(false),
                    RingSide::OnBoundary => Err(grazed()),
                }
            }
            (ClassIx::Cyl(_), _) => Err(self.refuse(RejectReason::CylinderStagesDisagree)),
        }
    }
}

/// **A point inside a stretch two cylinders touch along**: the line's own, which may stand on
/// irrational coordinates, at a rational height. `None` where no `Rat` lies between the ends.
struct SidesPoint([nacre_exact::NumDef; 3]);

impl SidesPoint {
    fn of<N: WorldNum>(cyls: &[crate::planes::WorkingCyl<N>], name: PieceName) -> Option<Self> {
        let [low, _] = name.cyls();
        let (_, piece) = cyls[low].piece_named(name)?;
        let up = piece.run.upright()?;
        let [lo, hi] = &up.heights;
        let height = nacre_exact::NumDef::rational_between(lo, hi)?;
        let frame = nacre_exact::cylinder_pair::Frame::new(&cyls[low].def);
        Some(Self(frame.point(&up.at, &height.into())))
    }
}

impl<N: WorldNum> TouchPoint<N> for SidesPoint {
    fn refuse(&self, reason: RejectReason) -> BoolError {
        match self.0.each_ref().map(nacre_exact::NumDef::nearest_f64) {
            [Some(x), Some(y), Some(z)] => {
                let at = Point3::from_array([x, y, z]);
                crate::reject_at(reason, crate::RejectWhere::Point(at))
            }
            _ => reject(reason),
        }
    }

    fn in_face(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        cyls: &[crate::planes::WorkingCyl<N>],
        lf: &LocalFace,
    ) -> Result<bool, BoolError> {
        use combinatorics::{BoundEdges, Said, StatedPoint};
        let cf = super::grouping::comp_face(jd, cyls, lf)?;
        let (ClassIx::Cyl(k), BoundEdges::Lateral(loops)) = (lf.surf, &cf.outer) else {
            return Err(TouchPoint::<N>::refuse(
                self,
                RejectReason::CylinderStagesDisagree,
            ));
        };
        let def = &cyls[k].def;
        let frame = nacre_exact::cylinder_pair::Frame::new(def);
        let at = StatedPoint::new(def, &frame, &self.0);
        match combinatorics::loop_parity(jd, def, loops, &at)
            .map_err(|r| TouchPoint::<N>::refuse(self, r))?
        {
            RingSide::Inside => Ok(true),
            RingSide::Outside => Ok(false),
            // A bound that comes to the line inside the stretch is a third surface's, and the pair rule
            // refuses it before: a net over that.
            RingSide::OnBoundary => Err(TouchPoint::<N>::refuse(self, Said::Abstain.reason())),
        }
    }
}

/// **Are the faces of the two surfaces on the stretch faces of one body?** — the result has one
/// face of each there, since [`Pinch::LensAndFar`] keeps the material on one side of each
/// surface all along it.
///
/// Which faces of the two classes they are matters only where the classes' faces are of several
/// bodies, some of them shared: only then is the point made and asked of the faces, since where it
/// cannot be made the answer may not need it. A face that cannot be
/// read stays a candidate, and refuses by its own name where the answer hangs on it.
fn one_body<P: TouchPoint<N>, N: Num>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    faces: &[LocalFace],
    group_of: &[usize],
    classes: [ClassIx; 2],
    point: impl FnOnce() -> Option<P>,
) -> Result<bool, BoolError> {
    let mut on = classes.map(|surf| -> Vec<usize> {
        (0..faces.len())
            .filter(|&i| faces[i].surf == surf)
            .collect()
    });
    let settled = |[one, two]: &[Vec<usize>; 2]| -> Option<bool> {
        let mut same = one
            .iter()
            .flat_map(|&f| two.iter().map(move |&g| group_of[f] == group_of[g]));
        let first = same.next()?;
        same.all(|s| s == first).then_some(first)
    };
    if let Some(one) = settled(&on) {
        return Ok(one);
    }
    let at = point().ok_or_else(|| reject(RejectReason::WitnessNotRational))?;
    let mut unread = [None; 2];
    for (side, unread) in on.iter_mut().zip(&mut unread) {
        let mut left = Vec::new();
        for &i in side.iter() {
            match at.in_face(jd, cyls, &faces[i]) {
                Ok(true) => {
                    (left, *unread) = (vec![i], None);
                    break;
                }
                Ok(false) => {}
                Err(e) => {
                    unread.get_or_insert(e);
                    left.push(i);
                }
            }
        }
        *side = left;
    }
    settled(&on).ok_or_else(|| {
        // Every face read and none on the stretch: the result lost a face its operands put there.
        let [one, two] = unread;
        one.or(two)
            .unwrap_or_else(|| at.refuse(RejectReason::CylinderStagesDisagree))
    })
}

/// **Does the result have an edge on the tangent line over the whole of the stretch?** — the
/// line's edges both the wall's faces and the lateral end on ([`edges_on_line`]), their ends read
/// as heights on the axis ([`combinatorics::axis_param_on_cylinder`]), covering it
/// ([`crate::planes::pieces_cover`]). Where the edges read leave the stretch open and an end could
/// not be read or compared, the answer hangs on that end: refused as width, the name the
/// chart gives the same end (`tangent_ends`). Read off the result, after the cleaning pass, not off
/// what the arrangement drew: a knife the wall's class carried is no edge of its faces where it ends
/// inside one.
fn line_is_an_edge<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    faces: &[LocalFace],
    t: &TangentStretch<N>,
) -> Result<bool, BoolError> {
    let def = &cyls[t.cyl].def;
    let height = |n| combinatorics::axis_param_on_cylinder(jd, cyls, n, def);
    let mut spans: Vec<[crate::planes::AxisParam<N>; 2]> = Vec::new();
    let mut unread = false;
    for [a, b] in edges_on_line(faces, t.wall, t.cyl) {
        let ends = height(a).zip(height(b));
        match ends.and_then(|(a, b)| Some((a.cmp_value(&b)?, a, b))) {
            Some((core::cmp::Ordering::Greater, a, b)) => spans.push([b, a]),
            Some((_, a, b)) => spans.push([a, b]),
            None => unread = true,
        }
    }
    match crate::planes::pieces_cover(spans, std::slice::from_ref(&t.span)) {
        Some(true) => Ok(true),
        Some(false) if !unread => Ok(false),
        _ => {
            let width = RejectReason::WitnessNotRational;
            Err(refused_at(StretchPoint::of(jd, cyls, t), width))
        }
    }
}

/// **The edges of the result on `cyl`'s tangent ruling in `wall`'s plane that the wall's faces and
/// the lateral both end on** — a wall face's `Wall::Ruling` of side `0` on `cyl`, kept where a face
/// on `cyl` has the same edge ([`NodeEdge::of`], the key the coplanar merge and the component join
/// read an edge by). Both, because either face ties the wedges into one component where it runs on
/// across the line: a wall edge with the lateral running through it is no parting, and the merge
/// that would join the wall's cells there abstains on shapes it cannot read and emits them as they
/// came (`unify_coplanar_faces`).
fn edges_on_line(faces: &[LocalFace], wall: usize, cyl: usize) -> Vec<[NodeId; 2]> {
    let lateral: HashSet<NodeEdge> = faces
        .iter()
        .filter(|lf| lf.surf == ClassIx::Cyl(cyl))
        .flat_map(LocalFace::poly_rings)
        .flat_map(|r| (0..r.nodes.len()).map(move |i| NodeEdge::of(r, i)))
        .collect();
    let mut out = Vec::new();
    for lf in faces.iter().filter(|lf| lf.surf == ClassIx::Plane(wall)) {
        for r in lf.poly_rings() {
            let n = r.nodes.len();
            for i in 0..n {
                if matches!(r.walls[i], Wall::Ruling { cyl: c, side: 0, .. } if c == cyl)
                    && lateral.contains(&NodeEdge::of(r, i))
                {
                    out.push([r.nodes[i], r.nodes[(i + 1) % n]]);
                }
            }
        }
    }
    out
}

/// Push the reconstructed result and supersede the inputs.
///
/// **The operands retire in exactly one place, and it is after the result is accepted.** Copied
/// into each arm that produces solids, every reject would have to know whether it stands before or
/// after its arm's copy; in one place, "a reject leaves the model alone" is true of the *shape* of
/// this function rather than of where the rejects happen to sit. [`reconstruct`](fn@reconstruct)
/// does the work and never touches the live set.
#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_fuse_cut<N: WorldNum>(
    model: &mut Model,
    a: Handle<Solid>,
    b: Handle<Solid>,
    jd: &Judge<'_, WorkingPlane<N>>,
    seam: &[SeamVertex],
    faces: &[LocalFace],
    cyls: &[crate::planes::WorkingCyl<N>],
    rims: &crate::draft::HeldRims,
    tangencies: Tangencies<'_, N>,
    memo: &mut crate::realize::PlaneMemo,
) -> Result<Vec<Handle<Solid>>, BoolError> {
    let out = reconstruct(model, jd, seam, faces, cyls, rims, tangencies, memo)?;
    model.supersede_live(&[a, b]);
    Ok(out)
}

/// **A solid whose surface touches itself is not a solid.**
///
/// The proposition: *an edge of this solid meets the closed region of one of this same solid's
/// faces it does not bound at a point that is no vertex — inside the face, or where it touches a
/// curved bound — or a vertex of it lies on the closed region of one it does not bound.* An
/// embedded boundary cannot do that — the surface would occupy the same points twice — so a result
/// that does is refused rather than returned. The unit is the **result solid**, outer shell
/// and cavities together: a wedge cut whose tip lands on the far wall touches its own cavity, and
/// asking the question per component would miss exactly that.
///
/// **Three sieves, cheapest first**, because the exact question is the expensive one:
///
/// 1. **Which faces are near** — a box per face against the edge's box (its two ends' reach),
///    the faces filed in a grid over their boxes ([`FaceGrid`]). Over the perf folds, 666,653
///    pairs.
/// 2. **Which of those lie under the edge** — both ends exactly on the face's plane
///    (`side_of`), 1,583 of those pairs. Not the planes the two ends' **names** share: a name
///    carries three of the planes through its point, and where three planes hold the edge's line (a
///    pencil) it carries two of them, which two decided by class order — that is, by operand
///    order, and an edge resting on the other operand's face went unasked in one of the two.
/// 3. The exact test, on what is left: [`combinatorics::segment_meets_face`] — **the open segment**,
///    not its endpoints. The endpoints alone miss the shape that motivated this: a cut taken all the
///    way *through* leaves a contact line whose ends sit on the face's ring while its middle crosses
///    the interior, and a point test reads both ends as "on the boundary, not inside" and passes a
///    body that cannot exist (measured: `Ok(n=1)`, volume exact, `validate` silent). An end a
///    cylinder made is asked like a three-plane one — that test pins both kinds on the line — so a
///    lateral's own ruling edge, where the lateral ends on a flat face of the solid, is asked against
///    the solid's other plane faces like any straight edge. A face bounded by a circle — a cap
///    disk — is asked like any other. The test reads the face's **closed** region where no vertex
///    stands: a line tangent to a circle or an arc of the face's bounds touches it there, the shape
///    of an edge lying on a cap's plane tangent to its rim (measured before the test read it:
///    `Ok(n=1)`, volume exact, `validate` silent). A polygon bound is touched at no such point — a
///    line through a point inside one of its sides runs along it or enters the face, and one through
///    a corner meets a vertex, the point arm's to ask.
///
/// **One judge, not two.** The endpoint test is *subsumed* — an endpoint strictly inside puts that
/// end in an inside stretch of the line, so the segment test answers it too. Measured across the
/// corpus on edges with three-plane ends: 1,696 candidate pairs, the two verdicts agreed on every
/// one, and no pair was undecidable. Keeping both would answer the same question in two places.
///
/// **The boxes hold where the truth can be, so they can only over-keep.** They are built from
/// realized `f64` coordinates, which are rounded; a box used to *reject* a candidate before an
/// exact test must therefore be conservative, or a real self-contact is dropped in silence. Each
/// vertex contributes its reach ([`crate::planes::cache_reach`]) — the interval its cache proves
/// the truth lies in — so the box holds the true face, and a query asks whether the endpoint's
/// reach meets it. The case this protects is not hypothetical: the wedge that motivated this check
/// touches at exactly `x = 1`, which is a face of its own box.
///
/// A face's bounds — its rings and its circles (`comp_face`) — are read **lazily and once per
/// face**: `Ring::edges` spends an exact predicate per node, and building them for every result
/// face is the same unconditional cost that put 12x on the star when the void label did it.
///
/// **The named-point arm** asks the points the record of two cylinders names, vertices of the result
/// or not: one inside a face of the solid that another face has too is a touch. It alone sees a
/// cap's rim that touches the body's own side face at one point: no vertex stands there, and the
/// counts, `validate`, the volume and the mesh are all right.
///
/// **The lateral arms** ask the same proposition of a **lateral** face: a vertex of the solid on
/// its closed region ([`combinatorics::named_point_in_face`]'s lateral reading) and a straight
/// edge meeting it away from the edge's ends ([`combinatorics::segment_meets_lateral`]) — along a
/// ruling of the cylinder, one the gate recorded or one the exact meet finds on it (asked by
/// [`combinatorics::ruling_meets_lateral`]), or at the roots of the edge's line on the cylinder. The
/// shapes they refuse are ones no other guard can see — each one body whose counts, `validate` and
/// volume are all right: a plate's bore with a wedge whose apex edge lies along the bore wall and
/// that crosses the hole into the plate beyond, a cylinder with a C-shaped prism touching it from
/// outside and running through it elsewhere, a corner resting on a boss's side, an edge tangent to
/// it. An edge meeting the lateral's boundary where a face it bounds shares that curve with the
/// lateral is that face's two bounds meeting, its pinch (`shares_a_curve`). A point of a tangent
/// line is a touch like any other: whether the tangency verdict ([`tangency_reject`]) also speaks
/// there depends on what the operation keeps beside the line, and a point it passes over would go
/// unasked. Two bodies touching there are two groups and are not asked; an edge of a lateral's own
/// rings bounds it and is not asked either — the line a lateral's own slit cut is such an edge, used
/// four times, and the edge-use guard names that shape (`closed_shell_reject`).
pub(super) fn self_touch_reject<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    pt: &NodeReach,
    groups: &[Vec<usize>],
    by_comp_lf: &[Vec<&LocalFace>],
) -> Result<(), BoolError> {
    // **The witness is the smallest offending edge, else the smallest offending vertex**, not
    // the first a hash map hands over — the rejection's `at` is a census key's neighbour and must
    // not move between runs. Only the rejecting path keeps scanning, so a result that builds pays
    // nothing for it.
    let mut found: Option<Touch> = None;
    let mut found_at = |e: Touch| {
        found = Some(found.map_or(e, |f| f.min(e)));
    };
    // **A proof beats a «cannot tell».** A candidate whose exact test cannot be formed (a ring
    // the walk cannot name, a ray it cannot cast) is held, not raised: the scan goes on, and a
    // self-touch found anywhere is the answer. Only a result with none raises the held error —
    // the one met at the smallest edge or vertex, so its kind does not follow the hash map's order
    // either.
    let mut held: Option<(Touch, BoolError)> = None;
    let mut hold = |e: Touch, err: BoolError| {
        if held.as_ref().is_none_or(|(k, _)| e < *k) {
            held = Some((e, err));
        }
    };
    for g in groups {
        // **The arms, one proposition** — "an edge or a vertex of this solid meets the closed
        // region of one of its own faces it does not bound" (a face's own bounds meeting each
        // other is `face_bounds_meet`'s, asked after this). The planar arm asks an edge of every
        // plane face, through boxes and exact plane membership; the point arm below asks a vertex
        // against every plane face; the lateral arms after it ask both of every lateral face. What
        // none asks abstains rather than pretends, each for a reason written down. An arc edge:
        // where it lies in a plane face the faces overlap in area (the coplanar merge's); where a
        // straight edge in the arc's own cap plane touches it, `split_circles` cut both there and
        // the point is a vertex the result check reads; and where it touches a face at a point no
        // vertex names, the face lies on a wall tangent along the ruling, and past the point the arc
        // ends its lateral at, all four half-faces are the result's: a stretch the tangency verdict
        // reads, with the two lumps in this body — or it is slanted to the axis — its plane touches
        // the arc's circle at that point, which the gate refuses for every circle a lateral's
        // boundary rides (`ObliqueCylinderCut`) unless the plane's faces stand apart from the
        // lateral, and this one does not: this leans on that. Where the face's bound is another cylinder's
        // arc, the point is a named point of the two cylinders' curve, and the named-point arm asks
        // it whether or not it is still a vertex. An edge along two
        // cylinders' curve is the same: where it meets a face it does not bound, that
        // point is on a plane class, so a named point the edge ends at, or on a third cylinder, whose
        // points on the curve are refused (`own_pairs::no_three`) — or, all three parallel, a length of
        // the edge, refused too where it is on a face of the third (`cyl_chart::events_of`). A vertex resting on
        // a rim: the arrangement cuts the rim's two faces at it, so it bounds both, and the result
        // check names the pinch (`NonManifoldVertex`). An edge
        // meeting a lateral's boundary where a face it bounds shares that curve with the lateral:
        // that face's two bounds meeting, its pinch (`shares_a_curve`). What a reading cannot place
        // is held, named by why it could not: on a plane face a node whose side of the face's plane
        // `node_side` cannot read (`unread`) and a vertex `named_point_in_face` cannot place; on a
        // lateral a vertex its lateral reading cannot place, an edge `segment_meets_lateral` cannot
        // read, and a root it leaves unread beside one it places.
        let all: Vec<&LocalFace> = g
            .iter()
            .flat_map(|&c| by_comp_lf[c].iter().copied())
            .collect();
        let faces: Vec<&LocalFace> = all
            .iter()
            .copied()
            .filter(|lf| matches!(lf.surf, ClassIx::Plane(_)))
            .collect();
        let laterals: Vec<(usize, &LocalFace)> = all
            .iter()
            .filter_map(|lf| match lf.surf {
                ClassIx::Cyl(k) => Some((k, *lf)),
                ClassIx::Plane(_) => None,
            })
            .collect();
        // One pass: which faces own each edge, and a box per face holding its vertices' reach and
        // its arcs' circles.
        let mut owners: HashMap<NodeEdge, Vec<usize>> = HashMap::new();
        let mut visits: Vec<(NodeId, usize)> = Vec::new();
        let mut boxes: Vec<([f64; 3], [f64; 3])> = Vec::with_capacity(faces.len());
        for (j, lf) in faces.iter().enumerate() {
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            let mut grow = |rl: [f64; 3], rh: [f64; 3]| {
                for k in 0..3 {
                    lo[k] = lo[k].min(rl[k]);
                    hi[k] = hi[k].max(rh[k]);
                }
            };
            // A circle bulges past every node, so a curved bound takes its whole circle's box — and
            // with no exact circle the box holds everything: a box with no proved bound must not
            // drop a candidate.
            let circle_box = |cyl: usize| {
                crate::planes::box_reach(cyls.get(cyl).and_then(|c| {
                    combinatorics::arc_box(jd, lf.surf.plane(), &c.def, crate::planes::Theta::Whole)
                }))
            };
            // A face bounded outside by a circle — a cap disk — has no ring to grow from; its
            // box is its circle's.
            if let Bound::Circle { cyl } = lf.outer {
                let (cl, ch) = circle_box(cyl);
                grow(cl, ch);
            }
            for r in rings_of(lf) {
                let k = r.nodes.len();
                for i in 0..k {
                    let u = r.nodes[i];
                    owners.entry(NodeEdge::of(r, i)).or_default().push(j);
                    visits.push((u, j));
                    if let Some(&(_, (rl, rh))) = pt.0.get(&u) {
                        grow(rl, rh);
                    }
                    // An arc bulges past its two ends: the box takes its whole circle's.
                    if let Wall::Arc { cyl, .. } = r.walls[i] {
                        let (cl, ch) = circle_box(cyl);
                        grow(cl, ch);
                    }
                }
            }
            boxes.push((lo, hi));
        }
        let grid = FaceGrid::new(&boxes);
        let mut near_buf = NearFaces::new(faces.len());
        // Which side of plane `q` node `n` lies on, `0` on it, `None` unread. Exact, asked afresh:
        // neither the answers nor the node's implicit point pay for a table (measured over the
        // perf folds: 932k distinct (node, plane) pairs of 1.33M asks; a table of implicit points,
        // to share a turned class's Cramer parts, cost more in hashing than it saved).
        let side = |n: NodeId, q: usize| node_side(jd, cyls, n, q);
        let mut read: HashMap<usize, combinatorics::CompFace<N>> = HashMap::new();
        'edges: for (key, own) in &owners {
            // An arc lies in a plane face only on its own circle's plane, where the face would
            // overlap the arc's own face in area — the coplanar merge's case, not a line contact.
            let NodeEdge::Line((u, v)) = *key else {
                continue;
            };
            let (el, eh) = pt.edge_reach([u, v]);
            for &j in near_buf.of(&grid, &boxes, el, eh) {
                if own.contains(&j) {
                    continue;
                }
                // **Which faces: the ones on whose plane both ends lie.** Not the planes the two
                // ends' names share — a name carries three of the planes through its point, and
                // where three planes hold the edge's line (a pencil) it carries two of them, which
                // two decided by class order, that is by operand order.
                let q = faces[j].surf.plane();
                // The line is `q ∩ w`, and `w` comes from **the edge's own two faces**, not
                // from the endpoint names and not from the ring's recorded wall. Both of those
                // fail, measured: an edge can lie on a pencil of three planes and the ring is
                // free to call it by any of them — including `q` itself — and where four planes
                // concur the endpoints' canonical triples need not share a second plane at all
                // (31 pairs in the rotation sweep). An edge's own plane faces give one, because
                // that is what the edge *is* — a lateral's ruling edge has one, the flat face it
                // ends on, and both its ends lie on `q` and on that plane.
                let Some(w2) = own.iter().map(|&o| faces[o].surf.plane()).find(|&x| x != q) else {
                    // Every plane face of the edge lies on `q`: face `j` holds the edge inside only
                    // where it overlaps that face in area — the coplanar merge's case.
                    continue;
                };
                // Off the plane where either end is proved off it; an end whose side cannot be
                // read leaves the question open, and it is held. The second end is asked only past
                // the first: the sieve's pairs are mostly off the plane at either end.
                let off = |s: Option<i8>| s.is_some_and(|s| s != 0);
                let su = side(u, q);
                if off(su) {
                    continue;
                }
                let sv = side(v, q);
                if off(sv) {
                    continue;
                }
                if su != Some(0) || sv != Some(0) {
                    hold(Touch::Edge([u, v]), unread(jd, cyls, &[u, v], &[q]));
                    continue;
                }
                if let std::collections::hash_map::Entry::Vacant(slot) = read.entry(j) {
                    match super::grouping::comp_face(jd, cyls, faces[j]) {
                        Ok(face) => {
                            slot.insert(face);
                        }
                        Err(err) => {
                            hold(Touch::Edge([u, v]), err);
                            continue;
                        }
                    }
                }
                match combinatorics::segment_meets_face(jd, cyls, q, w2, u, v, &read[&j]) {
                    Ok(true) => {
                        found_at(Touch::Edge([u, v]));
                        continue 'edges;
                    }
                    Ok(false) => {}
                    Err(err) => hold(Touch::Edge([u, v]), err),
                }
            }
        }
        // **The point arm** — a vertex of this solid on the closed region of one of its own plane
        // faces it does not bound: a corner of one part resting on a face of another part the body
        // joins elsewhere. No edge of it lies on that face, so the edges above never ask; inside the
        // face or on its boundary, the surface touches itself at that point. The faces are the
        // edges' sieve's: near the vertex's reach, its plane exactly through the vertex.
        //
        // `OnBoundary` counts: a vertex on another face's ring where it is no node of it touches
        // there whether the arrangement split one of the two faces at it (the edge-use guard would
        // name the open shell further on) or neither (the counts close and nothing else sees it).
        // The cost: a producer's T-junction — a node one face lists and its neighbour across the
        // edge does not — would read here as a self-touch, `Impossible` where `SuspectedDefect` is
        // the truth; the suite holds no such vertex, three-plane or pierce-named (measured).
        //
        // Every vertex of a plane face is asked, whatever kind its name is: a point the alias table
        // knows on a cylinder's surface — a three-plane corner there included — is represented by its
        // pierce name (`Aliases::rep_rank`), and filtering on the name's kind let such a corner
        // pressing a face of its own body through. The reading is `named_point_in_face`'s; what it
        // cannot read is held.
        //
        // A point of two or more cylinders on a plane class is among them where it is still a corner
        // of a plane face, and the named-point arm below asks it either way. One the curve crosses
        // itself at with no plane class through it is on side faces alone, so it is not, here or in
        // the lateral arms, and there is nothing to ask: no flat face is there, and a third side face
        // there is refused before a class is traced (`own_pairs::no_three`).
        visits.sort_unstable();
        for at in visits.chunk_by(|x, y| x.0 == y.0) {
            let n = at[0].0;
            let mine = |j: usize| at.binary_search(&(n, j)).is_ok();
            let (nl, nh) = pt.reach(n);
            for &j in near_buf.of(&grid, &boxes, nl, nh) {
                if mine(j) {
                    continue;
                }
                let q = faces[j].surf.plane();
                match side(n, q) {
                    Some(0) => {}
                    Some(_) => continue,
                    None => {
                        hold(Touch::Point(n), unread(jd, cyls, &[n], &[q]));
                        continue;
                    }
                }
                if let std::collections::hash_map::Entry::Vacant(slot) = read.entry(j) {
                    match super::grouping::comp_face(jd, cyls, faces[j]) {
                        Ok(face) => {
                            slot.insert(face);
                        }
                        Err(err) => {
                            hold(Touch::Point(n), err);
                            continue;
                        }
                    }
                }
                match combinatorics::named_point_in_face(jd, cyls, n, &read[&j]) {
                    Ok(RingRead::At(RingSide::Inside | RingSide::OnBoundary)) => {
                        found_at(Touch::Point(n));
                        break;
                    }
                    Ok(RingRead::At(RingSide::Outside)) => {}
                    Ok(RingRead::Cannot(why)) => hold(Touch::Point(n), reject(why.reason())),
                    Err(err) => hold(Touch::Point(n), err),
                }
            }
        }
        // **The lateral arms** — the same proposition asked of each lateral face of this solid:
        // a vertex it does not bound on its closed region, and a straight edge (two plane faces,
        // so it bounds no lateral) meeting that region away from its ends. The readings are
        // `named_point_in_face`'s lateral arm and `segment_meets_lateral` — the second reads an
        // edge along a ruling of the cylinder as the ruling question
        // ([`combinatorics::ruling_meets_lateral`]), any other line at its roots; an edge of the
        // lateral's own rings bounds it and is not asked. An edge meeting the
        // lateral's boundary where a face it bounds shares that curve is asked nothing here: the
        // point is that face's two bounds meeting (`shares_a_curve`). A lateral face whose
        // bounds the road cannot read holds its failure for the candidates those bounds decide —
        // a point on the cylinder's surface, an edge whose line meets it — as the planar arms hold
        // theirs past their plane test; and what a reading cannot answer is held by its cause (the
        // arms' comment above). The bounds are read at the first candidate past the sieve,
        // which is the lateral's box: the hull of the whole circles its bounds lie on, which holds
        // the face; with no exact circle, or a bound that is on none, it holds everything.
        if laterals.is_empty() {
            continue;
        }
        // **The named-point arm** — a face that has the point and no corner there has it inside, and
        // then no other face of the solid has it, or inside one of its edges, and then the edge's other
        // face alone does. More faces than that is the boundary touching itself. A point of two or
        // more cylinders may be no vertex: a rim that only touches the other side there runs smoothly
        // through it, and the clean-up joined its two arcs. The operation's table names it all the
        // same, so it is asked of the faces on its surfaces — the cylinders and the plane classes its
        // row says. A point no plane class holds is where the curve crosses itself, always cut, or the
        // point a closed piece is given, no contact.
        //
        // **A surface with a face the point is a corner of is not read**: that face has the point, and
        // no other face there has it inside, the result's faces on one class being cells of that
        // class's one arrangement. Reading them all the same takes a plate of 80 holes with a groove
        // across them from 2.8 s to 4.9.
        //
        // **Why an edge that has it inside is one edge**: two edges of one pair of surfaces run on one
        // curve, and pass a point of it once — but where the curve crosses itself, which is a corner.
        // Two edges of other pairs that touch there have three surfaces or more. Where every face that
        // has the point has it as a corner, the faces round it are `NonManifoldVertex`'s to count.
        let points = jd.shared_points();
        let corners: std::collections::HashSet<(NodeId, ClassIx)> = if points.is_empty() {
            std::collections::HashSet::new()
        } else {
            let of =
                |lf| rings_of(lf).flat_map(move |r| r.nodes.iter().map(move |&n| (n, lf.surf)));
            all.iter().flat_map(|lf| of(lf)).collect()
        };
        for (id, p) in points.iter().enumerate() {
            if p.planes.is_empty() {
                continue;
            }
            let n = NodeId::pair_point(id);
            let (mut held_by, mut inside, mut smooth) = (0, false, false);
            let sides = p.on.iter().map(|&k| ClassIx::Cyl(k));
            for surf in sides.chain(p.planes.iter().map(|&q| ClassIx::Plane(q))) {
                if corners.contains(&(n, surf)) {
                    held_by += 1;
                    continue;
                }
                for lf in all.iter().filter(|lf| lf.surf == surf) {
                    let at = super::grouping::comp_face(jd, cyls, lf)
                        .and_then(|cf| combinatorics::named_point_in_face(jd, cyls, n, &cf));
                    match at {
                        Ok(RingRead::At(at)) => {
                            held_by += usize::from(at != RingSide::Outside);
                            inside |= at == RingSide::Inside;
                            smooth |= at == RingSide::OnBoundary;
                        }
                        Ok(RingRead::Cannot(why)) => {
                            hold(Touch::Point(n), reject(why.reason()));
                        }
                        Err(err) => hold(Touch::Point(n), err),
                    }
                }
            }
            if inside && held_by > 1 || smooth && held_by > 2 {
                found_at(Touch::Point(n));
            }
        }
        let mut nodes: Vec<NodeId> = visits.iter().map(|&(n, _)| n).collect();
        nodes.sort_unstable();
        nodes.dedup();
        for &(k, lf) in &laterals {
            let mut cf: Option<Result<combinatorics::CompFace<N>, BoolError>> = None;
            let (mut bl, mut bh) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            let mut grow = |plane: usize, cyl: usize| {
                let (cl, ch) = crate::planes::box_reach(cyls.get(cyl).and_then(|c| {
                    combinatorics::arc_box(jd, plane, &c.def, crate::planes::Theta::Whole)
                }));
                for i in 0..3 {
                    bl[i] = bl[i].min(cl[i]);
                    bh[i] = bh[i].max(ch[i]);
                }
            };
            let mut own: std::collections::HashSet<NodeId> = Default::default();
            let mut own_edges: std::collections::HashSet<NodeEdge> = Default::default();
            // The box is read off rims and rings. A piece of two cylinders' curve, closed or a
            // ring's, has none here, and a circle bound is a cap's, which no lateral carries — read
            // as a box that holds everything rather than one that drops a candidate.
            let mut unbounded = false;
            for b in std::iter::once(&lf.outer).chain(&lf.inner) {
                match b {
                    Bound::Rim { plane, .. } => grow(*plane, k),
                    Bound::Ring(r) => {
                        own.extend(r.nodes.iter().copied());
                        own_edges.extend((0..r.nodes.len()).map(|i| NodeEdge::of(r, i)));
                        for w in &r.walls {
                            match *w {
                                Wall::Arc { cyl, plane, .. } => grow(plane, cyl),
                                Wall::Piece { .. } => unbounded = true,
                                Wall::Plane(_) | Wall::Ruling { .. } => {}
                            }
                        }
                    }
                    Bound::Circle { .. } | Bound::Piece { .. } => unbounded = true,
                }
            }
            if unbounded {
                (bl, bh) = ([f64::NEG_INFINITY; 3], [f64::INFINITY; 3]);
            }
            let near =
                |(l, h): ([f64; 3], [f64; 3])| (0..3).all(|i| l[i] <= bh[i] && h[i] >= bl[i]);
            for &n in &nodes {
                if own.contains(&n) || !near(pt.reach(n)) {
                    continue;
                }
                let cf = match cf.get_or_insert_with(|| super::grouping::comp_face(jd, cyls, lf)) {
                    Ok(cf) => &*cf,
                    // Held only where the bounds decide: a point off the cylinder's surface is
                    // off the face whatever they are.
                    Err(err) => {
                        if !matches!(
                            combinatorics::named_point_in_disk(jd, cyls, n, &cyls[k].def),
                            Some(RingSide::Inside | RingSide::Outside)
                        ) {
                            hold(Touch::Point(n), *err);
                        }
                        continue;
                    }
                };
                match combinatorics::named_point_in_face(jd, cyls, n, cf) {
                    Ok(RingRead::At(RingSide::Inside | RingSide::OnBoundary)) => {}
                    Ok(RingRead::At(RingSide::Outside)) => continue,
                    Ok(RingRead::Cannot(why)) => {
                        hold(Touch::Point(n), reject(why.reason()));
                        continue;
                    }
                    Err(err) => {
                        hold(Touch::Point(n), err);
                        continue;
                    }
                }
                found_at(Touch::Point(n));
            }
            for (key, owned) in &owners {
                // An arc is no straight edge; an edge of two faces on one plane (or one face
                // passing it twice) has no line of two planes.
                let NodeEdge::Line((u, v)) = *key else {
                    continue;
                };
                let [f, h] = owned[..] else { continue };
                // An edge of the lateral's own rings bounds it: not this arm's question.
                if own_edges.contains(key) {
                    continue;
                }
                let w = [faces[f].surf.plane(), faces[h].surf.plane()];
                if w[0] == w[1] {
                    continue;
                }
                let (el, eh) = pt.edge_reach([u, v]);
                if !near((el, eh)) {
                    continue;
                }
                let loops = match cf.get_or_insert_with(|| super::grouping::comp_face(jd, cyls, lf))
                {
                    Ok(combinatorics::CompFace {
                        outer: combinatorics::BoundEdges::Lateral(loops),
                        ..
                    }) => &*loops,
                    // A lateral face read with no lateral loops has no producer: the face reading
                    // settled its bound's kind.
                    Ok(_) => {
                        hold(
                            Touch::Edge([u, v]),
                            reject(RejectReason::CylinderStagesDisagree),
                        );
                        continue;
                    }
                    // Held only where the bounds decide: a line that meets no lateral face of
                    // the cylinder, or misses the cylinder, meets none of them.
                    Err(err) => {
                        if !matches!(
                            combinatorics::lateral_line_meet(jd, &cyls[k], w[0], w[1]),
                            None | Some(
                                nacre_judge::cylinder::LineMeet::Miss
                                    | nacre_judge::cylinder::LineMeet::AxisParallelMiss
                            )
                        ) {
                            hold(Touch::Edge([u, v]), *err);
                        }
                        continue;
                    }
                };
                match combinatorics::segment_meets_lateral(jd, cyls, k, loops, w, [u, v]) {
                    Ok(combinatorics::EdgeOnLateral::Clear) => {}
                    Ok(combinatorics::EdgeOnLateral::AlongRuling) => found_at(Touch::Edge([u, v])),
                    Ok(combinatorics::EdgeOnLateral::AtRoots {
                        roots,
                        unread: rest,
                    }) => {
                        for (_, on_lateral) in roots {
                            // On the lateral's boundary, where a face this edge bounds shares a
                            // curve with the lateral: that face's two bounds meeting, its pinch.
                            if on_lateral == RingSide::OnBoundary
                                && owned.iter().any(|&o| shares_a_curve(faces[o], lf, k))
                            {
                                continue;
                            }
                            found_at(Touch::Edge([u, v]));
                        }
                        if let Some(why) = rest {
                            hold(Touch::Edge([u, v]), reject(why));
                        }
                    }
                    Err(why) => hold(Touch::Edge([u, v]), reject(why)),
                }
            }
        }
    }
    if let Some(touch) = found {
        // The offending edge itself, as the witness — or the end the seam table realized — or the
        // offending vertex, or the named point that is none, which no table holds.
        let at = match touch {
            Touch::Edge(e) => pt.witness_segment(e),
            Touch::Point(n) => pt.witness_point(n).or_else(|| named_witness(jd, n)),
        };
        return Err(match at {
            Some(at) => crate::reject_at(RejectReason::SelfTouchingResult, at),
            None => reject(RejectReason::SelfTouchingResult),
        });
    }
    if let Some((_, err)) = held {
        return Err(err);
    }
    Ok(())
}

/// The witness a refusal names at a point of two cylinders' curve no table of the result's nodes
/// holds: its exact place, each coordinate the nearest `f64`.
fn named_witness<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    n: NodeId,
) -> Option<crate::RejectWhere> {
    let [x, y, z] = combinatorics::pair_point_at(jd, n)?;
    let at = [x.nearest_f64()?, y.nearest_f64()?, z.nearest_f64()?];
    Some(crate::RejectWhere::Point(Point3::from_array(at)))
}

/// **What a candidate holds where a node's own reading failed** — its side of a plane
/// (`node_side`), its height on a cylinder: the name a question that could not be stated exactly is
/// refused by ([`combinatorics::undecided_reason`]), over the classes that reading read — the planes
/// of the nodes' names and the ones asked of them. A face's reading names its own failure
/// ([`combinatorics::RingRead::Cannot`]).
fn unread<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    nodes: &[NodeId],
    planes: &[usize],
) -> BoolError {
    let classes: Vec<usize> = nodes
        .iter()
        .flat_map(|&n| combinatorics::name_planes(jd, n))
        .chain(planes.iter().copied())
        .collect();
    reject(combinatorics::undecided_reason(cyls, &classes))
}

/// Which side of plane class `q` the result node `n` lies on — `0` on it, `None` unread.
#[expect(
    clippy::disallowed_methods,
    reason = "a point question: where a result node lies against a face's plane"
)]
pub(super) fn node_side<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    n: NodeId,
    q: usize,
) -> Option<i8> {
    combinatorics::side_of(jd, cyls, n, q)
}

/// **Do the plane face `g` and the lateral `lat` of cylinder `k` share a curve** — a bound of the
/// lateral on `g`'s plane (a rim, or an arc on it) and a bound of `g` on the cylinder (its circle,
/// or an arc of it)? Every point of a lateral's boundary is a point of the face across it, so an
/// element of that face meeting the lateral's boundary meets another bound of its own face there —
/// a question of the face's own bounds, which [`face_bounds_meet`] asks (a pinch there passes it,
/// a pinched face being a valid solid), not this arm.
fn shares_a_curve(g: &LocalFace, lat: &LocalFace, k: usize) -> bool {
    let p = g.surf.plane();
    fn bounds(lf: &LocalFace) -> impl Iterator<Item = &Bound> {
        std::iter::once(&lf.outer).chain(&lf.inner)
    }
    let lateral_on_p = bounds(lat).any(|b| match b {
        Bound::Rim { plane, .. } => *plane == p,
        Bound::Ring(r) => r
            .walls
            .iter()
            .any(|w| matches!(*w, Wall::Arc { cyl, plane, .. } if cyl == k && plane == p)),
        Bound::Circle { .. } | Bound::Piece { .. } => false,
    });
    let g_on_k = bounds(g).any(|b| match b {
        Bound::Circle { cyl } => *cyl == k,
        Bound::Ring(r) => r
            .walls
            .iter()
            .any(|w| matches!(*w, Wall::Arc { cyl, .. } if cyl == k)),
        Bound::Rim { .. } | Bound::Piece { .. } => false,
    });
    lateral_on_p && g_on_k
}

/// A face's rings, outer first.
pub(super) fn rings_of(lf: &LocalFace) -> impl Iterator<Item = &Ring> {
    lf.poly_rings()
}

/// **Where a self-touch was found** — on an edge of the body, or at a vertex of it with no edge on
/// the face it touches. Ordered edges first, each by its names, so the witness and the held error
/// are the same run after run.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Touch {
    Edge([NodeId; 2]),
    Point(NodeId),
}

/// **The faces filed by their boxes** — a uniform grid over the group's finite boxes, about `∛F`
/// cells a side, so a box reads the faces of the cells it covers rather than every face. A sweep
/// on one axis is not enough: the fins of a turned fold overlap on every axis, and a window on the
/// faces sorted by low `x` read about 120 faces per edge there (`y` and `z` read more) — over the
/// perf folds both arms took 242 ms through the window and 196 ms through this grid (measured).
/// A query collects into one buffer and drops repeats by a stamp ([`NearFaces`]); collecting a
/// fresh vector per query and sorting it to drop them was slower than the window. A face whose box
/// has no finite bound (a circle with no exact description) is filed everywhere; an empty box
/// nowhere.
struct FaceGrid {
    lo: [f64; 3],
    step: [f64; 3],
    n: [usize; 3],
    cells: Vec<Vec<usize>>,
    everywhere: Vec<usize>,
}

impl FaceGrid {
    fn new(boxes: &[([f64; 3], [f64; 3])]) -> FaceGrid {
        let finite = |(lo, hi): &([f64; 3], [f64; 3])| {
            (0..3).all(|k| lo[k].is_finite() && hi[k].is_finite() && lo[k] <= hi[k])
        };
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for b in boxes.iter().filter(|b| finite(b)) {
            for k in 0..3 {
                lo[k] = lo[k].min(b.0[k]);
                hi[k] = hi[k].max(b.1[k]);
            }
        }
        let side = ((boxes.len() as f64).cbrt().ceil() as usize).clamp(1, 32);
        let (mut n, mut step) = ([1; 3], [1.0; 3]);
        for k in 0..3 {
            if hi[k] > lo[k] {
                n[k] = side;
                step[k] = (hi[k] - lo[k]) / side as f64;
            }
        }
        let mut grid = FaceGrid {
            lo,
            step,
            n,
            cells: vec![Vec::new(); n[0] * n[1] * n[2]],
            everywhere: Vec::new(),
        };
        for (j, b) in boxes.iter().enumerate() {
            if finite(b) {
                for c in grid.cells_of(b.0, b.1) {
                    grid.cells[c].push(j);
                }
            } else if (0..3).all(|k| b.0[k] <= b.1[k]) {
                grid.everywhere.push(j);
            }
        }
        grid
    }

    /// The cells a box covers, clamped to the grid.
    fn cells_of(&self, lo: [f64; 3], hi: [f64; 3]) -> impl Iterator<Item = usize> + use<> {
        let r: [[usize; 2]; 3] = core::array::from_fn(|k| {
            let at = |x: f64| -> usize {
                let i = ((x - self.lo[k]) / self.step[k]).floor();
                if i.is_nan() || i < 0.0 {
                    0
                } else {
                    (i as usize).min(self.n[k] - 1)
                }
            };
            [at(lo[k]), at(hi[k])]
        });
        let n = self.n;
        (r[0][0]..=r[0][1]).flat_map(move |x| {
            (r[1][0]..=r[1][1])
                .flat_map(move |y| (r[2][0]..=r[2][1]).map(move |z| (x * n[1] + y) * n[2] + z))
        })
    }
}

/// A query's buffer over a [`FaceGrid`]: the faces whose boxes meet a box, each once, in
/// ascending order — so which face a caller asks first does not follow the grid. A face filed in
/// several cells is kept once by the stamp of the query that met it.
struct NearFaces {
    stamp: Vec<u32>,
    query: u32,
    out: Vec<usize>,
}

impl NearFaces {
    fn new(faces: usize) -> NearFaces {
        NearFaces {
            stamp: vec![0; faces],
            query: 0,
            out: Vec::new(),
        }
    }

    fn of(
        &mut self,
        grid: &FaceGrid,
        boxes: &[([f64; 3], [f64; 3])],
        lo: [f64; 3],
        hi: [f64; 3],
    ) -> &[usize] {
        self.query += 1;
        self.out.clear();
        let meets = |j: usize| {
            let (fl, fh) = boxes[j];
            (0..3).all(|k| hi[k] >= fl[k] && lo[k] <= fh[k])
        };
        for c in grid.cells_of(lo, hi) {
            for &j in &grid.cells[c] {
                if self.stamp[j] != self.query {
                    self.stamp[j] = self.query;
                    if meets(j) {
                        self.out.push(j);
                    }
                }
            }
        }
        for &j in &grid.everywhere {
            if self.stamp[j] != self.query && meets(j) {
                self.stamp[j] = self.query;
                self.out.push(j);
            }
        }
        self.out.sort_unstable();
        &self.out
    }
}

#[cfg(test)]
#[path = "../tests/self_touch.rs"]
mod tests;
