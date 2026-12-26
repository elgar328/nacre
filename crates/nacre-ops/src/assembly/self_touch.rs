use super::*;
use crate::combinatorics::RingRead;
use nacre_geom::intersect::RingSide;
/// **What the tangency verdict needs, carried as one parameter** — the operation (the only thing
/// that decides `keep`) and the rows the gate stated. Empty for every boolean without a tangent
/// wall, which is almost all of them.
#[derive(Clone, Copy)]
pub(crate) struct Tangencies<'a> {
    pub(crate) kind: BoolKind,
    pub(crate) rows: &'a [crate::planes::Tangency],
}

impl<'a> Tangencies<'a> {
    /// **The rows whose material falls apart near the line under this operation, with how** — the
    /// one reading of a row under `kind`, which the arrangement asks to know where to draw a parting
    /// line (`WorkingCyl::parting`) and the verdict asks to judge ([`tangency_reject`]). A row counts
    /// where it has a stretch of positive length on which both solids run through the line
    /// (`TangentReading::through`): a corner grazing the line at a point is a valid tangency
    /// (measured), and so is a solid ending on it, whose edge the structure reads.
    pub(crate) fn pinches(&self) -> impl Iterator<Item = (&'a crate::planes::Tangency, Pinch)> {
        let kind = self.kind;
        self.rows.iter().filter_map(move |t| {
            if t.reading.through.is_empty() {
                return None;
            }
            let shape = pinch(
                kind,
                t.wall_solid,
                t.cyl_solid,
                t.reading.lens_in_wall_solid,
                t.cyl_orient,
            )?;
            Some((t, shape))
        })
    }

    /// For the roads that assemble without a gate run (the band-road fixtures). The `kind` here
    /// is a placeholder, not a choice: with no rows the verdict returns before reading it, which is
    /// why naming an operation at this one site is not the casework the rule forbids.
    #[cfg(test)]
    pub(crate) fn none() -> Self {
        Self {
            kind: BoolKind::Fuse,
            rows: &[],
        }
    }
}

/// **The shape the material near a tangent line falls into, when it falls apart** — [`pinch`]'s
/// answer, one variant per adjacency the kept regions lose.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Pinch {
    /// `W2 ∧ ¬L ∧ ¬F`: the two wedges between the parabola and the plane, which cannot reach each
    /// other.
    Wedges,
    /// `L ∧ F ∧ ¬W2`: the lens inside the cylinder and the far side, which meet only on the line.
    LensAndFar,
}

/// **Does the material near a tangent line fall into more than one piece, and which?** — the three
/// regions and their two adjacencies, read as the sectors round the line ([`crate::draft::LineStar`]).
///
/// **The operation enters here and only here.** Near the tangent line the material is three
/// regions — the lens `L` inside the cylinder, the **two** wedges `W2` between the parabola and the
/// plane, and the far half-space `F` — and the adjacencies are `L–W2` and `F–W2` only: `L` and `F`
/// meet along the line itself and nowhere else, because at `v = 0` the wedges are *inside* the
/// cylinder. So the kept regions fall apart exactly as the two [`Pinch`] variants say.
///
/// Each region's `(in_A, in_B)` is local: `lens_in_wall_solid` says whether the cylinder's side of
/// the wall plane is the wall **face**'s material side, and `cyl_orient` is `+1` for a boss
/// (material inside) and `-1` for a bore. Those two bits fix all six memberships, because near the
/// line the only boundaries are those two surfaces — which is why this is exact without touching
/// the arrangement — on the stretches where both solids run through the line
/// (`planes::TangentReading::through`): a valid solid meets a line with one face running through it
/// or two faces ending on it, so there no third face reaches the line and these two surfaces are
/// all there is.
pub(crate) fn pinch(
    kind: BoolKind,
    wall_solid: crate::planes::SolidSide,
    cyl_solid: crate::planes::SolidSide,
    lens_in_wall_solid: bool,
    cyl_orient: i8,
) -> Option<Pinch> {
    use crate::draft::{LineStar, Spoke};
    use crate::planes::SolidSide;
    // Counter-clockwise from the wall's half on one side, the lens side up: the lateral leaves
    // along the wall's own half-planes and bends to its axis, so each of its halves lies just
    // inside the wall's on that side — `W2` between them, `L` between the lateral's two halves,
    // `W2` again, and `F` below the wall.
    let spokes = [
        Spoke {
            solid: wall_solid,
            material_ccw: lens_in_wall_solid,
        },
        Spoke {
            solid: cyl_solid,
            material_ccw: cyl_orient > 0,
        },
        Spoke {
            solid: cyl_solid,
            material_ccw: cyl_orient < 0,
        },
        Spoke {
            solid: wall_solid,
            material_ccw: !lens_in_wall_solid,
        },
    ];
    let sectors = LineStar::sectors_of(&spokes)
        .expect("a row pairs two solids, each bringing two halves with opposite material sides");
    let kept = |i: usize| crate::draft::keep(kind, sectors[i].0, sectors[i].1);
    debug_assert_eq!(sectors[0], sectors[2], "the two wedges are one material");
    // The wall is the knife's plane and the lateral's two halves its two faces: the star round a
    // knife, the lens its wedge.
    let star = LineStar::knife(kept(0), kept(1), kept(3));
    if star.kept_runs() < 2 {
        return None;
    }
    if star.continues(LineStar::KNIFE_PLANE) == Some(false) {
        return Some(Pinch::Wedges);
    }
    // What the verdict's reading of this shape stands on: the lens is the cylinder's operand's
    // material alone and the far side the wall's alone.
    debug_assert!(
        {
            let own = |(a, b): (bool, bool)| match wall_solid {
                SolidSide::A => (a, b),
                SolidSide::B => (b, a),
            };
            own(sectors[1]) == (false, true) && own(sectors[3]) == (true, false)
        },
        "the lens and the far side are the two operands' own"
    );
    Some(Pinch::LensAndFar)
}

/// **A tangency pinches the result when the material it leaves is two lumps that meet only along
/// the line — and both lumps end up in one solid.**
///
/// **Two lumps is not yet a defect** — and that was measured, not assumed. A boss tangent to a
/// wall *from outside* leaves the lens and the far side, and the honest answer is **two solids
/// touching along a line**, which the engine produces (`Ok(2)`, `validate` clean, and it meshes).
/// What makes it a defect is the two lumps landing in **one** body — and the [`Pinch`] says how to
/// read that:
///
/// - **The wedges** are both bounded by the wall face the line runs through (this verdict's ground,
///   `TangentReading::through`). The material parts there, so the arrangement draws the line as an
///   edge where it can (`WorkingCyl::parting` — the wall's knife and the chart's tangent station),
///   and an edge on the line is the structure's to judge: the wedges are then separate faces, of two
///   bodies or of one whose edge four faces use. Where the result has no edge on the line over the
///   whole ground ([`line_is_an_edge`]) — the knife could not be an edge (it ends inside the wall
///   face, and the material passes round its end), or the chart could not part the lateral there
///   — one face still ties the wedges into one component of the result, and the verdict refuses.
///   The knife runs wherever the lateral runs through the line, the gate's reading the ground lies
///   in (`WorkingCyl::through`); a face that reading misses declines the trace instead.
/// - **The lens and the far side** arise only where `keep` keeps both, which is the union of a boss
///   and a wall it touches from outside (the truth table in `bands`). The lens is then the
///   cylinder's operand's material alone and the far side the wall's alone — two different solids
///   (the gate writes no row pairing a solid's wall with its own lateral, `tangency_rows`). An
///   operand is one lump (a solid is one outer shell and its cavities, and a boolean hands back one
///   solid per material component), so the union is one body or two, and the lumps are in one body
///   exactly when the result is **one** body: two is the valid pair touching along the line; one is
///   the two lumps joined elsewhere — a boss standing in a notch, tangent to the notch's wall and
///   overlapping the block beside it — whose boundary touches itself, which nothing else in the
///   kernel sees. (Bodies are face components, each face joined round its boundary curves with
///   the next face on its material side.)
///
/// **The shape is the whole verdict — no body is asked which classes it holds.** A row states a
/// real contact: the gate writes one only for a wall face that touches the line where the lateral
/// face lies on it, and `through` says where the line crosses that face's interior and the lateral
/// runs on either side of it (holes and gaps read, `planes::cylinder_gate`'s
/// `line_runs_through_face`). Where the line is no edge the wedges then lie
/// against that face and the lateral in one body, and the lens and the far side are in one body
/// exactly when the result is one. Asking whether a body holds a face on the wall's class and one
/// on the cylinder's is not the rule: read alone, it convicts the lens and the far side of two
/// bodies whenever one of them has a face anywhere on the wall's plane.
///
/// **The ground is the stretches where both solids run through the line**
/// (`TangentReading::through`). Elsewhere on a row's contact one solid has an edge on the line: the
/// arrangement draws that line, a face that ends there ends on an edge, and the structure judges
/// what meets on it — as it does the drawn line on the ground itself — the self-touch check's arms on an edge along a ruling or inside a face, the
/// shell guard on an edge four faces use. Every row here was read whole — a row the gate could not
/// read never reaches the verdict (`planes::TangentReading`).
pub(super) fn tangency_reject(
    tg: &Tangencies<'_>,
    g: &Grouping,
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    faces: &[LocalFace],
) -> Result<(), BoolError> {
    for (t, shape) in tg.pinches() {
        let together = match shape {
            Pinch::Wedges => !line_is_an_edge(jd, cyls, faces, t),
            Pinch::LensAndFar => g.positives.len() == 1,
        };
        if together {
            return Err(crate::reject_at(
                RejectReason::SelfTouchingResult,
                crate::RejectWhere::Point(t.reading.witness),
            ));
        }
    }
    Ok(())
}

/// **Does the result have an edge on the row's tangent line over the whole of its ground?** — the
/// line's edges both the wall's faces and the lateral end on ([`edges_on_line`]), their ends read
/// as heights on the axis ([`combinatorics::axis_param_on_cylinder`]), covering every piece of
/// `through` ([`crate::planes::pieces_cover`] — a height or an end that cannot be read covers
/// nothing). Read off the result, after the cleaning pass, not off what the arrangement drew: a
/// knife the wall's class carried while the chart could not part the lateral is no edge of the
/// lateral, whatever became of the wall's cells beside it.
fn line_is_an_edge(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    faces: &[LocalFace],
    t: &crate::planes::Tangency,
) -> bool {
    let def = &cyls[t.cyl].def;
    let height = |n| combinatorics::axis_param_on_cylinder(jd, cyls, n, def);
    let mut spans: Vec<[crate::planes::AxisParam; 2]> = Vec::new();
    for [a, b] in edges_on_line(faces, t.wall, t.cyl) {
        let (Some(a), Some(b)) = (height(a), height(b)) else {
            return false;
        };
        match a.cmp_value(&b) {
            Some(core::cmp::Ordering::Greater) => spans.push([b, a]),
            Some(_) => spans.push([a, b]),
            None => return false,
        }
    }
    crate::planes::pieces_cover(spans, &t.reading.through)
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
pub(crate) fn assemble_fuse_cut(
    model: &mut Model,
    a: Handle<Solid>,
    b: Handle<Solid>,
    jd: &Judge<'_, WorkingPlane>,
    seam: &[SeamVertex],
    faces: &[LocalFace],
    cyls: &[crate::planes::WorkingCyl],
    rims: &crate::draft::HeldRims,
    tangencies: Tangencies<'_>,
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
/// it. A point on the stretch of a tangent line a tangency row speaks for, which a result face on
/// the row's wall covers, is a point of that line contact, the tangency verdict's (`tangent_hand`);
/// an edge meeting the lateral's boundary where a face it bounds shares that curve with the lateral
/// is that face's two bounds meeting, its pinch (`shares_a_curve`). A contact along a ruling whose
/// line lies on a tangency row's wall may be that row's line contact, and a stretch of a line is no
/// point to ask the owner at, so it is held. Two bodies touching there are two groups and are not
/// asked; an edge of a lateral's own rings bounds it and is not asked either — the line a lateral's
/// own slit cut is such an edge, three faces use it, and the edge-use guard names that shape
/// (`closed_shell_reject`).
pub(super) fn self_touch_reject(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    pt: &NodeReach,
    groups: &[Vec<usize>],
    by_comp_lf: &[Vec<&LocalFace>],
    tg: &Tangencies<'_>,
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
        // vertex names, the face lies on a wall tangent along the ruling (the tangency verdict),
        // or it is slanted to the axis — its plane touches the arc's
        // circle at that point, which the gate refuses for every circle a lateral's boundary rides
        // (`ObliqueCylinderCut`), which this leans on. Where the face's bound is another cylinder's
        // arc, the point is a named point of the two cylinders' curve, and the named-point arm asks
        // it whether or not it is still a vertex. An edge along two
        // cylinders' curve is the same: where it meets a face it does not bound, that
        // point is on a plane class, so a named point the edge ends at, or two laterals of
        // one operand meet there, on an edge the door refuses. A vertex resting on
        // a rim: the arrangement cuts the rim's two faces at it, so it bounds both, and the result
        // check names the pinch (`NonManifoldVertex`). A point of a lateral on the stretch of a
        // tangent line a tangency row speaks for, a result face of the row's wall covering it: a
        // point of that line contact, which the tangency verdict judges (`tangent_hand`). An edge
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
        let mut read: HashMap<usize, combinatorics::CompFace> = HashMap::new();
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
                    hold(Touch::Edge([u, v]), unread(cyls, &[u, v], &[q]));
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
        // A named point of two cylinders' curve on a plane class is among them where it is still a
        // corner of a plane face, and the named-point arm below asks it either way. One the curve
        // crosses itself at with no plane class through it is on side faces
        // alone, so it is not, here or in the lateral arms, and there is nothing to ask: no flat
        // face is there, and another side face of one operand there would meet that operand's own
        // side face away from an edge, which no solid's does.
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
                        hold(Touch::Point(n), unread(cyls, &[n], &[q]));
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
        // lateral's own rings bounds it and is not asked. A point the
        // lateral is met at is then asked whose question it is (`tangent_hand`): on the stretch of
        // a tangent line where a tangency row says the wall face meets this lateral, and covered
        // by a result face on that wall's class, it is a point of a line contact, which the
        // tangency verdict judges; anywhere else it is a touch at a point. An edge meeting the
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
        // **The named-point arm** — a point inside one face of the solid is on no other face of it. A
        // point a plane class shares with the curve of two cylinders may be no vertex: a rim that only
        // touches the other side there runs smoothly through it, and the clean-up joined its two arcs.
        // The record of the pair names it all the same, so it is asked of the faces on its surfaces —
        // the two cylinders and the plane classes through it. A point no plane class holds is where the
        // curve crosses itself, always cut, or the point a closed piece is given, no contact.
        //
        // **A surface with a face the point is a corner of is not read**: that face has the point, and
        // no other face there has it inside, the result's faces on one class being cells of that
        // class's one arrangement. Reading them all the same takes a plate of 80 holes with a groove
        // across them from 2.8 s to 4.9.
        //
        // What it leans on for a point no face has inside: two edges touching there that bound faces
        // on one surface keep it as that surface's corner, and `NonManifoldVertex` names it; two that
        // bound none have it on two plane classes, which `CylinderPairContact` refuses before.
        //
        // One pair of cylinders is recorded once for each two faces of it that meet, all of them with
        // the same points.
        let mut pairs: Vec<(usize, &crate::planes::LateralCrossing)> = cyls
            .iter()
            .enumerate()
            .flat_map(|(k, c)| c.crossings.iter().map(move |x| (k, x)))
            .filter(|(k, x)| *k < x.other)
            .collect();
        pairs.sort_by_key(|(k, x)| (*k, x.other));
        pairs.dedup_by_key(|(k, x)| (*k, x.other));
        let corners: std::collections::HashSet<(NodeId, ClassIx)> = if pairs.is_empty() {
            std::collections::HashSet::new()
        } else {
            let of =
                |lf| rings_of(lf).flat_map(move |r| r.nodes.iter().map(move |&n| (n, lf.surf)));
            all.iter().flat_map(|lf| of(lf)).collect()
        };
        for (k, x) in pairs {
            for (rank, p) in x.named.iter().enumerate() {
                if p.planes.is_empty() {
                    continue;
                }
                let n = NodeId::pair_point([k, x.other], rank);
                let (mut held_by, mut inside) = (0, false);
                let sides = [k, x.other].map(ClassIx::Cyl).into_iter();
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
                            }
                            Ok(RingRead::Cannot(why)) => {
                                hold(Touch::Point(n), reject(why.reason()));
                            }
                            Err(err) => hold(Touch::Point(n), err),
                        }
                    }
                }
                if inside && held_by > 1 {
                    found_at(Touch::Point(n));
                }
            }
        }
        let mut nodes: Vec<NodeId> = visits.iter().map(|&(n, _)| n).collect();
        nodes.sort_unstable();
        nodes.dedup();
        for &(k, lf) in &laterals {
            let mut cf: Option<Result<combinatorics::CompFace, BoolError>> = None;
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
                match tangent_hand(jd, cyls, &faces, &mut read, tg.rows, &side, k, n, &[]) {
                    Hand::Touch => found_at(Touch::Point(n)),
                    Hand::Tangency => {}
                    Hand::Held(err) => hold(Touch::Point(n), err),
                }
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
                    Ok(combinatorics::EdgeOnLateral::AlongRuling) => {
                        // Along a ruling whose line lies on a tangency row's wall, the contact may
                        // be the line contact that row speaks for — the tangency verdict's. A
                        // stretch of a line is no point to ask the row's owner question at: the
                        // row's `through` is pieces and a covering face need not cover between
                        // the edge's ends, so whose question it is is not read, and it is held.
                        // On no row's wall it is a touch.
                        let mut owner = None;
                        for t in tg.rows.iter().filter(|t| t.cyl == k) {
                            match (side(u, t.wall), side(v, t.wall)) {
                                (Some(0), Some(0)) => {
                                    owner = Some(reject(RejectReason::CylinderGateUndecided));
                                    break;
                                }
                                (Some(a), _) | (_, Some(a)) if a != 0 => {}
                                _ => owner = Some(unread(cyls, &[u, v], &[t.wall])),
                            }
                        }
                        match owner {
                            None => found_at(Touch::Edge([u, v])),
                            Some(err) => hold(Touch::Edge([u, v]), err),
                        }
                    }
                    Ok(combinatorics::EdgeOnLateral::AtRoots {
                        roots,
                        unread: rest,
                    }) => {
                        for (at, on_lateral) in roots {
                            // On the lateral's boundary, where a face this edge bounds shares a
                            // curve with the lateral: that face's two bounds meeting, its pinch.
                            if on_lateral == RingSide::OnBoundary
                                && owned.iter().any(|&o| shares_a_curve(faces[o], lf, k))
                            {
                                continue;
                            }
                            match tangent_hand(
                                jd, cyls, &faces, &mut read, tg.rows, &side, k, at, owned,
                            ) {
                                Hand::Touch => found_at(Touch::Edge([u, v])),
                                Hand::Tangency => {}
                                Hand::Held(err) => hold(Touch::Edge([u, v]), err),
                            }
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
            Touch::Point(n) => pt.witness_point(n).or_else(|| named_witness(cyls, n)),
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
fn named_witness(cyls: &[crate::planes::WorkingCyl], n: NodeId) -> Option<crate::RejectWhere> {
    let combinatorics::NodeKind::PairPoint { cyls: on, rank } = n.kind() else {
        return None;
    };
    let [x, y, z] = &crate::draft::named_point(cyls, on, rank)?.at;
    let at = [x.nearest_f64()?, y.nearest_f64()?, z.nearest_f64()?];
    Some(crate::RejectWhere::Point(Point3::from_array(at)))
}

/// Whose question a point the lateral arms found on a lateral is — [`tangent_hand`]'s answer.
enum Hand {
    /// A touch at a point: the self-touch check's.
    Touch,
    /// A point of a line contact a tangency row speaks for: the tangency verdict's.
    Tangency,
    /// The point touches the lateral, and whose question it is could not be read.
    Held(BoolError),
}

/// **Is the point `n`, found on a lateral of cylinder `k`, a point of a line contact the tangency
/// verdict judges?** — it lies on a tangent line on a stretch where a row says both solids run
/// through it (`planes::TangentReading::through`, closed), and a result face on the wall's class
/// covers it (a node of the face's rings, or read inside it or on its boundary). That stretch is
/// the verdict's ground, so the two ask one population: a corner meeting the line at a point, a
/// face reaching the line past the lateral's span, a wall tangent to its own solid's cylinder, a
/// solid ending on the line — no row's verdict speaks for those, and the point is a touch. The row
/// is the operands'; the result face is asked too, because where the boolean cut the wall face away
/// around `n` the lateral is met there by something else.
///
/// Whatever cannot be read — which side of the wall's plane `n` lies on, its height, a face's
/// reading — holds its failure: the touch is proved, only its owner is unknown, and a proof
/// elsewhere still wins. A reading with no error of its own holds what [`unread`] names, as the
/// planar arms do (none over the suite, the census, the ignored sweep and nacre-kit).
#[allow(clippy::too_many_arguments)]
fn tangent_hand(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    faces: &[&LocalFace],
    read: &mut HashMap<usize, combinatorics::CompFace>,
    rows: &[crate::planes::Tangency],
    side: &impl Fn(NodeId, usize) -> Option<i8>,
    k: usize,
    n: NodeId,
    own: &[usize],
) -> Hand {
    use core::cmp::Ordering;
    let unread_at = |planes: &[usize]| unread(cyls, &[n], planes);
    let mut held = None;
    let mut height = None;
    for t in rows.iter().filter(|t| t.cyl == k) {
        match side(n, t.wall) {
            Some(0) => {}
            Some(_) => continue,
            None => {
                held = Some(unread_at(&[t.wall]));
                continue;
            }
        }
        let Some(v) = &*height.get_or_insert_with(|| {
            combinatorics::axis_param_on_cylinder(jd, cyls, n, &cyls[k].def)
        }) else {
            held = Some(unread_at(&[]));
            continue;
        };
        let mut within = Some(false);
        for [lo, hi] in &t.reading.through {
            match (
                crate::planes::AxisParam::from(*lo).cmp_value(v),
                v.cmp_value(&(*hi).into()),
            ) {
                (Some(a), Some(b)) if a != Ordering::Greater && b != Ordering::Greater => {
                    within = Some(true);
                    break;
                }
                (Some(_), Some(_)) => {}
                _ => within = None,
            }
        }
        match within {
            Some(true) => {}
            Some(false) => continue,
            None => {
                held = Some(unread_at(&[t.wall]));
                continue;
            }
        }
        // A point inside an edge of a face is on that face; a node of a face's rings is too.
        if own.iter().any(|&o| faces[o].surf.plane() == t.wall) {
            return Hand::Tangency;
        }
        for (j, lf) in faces.iter().enumerate() {
            if lf.surf.plane() != t.wall {
                continue;
            }
            if rings_of(lf).any(|r| r.nodes.contains(&n)) {
                return Hand::Tangency;
            }
            if let std::collections::hash_map::Entry::Vacant(slot) = read.entry(j) {
                match super::grouping::comp_face(jd, cyls, lf) {
                    Ok(face) => {
                        slot.insert(face);
                    }
                    Err(err) => {
                        held = Some(err);
                        continue;
                    }
                }
            }
            match combinatorics::named_point_in_face(jd, cyls, n, &read[&j]) {
                Ok(RingRead::At(RingSide::Inside | RingSide::OnBoundary)) => return Hand::Tangency,
                Ok(RingRead::At(RingSide::Outside)) => {}
                Ok(RingRead::Cannot(why)) => held = Some(reject(why.reason())),
                Err(err) => held = Some(err),
            }
        }
    }
    held.map_or(Hand::Touch, Hand::Held)
}

/// **What a candidate holds where a node's own reading failed** — its side of a plane
/// (`node_side`), its height on a cylinder: the name a question that could not be stated exactly is
/// refused by ([`combinatorics::undecided_reason`]), over the classes that reading read — the planes
/// of the nodes' names and the ones asked of them. A face's reading names its own failure
/// ([`combinatorics::RingRead::Cannot`]).
fn unread(cyls: &[crate::planes::WorkingCyl], nodes: &[NodeId], planes: &[usize]) -> BoolError {
    let classes: Vec<usize> = nodes
        .iter()
        .flat_map(|&n| combinatorics::name_planes(n))
        .chain(planes.iter().copied())
        .collect();
    reject(combinatorics::undecided_reason(cyls, &classes))
}

/// Which side of plane class `q` the result node `n` lies on — `0` on it, `None` unread.
#[expect(
    clippy::disallowed_methods,
    reason = "a point question: where a result node lies against a face's plane"
)]
pub(super) fn node_side(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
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
