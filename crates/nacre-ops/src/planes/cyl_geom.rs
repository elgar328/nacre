use super::*;
use crate::planes::WorldNum;

/// **Does an increasing axis parameter move toward this class's "above"?** — where "above" is the
/// side the class's plane faces, which is the frame every cell label is written in.
///
/// Exact: the world name against the axis (integers, no overflow), turned by the name's sense.
/// It takes the class's [`WorldName`], so a class without one cannot ask — every reader already
/// stands on a class whose world coefficients it read.
///
/// **Ask this, do not re-derive it from the class's rational name alone.** The name is
/// *canonical* (first nonzero component positive), which points the other way from the plane on
/// half the classes; a rule spelled against it reads "above" backwards exactly there. Spelled that
/// way, it turned 36 tests red at once (measured).
///
/// One sign for the whole section, also oblique: along every generator the height grows toward
/// the side `n·m` points to, so the sign is the normal's against the axis. This is only asked of
/// a class not along the axis, so the product never vanishes.
pub(crate) fn plus_t_is_above<N: WorldNum>(
    world: &WorldName<N>,
    def: &nacre_exact::Cylinder<N>,
) -> bool {
    let along = N::name_along(&world.name, &def.dir());
    debug_assert_ne!(
        along,
        nacre_exact::Orient::Zero,
        "asked of a class along the axis"
    );
    (along == nacre_exact::Orient::Positive) == (world.sense == nacre_topo::Orientation::Forward)
}

/// **Does the frame of `plane` face up the axis of `def`?** — [`plus_t_is_above`] turned by the
/// class's `frame_sign`: the way a face on the class looks before its own `flip`, against the way
/// the axis runs. This is the facing alone; which way an arc on the class travels in its frame is
/// [`arc_ccw_in_frame`]. A cap face's material lies below the plane along the axis exactly when
/// this differs from its `flip`. `None` for a class with no world statement.
pub(crate) fn frame_faces_up_the_axis<N: WorldNum>(
    plane: &WorkingPlane<N>,
    def: &nacre_exact::Cylinder<N>,
) -> Option<bool> {
    Some(plus_t_is_above(plane.world.as_ref().ok()?, def) == (plane.frame_sign > 0))
}

/// **Does an arc travel counter-clockwise in a class's frame?** — `ccw` (counter-clockwise about
/// the cylinder's axis) turned by `faces_up` ([`frame_faces_up_the_axis`] of that class and
/// cylinder). Travel turns about `s·m` (`s = +1` when `ccw`), and the frame's outward is
/// `frame_sign · n_P`, so `(s·m) · frame_sign·n_P = s · frame_sign · (n_P · m)`, whose last two
/// factors are `faces_up`.
pub(crate) fn arc_ccw_in_frame(faces_up: bool, ccw: bool) -> bool {
    ccw == faces_up
}

/// **The statement a handle gives of a class's surface** — `class`'s own for its representative
/// handle, else the handle's world statement where that states the same surface
/// ([`nacre_exact::CylinderRat::same_surface`]); `None` for a handle of another surface, or one
/// with no world statement. A class is a surface and may be stated under several handles; the
/// model writes a corner's `rank` and an arc's vertex order in the statement of the handle they
/// name, so a reader that meets a handle asks here for the statement to read them in.
pub(crate) fn stated_in_class<N: WorldNum>(
    model: &Model,
    class: &WorkingCyl<N>,
    cylinder: Handle<Surface>,
) -> Option<nacre_exact::Cylinder<N>> {
    if cylinder == class.surf {
        return Some(class.def.clone());
    }
    if !matches!(
        model.surface(cylinder),
        nacre_topo::Surface::Cylinder { .. }
    ) {
        return None;
    }
    let own = N::world_cylinder(model, cylinder).ok()?;
    own.same_surface(&class.def).then_some(own)
}

/// **Where a plane meets a cylinder's axis, as the axis parameter `t`** —
/// [`nacre_exact::axis_param_of_plane`] read on the statement's own origin and direction, so the
/// formula has one spelling for every reader; the readers that want the point itself (a rim's
/// centre) ask [`nacre_exact::axis_plane_meet`].
///
/// `None` when the plane is parallel to the axis (`n·m = 0`, no meeting point) or when the
/// checked `Rat` arithmetic overflows. A rule that lives inlined in one place while a second
/// site spells a reduced version of it is this repo's dominant defect shape, so every reader asks
/// this.
pub(crate) fn axis_param_of_plane<N: WorldNum>(
    coeffs: &[N; 4],
    def: &nacre_exact::Cylinder<N>,
) -> Option<N> {
    nacre_exact::axis_param_of_plane(coeffs, &def.origin(), &def.dir())
}

/// **The band of its own axis a cylinder's closed trace on the plane `coeffs` sweeps** —
/// `[t − Δ, t + Δ]` in the axis parameter of the raw `def.dir()`, about the plane's axis meet `t`.
/// A point of the cylinder is `o + s·m + r·û` (`û` a unit radial vector), and on the plane
/// `s = t − r(n·û)/(n·m)`; `n·û` peaks at `|n⊥|`, the normal off the axis, so `Δ = r|n⊥|/|n·m|`,
/// formed as `Δ²` and rounded outward ([`nacre_exact::sqrt_upper_rat`]) — never narrower than the
/// ellipse. Across the axis `Δ = 0`: the circle's own `[t, t]`, with no radius asked. `None` is a
/// plane along the axis, `Rat` overflow, or a radius wider than `Rat` on an oblique plane.
pub(crate) fn trace_band<N: WorldNum>(
    coeffs: &[N; 4],
    def: &nacre_exact::Cylinder<N>,
) -> Option<[N; 2]> {
    let n = [coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()];
    let m = def.dir();
    let t = axis_param_of_plane(coeffs, def)?;
    if class_carries_circle(&n, &m) {
        return Some([t.clone(), t]);
    }
    let nperp = nacre_exact::off_axis(&n, &m)?;
    let nm = nacre_exact::dot(&n, &m)?;
    let nm2 = nm.checked_mul(&nm)?;
    let delta2 = N::square_num(def.r2())?
        .checked_mul(&nacre_exact::dot(&nperp, &nperp)?)?
        .checked_mul(&nm2.recip()?)?;
    let delta = delta2.root_above()?;
    Some([t.checked_sub(&delta)?, t.checked_add(&delta)?])
}

/// **Does this class carry that cylinder's *circle*?** — its normal is parallel to the axis, so
/// the section is a circle and not an ellipse. Exact and **total** ([`nacre_exact::axis_relation`]
/// clears denominators into `BigInt`), so a caller's `false` means the geometry, never the width.
/// It is the `Across` arm of the relation the gate reads three ways ([`cylinder_gate`]'s
/// `class_meet`), so a reader asking whether a class carries a circle asks this rather than
/// respelling the test.
///
/// **The one place this rule is named.** An arc of a cylinder on a class is the cylinder's section
/// by the class's plane — a circle when this answers `true`, an ellipse otherwise — and the readers
/// that only need the section's shape read it whatever the plane: an arc's direction, side and
/// extreme off the axis ([`nacre_exact::quad::axial_side`],
/// [`nacre_exact::quad::ccw_tangent_side`]), its box over the band the section sweeps
/// ([`trace_band`]), its order about the axis. The sites that read a **circle** ask this: the circle
/// crossings' `segment_meets_cylinder` filter (its precondition `(p1 − p0)·m = 0` holds only across the
/// axis), [`crate::nesting`]'s rational rim witnesses, a planar face's own circle for
/// interior witnesses (`face_circle`), and the alias folds of a line along the axis, which a class
/// across it meets at its station.
///
/// **What holds the oblique arcs to what those roads can draw** ([`cylinder_gate`]): the gate runs
/// whenever the input has a cylinder at all and sweeps **every (plane class × cylinder)** pair; an
/// oblique pair whose lateral faces cannot be *proved* to miss the plane is refused
/// ([`crate::RejectReason::ObliqueCylinderCut`]) unless it is recorded as the class's section of
/// the cylinder ([`crate::planes::CylRecord::Sections`]) — drawn on the class's own arrangement,
/// whole or in arcs, which the roads above ask this of before they read a circle — or the class's
/// faces stand apart from the cylinder's, which is then read filled; a result face
/// bounded along that section carries an elliptical edge, and is an operand like any other. A seated
/// disk (`LoopRing::Circle`, minted from a **single closed edge** lying in the class) is the class's
/// section whole — a circle on a class across the axis, an ellipse on an oblique one (an operand's
/// slanted cap) — so its readers ask this too before they read a circle.
///
/// **The argument is easy to misread**,
/// which is why a consumer that would answer *silently wrong* asks instead of assuming.
/// The relation calls a **zero** vector parallel to everything (`Across`), so a zero normal or
/// axis answers `true` here — "carries" is the positive reading and a guard spelled `!` fails **open**.
/// Unreachable ([`nacre_topo::CylinderRat::new`] refuses a zero `dir`; the gate refuses a class
/// with no rational description), and the gate asks the same `axis_relation`, so it shares the
/// convention — but the name reads the convention backwards, so it is written down here.
pub(crate) fn class_carries_circle<N: WorldNum>(n: &[N; 3], dir: &[N; 3]) -> bool {
    nacre_exact::axis_relation(n, dir) == nacre_exact::AxisRelation::Across
}

/// **The plane of a point's name that crosses the cylinder's axis** — the first of `planes`
/// whose normal is along the axis ([`class_carries_circle`]). The point lies on that plane and the
/// plane is ⊥ the axis, so its [`axis_param_of_plane`] is the point's height; two such planes are
/// parallel, so one name holds at most one. A plane oblique to the axis meets the axis in a point
/// too, but the named point is not there — which is why a reader that wants the height asks this
/// rather than taking the first plane [`axis_param_of_plane`] answers for. `None` when no plane of
/// the name crosses the axis.
///
/// It takes coefficients, not classes, because its readers hold them from different places: a
/// class's world statement, or a model vertex's plane names.
pub(crate) fn across_axis_plane<N: WorldNum>(
    planes: impl IntoIterator<Item = [N; 4]>,
    def: &nacre_exact::Cylinder<N>,
) -> Option<[N; 4]> {
    let m = def.dir();
    planes
        .into_iter()
        .find(|w| class_carries_circle(&[w[0].clone(), w[1].clone(), w[2].clone()], &m))
}

/// **The plane of a point's name whose section places the point along its generator** — one not
/// along the axis: a plane across it where the name holds one ([`across_axis_plane`] — a circle
/// stands at one height on every generator, so two such points compare with no generator), else an
/// oblique one, whose section passes the point on its generator too. `None` when every plane of the
/// name runs along the axis.
pub(crate) fn section_plane<N: WorldNum>(
    planes: impl IntoIterator<Item = [N; 4]>,
    def: &nacre_exact::Cylinder<N>,
) -> Option<[N; 4]> {
    let m = def.dir();
    let planes: Vec<[N; 4]> = planes.into_iter().collect();
    across_axis_plane(planes.iter().cloned(), def).or_else(|| {
        planes.into_iter().find(|w| {
            nacre_exact::axis_relation(&[w[0].clone(), w[1].clone(), w[2].clone()], &m)
                == nacre_exact::AxisRelation::Oblique
        })
    })
}

/// **How far along its axis a lateral face reaches** — the hull of the bands its boundary sections
/// sweep ([`trace_band`]), every carrier not along the axis: a circle's band is its own height, an
/// ellipse's the band about its axis meet, rounded outward — and the bands of its curves with other
/// cylinders ([`neighbour_band`]). `None` where a band cannot be read or the hull is a single height,
/// and the consumer declines the face.
///
/// **A reach, not the face's extent.** It is never narrower than the face — a section bounds the face
/// only within its band — so a clearance proved against it holds; where every boundary section is a
/// circle it is exactly the face's range ([`lateral_t_range`]).
///
/// **Every loop, not the outer one.** A band's upper rim is an inner loop: read off the outer
/// loop alone, the span of a lateral over `[0, 4]`
/// bitten at both ends is `[0, 0.5]`, and the gates prove a cylinder or a slanted wall crossing it
/// at `z = 2` clear of it. A hole's bands lie inside the hull, so they never move its ends.
pub(super) fn lateral_axial_reach<N: WorldNum>(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_exact::Cylinder<N>,
) -> Option<[N; 2]> {
    let mut hull: Option<[N; 2]> = None;
    for w in lateral_boundary_sections(model, face, def)? {
        let [lo, hi] = trace_band(&w, def)?;
        hull = Some(match hull {
            None => [lo, hi],
            Some([a, b]) => [a.lesser(lo), b.greater(hi)],
        });
    }
    for other in pair_neighbours(model, face) {
        let [lo, hi] = neighbour_band(model, other, def)?;
        hull = Some(match hull {
            None => [lo, hi],
            Some([a, b]) => [a.lesser(lo), b.greater(hi)],
        });
    }
    let [lo, hi] = hull?;
    (lo.order(&hi).is_lt()).then_some([lo, hi])
}

/// **The planes whose sections bound a lateral face** — the world coefficients of every boundary
/// carrier not along the axis (a rim's, an arc's: a circle's or an ellipse's), each once, over every
/// loop. An edge on another cylinder too is on no plane, and is not among them ([`pair_neighbours`]).
/// `None` where a carrier has no narrow world description.
pub(crate) fn lateral_boundary_sections<N: WorldNum>(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_exact::Cylinder<N>,
) -> Option<Vec<[N; 4]>> {
    let m = def.dir();
    let mut out: Vec<[N; 4]> = Vec::new();
    for he in std::iter::once(&face.outer)
        .chain(&face.inner)
        .flat_map(|l| &l.half_edges)
    {
        let carrier = boundary_carrier(model, face, he);
        if is_cylinder(model, carrier) {
            continue;
        }
        let coeffs: [N; 4] = world_narrow(model, carrier).ok()?;
        if nacre_exact::axis_relation(
            &[coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()],
            &m,
        ) != nacre_exact::AxisRelation::Along
            && !out.iter().any(|c| nacre_exact::same_all(c, &coeffs))
        {
            out.push(coeffs);
        }
    }
    Some(out)
}

/// The other cylinders a lateral face ends on, their axes not parallel to its own.
pub(super) fn pair_neighbours(model: &Model, face: &nacre_topo::Face) -> Vec<Handle<Surface>> {
    let mut out: Vec<Handle<Surface>> = std::iter::once(&face.outer)
        .chain(&face.inner)
        .flat_map(|l| &l.half_edges)
        .filter(|he| matches!(model.edge(he.edge).piece, nacre_topo::EdgePiece::Of { .. }))
        .map(|he| boundary_carrier(model, face, he))
        .collect();
    out.sort_unstable_by_key(|h| h.index());
    out.dedup();
    out
}

/// [`pair_band`] of the cylinder of the handle `other`; `None` too where it has no world statement.
pub(super) fn neighbour_band<N: WorldNum>(
    model: &Model,
    other: Handle<Surface>,
    def: &nacre_exact::Cylinder<N>,
) -> Option<[N; 2]> {
    pair_band(&super::corners::world_cylinder(model, other).ok()?, def)
}

/// **The band of the axis of `def` its curve with `other` lies in**, as axis parameters rounded
/// outward. The two axes are not parallel. `None` where the arithmetic runs out of width.
///
/// With `m` this axis' direction and `d` the other's, write `n = m − k·d` for the part of `m` across
/// `d`, where `k = m·d/|d|²`, and `e` for the part of `d` across `m`. Then `m·sin² = n + k·e`, `sin²`
/// that of the angle between the two. A point `p` of the curve is on both cylinders. So `n·p` is
/// within `r_d·|n|` of its value on the other axis, and `e·p` within `r_m·|e|` of its value on this one.
fn pair_band<N: WorldNum>(
    other: &nacre_exact::Cylinder<N>,
    def: &nacre_exact::Cylinder<N>,
) -> Option<[N; 2]> {
    use nacre_exact::{dot, off_axis};
    let (d, m) = (other.dir(), def.dir());
    let (n, e) = (off_axis(&m, &d)?, off_axis(&d, &m)?);
    let (zero, one) = (N::int(0), N::int(1));
    let inverse = |x: N| x.recip();
    let (mm, md) = (dot(&m, &m)?, dot(&m, &d)?);
    let k = md.checked_mul(&inverse(dot(&d, &d)?)?)?;
    let sin2 = one.checked_sub(&k.checked_mul(&md)?.checked_mul(&inverse(mm.clone())?)?)?;
    // `r·|v|`, rounded up.
    let reach =
        |r2: &N::Square, v: &[N; 3]| N::square_num(r2)?.checked_mul(&dot(v, v)?)?.root_above();
    let lean = if k.is_nought() {
        zero
    } else {
        reach(def.r2(), &e)?.checked_mul(&k.clone().greater(zero.checked_sub(&k)?))?
    };
    let half = reach(other.r2(), &n)?.checked_add(&lean)?;
    let between = nacre_exact::vec_sub(&other.origin(), &def.origin())?;
    let middle = dot(&n, &between)?;
    let scale = inverse(mm.checked_mul(&sin2)?)?;
    Some([
        middle.checked_sub(&half)?.checked_mul(&scale)?,
        middle.checked_add(&half)?.checked_mul(&scale)?,
    ])
}

fn is_cylinder(model: &Model, h: Handle<Surface>) -> bool {
    matches!(model.surface(h), nacre_topo::Surface::Cylinder { .. })
}

/// **Is a boundary carrier of a face of `def` a cylinder on a parallel axis?** — the edge on it is
/// then a ruling, as one on a wall along the axis is.
fn is_parallel_cylinder<N: WorldNum>(
    model: &Model,
    h: Handle<Surface>,
    def: &nacre_exact::Cylinder<N>,
) -> bool {
    is_cylinder(model, h)
        && super::corners::world_cylinder(model, h)
            .is_ok_and(|c| nacre_exact::parallel(&c.dir(), &def.dir()))
}

/// The surface on the other side of a lateral face's boundary edge: a plane, or another cylinder.
fn boundary_carrier(
    model: &Model,
    face: &nacre_topo::Face,
    he: &nacre_topo::HalfEdge,
) -> Handle<Surface> {
    let [a, b] = model.edge(he.edge).surfaces;
    if a == face.surface { b } else { a }
}

/// **A lateral face's range along its axis, where every boundary section is a circle** — the
/// lowest and highest of [`lateral_circle_heights`], the heights the face's rims stand at.
/// `None` where those cannot be read, are fewer than two, or a boundary section is not a circle:
/// an ellipse has no one height, and the face's reach is then [`lateral_axial_reach`]'s band.
pub(super) fn lateral_t_range<N: WorldNum>(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_exact::Cylinder<N>,
) -> Option<[N; 2]> {
    let ts = lateral_circle_heights(model, face, def)?;
    let lo = ts.iter().cloned().reduce(N::lesser)?;
    let hi = ts.into_iter().reduce(N::greater)?;
    lo.order(&hi).is_lt().then_some([lo, hi])
}

/// **The heights of every circle a lateral face's boundary rides** — its rims and the arcs of its
/// holes and panels, each once, as axis parameters.
///
/// Each such edge's carrier pair is `[lateral, cap-plane]`; the cap plane meets the axis
/// `o + t·m` at `t = −(n·o + d)/(n·m)` — rational whenever the plane has a narrow name (its
/// ⊥-ness guarantees `n·m ≠ 0`). A carrier parallel to the axis is a ruling's wall and gives no
/// height; nor does another cylinder on a parallel axis. `None` where a carrier has no world
/// description, the arithmetic runs out, or a carrier is oblique to the axis or another cylinder that
/// is not parallel — its section has no one height, so the face's boundary is not a set of circles at
/// all.
pub(super) fn lateral_circle_heights<N: WorldNum>(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_exact::Cylinder<N>,
) -> Option<Vec<N>> {
    let m = def.dir();
    let mut ts: Vec<N> = Vec::new();
    for he in std::iter::once(&face.outer)
        .chain(&face.inner)
        .flat_map(|l| &l.half_edges)
    {
        let cap = boundary_carrier(model, face, he);
        if is_parallel_cylinder(model, cap, def) {
            continue; // a ruling
        }
        // **The cap's world coefficients** — a plane's name is stated in the frame its own
        // motion names, and this parameter is read against a *world* axis. One whose chain does
        // not fold has no world description and the face declines (`None`), which is the same
        // answer the whole row already gives for a rim with no narrow name.
        let coeffs: [N; 4] = world_narrow(model, cap).ok()?;
        // A carrier parallel to the axis is a ruling's wall: it has no station and is not one.
        // An oblique carrier's section has no one height, so the question has no answer.
        match nacre_exact::axis_relation(
            &[coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()],
            &m,
        ) {
            nacre_exact::AxisRelation::Along => continue,
            nacre_exact::AxisRelation::Oblique => return None,
            nacre_exact::AxisRelation::Across => {}
        }
        let t = axis_param_of_plane(&coeffs, def)?;
        if !ts.iter().any(|x| x.same(&t)) {
            ts.push(t);
        }
    }
    Some(ts)
}

/// **The angular extent of a lateral face** — the union of the arcs its outer loop's rim
/// edges trace on the cross-section, as one counter-clockwise arc of radial vectors
/// ([`Theta::Arc`]). A rim edge is one whose other carrier is a cap (a plane ⊥ the axis); its two
/// vertices are the arc's ends in the producer's own order (`derive_edge_curve`: `[A, B]` is A to
/// B counter-clockwise about the axis). A whole rim (`[v, v]`), an irrational corner, a carrier
/// this road cannot translate into the world, or rims that do not chain into one arc give
/// [`Theta::Whole`]. The outer loop is enough: a band's outer
/// loop is a wrapping rim, and that rim's arcs alone close the circle.
///
/// **The extent is never narrower than the face.** An outer loop with an edge on another cylinder
/// that is not parallel gives [`Theta::Whole`]. Any other is rulings and arcs of plane sections on the
/// chart, and every plane section not along the axis is a graph over θ, so at every angle the face
/// covers, its upper and lower boundaries are such arcs, or the boundary of a hole: the face's angular
/// projection is the union of its arcs'. What the extent does not see is a **hole** in the face, the conservative
/// side. Every reader of a face's angle leans on this — the reaches ([`arc_extent`]), the box, the
/// common cross-section and a line off the arc.
///
/// A corner's radial vector is its point's direction off the axis ([`rim_radial`]): a pierce corner
/// is the meet line's point at its rank ([`nacre_exact::quad::QuadVal::as_rat`] —
/// rational for every wall through or perpendicular to the axis, and for a tangent wall's single
/// root).
pub(super) fn lateral_theta_extent<N: WorldNum>(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_exact::Cylinder<N>,
) -> Theta<N> {
    rim_arc_union(model, face, def).map_or(Theta::Whole, Theta::Arc)
}

/// [`lateral_theta_extent`]'s union, `None` where it reads the whole circle.
fn rim_arc_union<N: WorldNum>(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_exact::Cylinder<N>,
) -> Option<RimArc<N>> {
    use nacre_topo::Vertex;
    let m = def.dir();
    let radial = |vh: Handle<Vertex>, cap: [N; 4]| rim_radial(model, face, def, vh, &cap);
    let mut acc: Option<RimArc<N>> = None;
    for he in &face.outer.half_edges {
        let carrier = boundary_carrier(model, face, he);
        if is_parallel_cylinder(model, carrier, def) {
            continue; // a ruling
        }
        let coeffs: [N; 4] = world_narrow(model, carrier).ok()?;
        if nacre_exact::axis_relation(
            &[coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()],
            &m,
        ) == nacre_exact::AxisRelation::Along
        {
            continue; // a ruling on a wall, not a rim
        }
        let [va, vb] = model.edge(he.edge).vertices;
        if va == vb {
            return None; // a whole rim: the whole circle
        }
        let arc = RimArc {
            from: radial(va, coeffs.clone())?,
            to: radial(vb, coeffs)?,
        };
        acc = Some(match acc {
            None => arc,
            Some(cur) => {
                let (f_in, t_in) = (
                    arc_contains(&cur, &rat_dir(&arc.from), &m)?,
                    arc_contains(&cur, &rat_dir(&arc.to), &m)?,
                );
                if f_in && t_in {
                    // Inside the current arc — or the two together close the circle.
                    if !arc.same(&cur)
                        && arc_contains(&arc, &rat_dir(&cur.from), &m)?
                        && arc_contains(&arc, &rat_dir(&cur.to), &m)?
                    {
                        return None;
                    }
                    cur
                } else if f_in {
                    RimArc {
                        from: cur.from,
                        to: arc.to,
                    }
                } else if t_in {
                    RimArc {
                        from: arc.from,
                        to: cur.to,
                    }
                } else if arc_contains(&arc, &rat_dir(&cur.from), &m)?
                    && arc_contains(&arc, &rat_dir(&cur.to), &m)?
                {
                    arc // the current arc lies inside this one
                } else {
                    return None; // two arcs that do not chain: no single extent
                }
            }
        });
    }
    acc
}

/// **A rim corner's radial vector, where it is rational** — the corner's direction off the axis: the
/// corner minus the axis point on its cap `cap`, less any part along the axis (none on a cap across it;
/// an oblique cap meets the axis away from the corner's own height). A pierce corner is the meet line's
/// point at its rank, read on the meet [`pierce_on`] solves.
///
/// `def` is the statement of the **face's own handle** ([`CylFaceInfo::stated`]): the corner's
/// `rank` counts from that statement's seam. The vector is the same whichever statement of the
/// surface the centre is read in.
fn rim_radial<N: WorldNum>(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_exact::Cylinder<N>,
    vh: Handle<nacre_topo::Vertex>,
    cap: &[N; 4],
) -> Option<[N; 3]> {
    use nacre_topo::Vertex;
    let (line, s) = match *model.vertex(vh) {
        Vertex::Pierce {
            planes,
            cylinder,
            rank,
        } if cylinder == face.surface => pierce_on(model, planes, def, rank).ok()?,
        Vertex::CylinderPair {
            plane,
            cylinders,
            rank,
        } if cylinders.contains(&face.surface) => {
            super::corners::pair_on(model, plane, cylinders, rank).ok()?
        }
        // A seam vertex ends only a whole rim, which is the whole circle before a corner is asked for.
        _ => return None,
    };
    let (o, m) = (def.origin(), def.dir());
    let centre = nacre_exact::axis_plane_meet(cap, &o, &m)?;
    let at = line.point_at(N::quad_num(&s)?)?;
    nacre_exact::off_axis(&nacre_exact::vec_sub(&at, &centre)?, &m)
}

/// **Where a lateral face lies on each side of one ruling** — `[ccw, cw]`: closed pieces in the axis
/// parameter, over which the face holds the generators just counter-clockwise of the ruling through
/// `foot` (about the axis of `def`), and just clockwise of it. `stated` is the statement of the face's
/// own handle, about whose axis its arcs run.
///
/// **Every edge is read the same way**: does it stand over the generators just beside the ruling, and at
/// what height on it? An edge along the axis stands over none, so it bounds the face on neither side and
/// a face it ends on this very ruling is read off the others. The face holds a generator between its
/// edges' heights, taken two by two — what a chart region is.
///
/// Every height is one radical over the rationals: a section's is rational, and two cylinders' curve
/// meets the ruling at a root of it on the other cylinder. A whole rim, one vertex at both ends, stands
/// over every generator.
pub(super) fn lateral_sides_on_ruling<N: WorldNum>(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_exact::Cylinder<N>,
    stated: &nacre_exact::Cylinder<N>,
    foot: &[N; 3],
) -> Result<[Pieces<N>; 2], RejectReason> {
    use nacre_exact::QuadVal;
    use nacre_exact::cylinder_pair::{Frame, Ruling};
    let width = RejectReason::WitnessNotRational;
    let unread = RejectReason::CylinderGateUndecided;
    let stated_as = |f: CornerFail| f.stated_reason().unwrap_or(unread);
    let (o, m) = (def.origin(), def.dir());
    // The face's arcs run counter-clockwise about its own statement of the axis.
    let own_ccw = [true, false].map(|ccw| ccw != axes_oppose(&stated.dir(), &m));
    // The ruling's point at the height of the axis's origin.
    let g = (|| {
        let x = nacre_exact::off_axis(&nacre_exact::vec_sub(foot, &o)?, &m)?;
        nacre_exact::vec_add(&o, &x)
    })()
    .ok_or(width)?;
    let mut heights: [Vec<QuadVal<N>>; 2] = [Vec::new(), Vec::new()];
    let mut own: Option<(Frame<N>, Ruling)> = None;
    for he in std::iter::once(&face.outer)
        .chain(&face.inner)
        .flat_map(|lp| &lp.half_edges)
    {
        let e = model.edge(he.edge);
        let [a, b] = e.surfaces;
        let other = if a == face.surface { b } else { a };
        if other == face.surface {
            continue; // a seam: the face runs on across it
        }
        if is_cylinder(model, other) {
            let c = super::corners::world_cylinder(model, other).map_err(stated_as)?;
            if !nacre_exact::parallel(&c.dir(), &m) {
                let at = pair_edge_beside(model, e, face.surface, [def, stated, &c], &g)?;
                for (side, at) in at {
                    heights[side].push(at);
                }
            }
            continue;
        }
        let coeffs: [N; 4] = world_narrow(model, other).map_err(stated_as)?;
        let n = [coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()];
        if nacre_exact::axis_relation(&n, &m) == nacre_exact::AxisRelation::Along {
            continue;
        }
        let [from, to] = e.vertices;
        let span = if from == to {
            ArcSpan::Inside
        } else {
            let (frame, ruling) = own.get_or_insert_with(|| {
                let frame = Frame::new(stated);
                let at = frame.ruling_of(&g.clone().map(|x| x.stated())).0;
                (frame, at)
            });
            let end = |v| Ok(frame.ruling_of(&super::corners::point_of::<N>(model, v)?).0);
            let ends = [end(from).map_err(stated_as)?, end(to).map_err(stated_as)?];
            // Two vertices, so an arc with two ends wherever they stand.
            span_about_seam(ArcEnds::Open(&ends[0], &ends[1]), ruling, |p, q| {
                Some(p.about_seam(q))
            })
            .ok_or(RejectReason::CylinderStagesDisagree)?
        };
        for (side, ccw) in own_ccw.into_iter().enumerate() {
            if span.beside(ccw) {
                let at = nacre_exact::axis_param_of_plane(&coeffs, &g, &m).ok_or(width)?;
                heights[side].push(QuadVal::plain(at));
            }
        }
    }
    let [ccw, cw] = heights.map(|hs| {
        if !hs.len().is_multiple_of(2) {
            return Err(unread);
        }
        let hs = in_order(hs, QuadVal::cmp_value).ok_or(width)?;
        Ok(hs.chunks(2).map(|p| [p[0].clone(), p[1].clone()]).collect())
    });
    Ok([ccw?, cw?])
}

/// **Where an edge of two cylinders stands beside a ruling of the first** — the ruling through `g`: for
/// each branch of the edge over the generators just counter-clockwise of it (side 0) and just clockwise
/// (side 1), that side and the branch's height, the root of the ruling on the other cylinder it is.
///
/// `[def, stated, other]` are the first cylinder's class statement, its own handle's (`own`), and the
/// second's.
fn pair_edge_beside<N: WorldNum>(
    model: &Model,
    edge: &nacre_topo::Edge,
    own: Handle<Surface>,
    [def, stated, other]: [&nacre_exact::Cylinder<N>; 3],
    g: &[N; 3],
) -> Result<Vec<(usize, nacre_exact::QuadVal<N>)>, RejectReason> {
    use nacre_exact::QuadVal;
    use nacre_exact::quad::CylinderMeet;
    let stages = RejectReason::CylinderStagesDisagree;
    let piece = edge_piece(edge, [def, other], |h| {
        Some(if h == own { stated } else { other }.clone())
    })
    .ok_or(stages)?;
    let reading = Reading::of(def, other);
    let ruling = reading
        .pair
        .frame()
        .ruling_of(&g.clone().map(|x| x.stated()))
        .0;
    let mut over = Vec::new();
    for leg in reading.edge_legs(model, edge, piece)? {
        let span = leg.over(&ruling).ok_or(stages)?;
        for (side, ccw) in [true, false].into_iter().enumerate() {
            if span.beside(ccw) {
                over.push((side, usize::from(leg.branch.upper)));
            }
        }
    }
    if over.is_empty() {
        return Ok(Vec::new());
    }
    let meet = nacre_exact::quad::line_cylinder(
        g,
        &def.dir(),
        (&other.origin(), &other.dir(), other.r2()),
    );
    let roots = match meet.ok_or(RejectReason::WitnessNotRational)? {
        CylinderMeet::Pair { s, .. } => s,
        CylinderMeet::Tangent { s, .. } => [QuadVal::plain(s.clone()), QuadVal::plain(s)],
        _ => return Err(stages),
    };
    Ok(over
        .into_iter()
        .map(|(side, i)| (side, roots[i].clone()))
        .collect())
}

/// **How far an arc reaches either side of its centre, along `d`** — the rule for a
/// cylinder's lateral face, said once so a **planar** face's arc piece can ask it too.
///
/// `(lo_off, rho2_lo, hi_off, rho2_hi)`: the arc occupies
/// `[d·centre + lo_off − √rho2_lo, d·centre + hi_off + √rho2_hi]`. The radial term `r·(d·û)` peaks
/// at the direction of `d⊥` when the arc holds it — then the end is `√ρ²` with no offset — and at
/// an **end of the arc** otherwise, where it is `d·v` for that end's radial vector, a value folded
/// into the offset with a zero radical. One root at most on each end, and no new arithmetic.
///
/// **`axis` is the arc's own carrier axis, never a face's normal.** `arc.from → arc.to` is
/// counter-clockwise **about that axis** (`derive_edge_curve`'s convention, which
/// [`lateral_theta_extent`] states), so handing in a normal that runs the other way would silently
/// name the **complementary** arc — not a bound on this one but a different set, which would prove
/// clearances that are not there.
///
/// [`Theta::Whole`] is the whole circle, [`Theta::At`] one point of it (`d·x` both ways, no
/// radical), and `d ∥ axis` leaves no radial term at all.
pub(super) fn arc_extent<N: WorldNum>(
    theta: &Theta<N>,
    r2: &N::Square,
    axis: &[N; 3],
    d: &[N; 3],
) -> Option<(N, N, N, N)> {
    let zero = N::int(0);
    // `d⊥`, `d` off the axis: the direction of the radial term's peak.
    let dperp = nacre_exact::off_axis(d, axis)?;
    let dperp2 = nacre_exact::dot(&dperp, &dperp)?;
    // The radial peak `ρ² = r²|d⊥|²`, formed only by a side that reaches it: a wide square (`r2`
    // past `Rat`) declines there, and an end an arc stops at — or one direction — needs no radius.
    let rho2 = || N::square_num(r2)?.checked_mul(&dperp2);
    match theta {
        _ if dperp2.is_nought() => Some((zero.clone(), zero.clone(), zero.clone(), zero)), // `d ∥ axis`
        Theta::Whole => {
            let rho2 = rho2()?;
            Some((zero.clone(), rho2.clone(), zero, rho2))
        }
        Theta::At(x) => {
            let dx = nacre_exact::dot(d, x)?;
            Some((dx.clone(), zero.clone(), dx, zero))
        }
        Theta::Arc(arc) => {
            let (f, t) = (
                nacre_exact::dot(d, &arc.from)?,
                nacre_exact::dot(d, &arc.to)?,
            );
            let (hi_off, hi_rad) = if arc_contains(arc, &rat_dir(&dperp), axis)? {
                (zero.clone(), rho2()?)
            } else {
                (f.clone().greater(t.clone()), zero.clone())
            };
            let neg = nacre_exact::vec_neg(&dperp)?;
            let (lo_off, lo_rad) = if arc_contains(arc, &rat_dir(&neg), axis)? {
                (zero, rho2()?)
            } else {
                (f.lesser(t), zero)
            };
            Some((lo_off, lo_rad, hi_off, hi_rad))
        }
    }
}

/// **Which way `+θ̂` points across a ∥ wall, in the frame a label is written in** — `+1` when
/// leaving a ruling counter-clockwise about the axis enters the side the wall's plane faces.
///
/// **One atom, four readers.** [`crate::combinatorics::RulingCarrier::side`] is
/// `sign((x − o) · (m̂ × n̂_r))` against the class's *rational* name, and the scalar triple product
/// gives `(x − o) · (m̂ × n̂) = n̂ · ((x − o) × m̂) = −r·(n̂ · θ̂)`, so `sign(n̂_r · θ̂) = −side`;
/// the world name's sense (`κ`, [`crate::planes::WorldName`] — the truth's, since the name alone
/// carries no direction and the plane cache is a rounded image) carries that to the plane's own
/// facing. The four consumers are the
/// rulings road's graze side, `arrangement::ruling_interior_is_even`, the chart's vertical read
/// and the component join's order round a ruling (`assembly::face_components`) — and the whole
/// point of naming it is that none of them spells the product a second time. Three of them read a
/// **label** or a face's side and stay in the stored frame; the one that picks a **cell** —
/// `ruling_interior_is_even` — crosses into the chart's frame with `frame_sign`, and it is the
/// only reader that does.
pub(crate) fn plus_theta_is_above<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    wc: usize,
    side: i8,
) -> Option<bool> {
    // A tangent ruling (`side == 0`) is never a recorded crossing, so nothing labelled by this
    // sign reaches it; the day one does, the answer is a measurement, not a sign.
    debug_assert_ne!(side, 0, "a tangent ruling has no +θ side to be above");
    let kappa = jd.canon_sense(wc);
    Some(-(kappa * side) == 1)
}

/// **Whether plane class `a`'s chord is met before `b`'s** turning from the `+θ` tangent inward at
/// the line whose direction across the cylinder is `r` ([`crate::planes::SharedRuling::radial`]) —
/// `arrangement::cyl_chart::Station::chords`' order, and the component join's round a ruling. Each
/// chord's direction is its class's normal turned about the axis, pointed into the cylinder
/// (against `r`); `a` comes first iff `(d_a × d_b)·m > 0`. Refused as
/// `WitnessNotRational` where the arithmetic cannot answer, and as `CylinderStagesDisagree` for two
/// chords along one direction — two secant classes through one line are two planes, so that is a
/// broken premise rather than a tie.
pub(crate) fn chord_before<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    r: &[N; 3],
    a: usize,
    b: usize,
) -> Result<bool, RejectReason> {
    use nacre_exact::{Orient, cross3};
    let m = def.dir();
    let inward = |c: usize| -> Option<[N; 3]> {
        let w = jd.world_rat(c)?;
        let d = cross3(&m, &[w[0].clone(), w[1].clone(), w[2].clone()])?;
        if nacre_exact::dot_sign(&d, r) == Orient::Positive {
            nacre_exact::vec_neg(&d)
        } else {
            Some(d)
        }
    };
    let (da, db) = inward(a)
        .zip(inward(b))
        .ok_or(RejectReason::WitnessNotRational)?;
    match nacre_exact::turn_sign(&da, &db, &m) {
        Orient::Positive => Ok(true),
        Orient::Negative => Ok(false),
        Orient::Zero => Err(RejectReason::CylinderStagesDisagree),
    }
}

/// Whether the axis of the cylinder `def` lies above class `wc` in the label frame (`wc`'s stored
/// normal) — the one side a lateral tangent to `wc` lies on, the cylinder bending to its axis on
/// both sides of the tangent line, and the side opposite the tangent line's radial (the rulings
/// road's grazes and the component join's half of a tangent plane round a ruling). `None` where
/// the class has no world statement.
pub(crate) fn axis_above<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    wc: usize,
    def: &nacre_exact::Cylinder<N>,
) -> Option<bool> {
    let w = jd.planes[wc].world.as_ref().ok()?;
    Some(w.sense.sign() * N::name_side(&w.name, &def.origin()).signum() > 0)
}

#[cfg(test)]
#[path = "../tests/cyl_geom.rs"]
mod tests;
