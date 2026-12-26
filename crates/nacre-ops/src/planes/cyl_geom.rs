use super::*;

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
pub(crate) fn plus_t_is_above(world: &WorldName, def: &nacre_topo::CylinderRat) -> bool {
    let [a, b, c, _] = world.name.coeff_ints();
    let along = nacre_exact::normal_sense(&[a, b, c], def.dir());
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
pub(crate) fn frame_faces_up_the_axis(
    plane: &WorkingPlane,
    def: &nacre_topo::CylinderRat,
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
pub(crate) fn stated_in_class(
    model: &Model,
    class: &WorkingCyl,
    cylinder: Handle<Surface>,
) -> Option<nacre_topo::CylinderRat> {
    if cylinder == class.surf {
        return Some(class.def.clone());
    }
    if !matches!(
        model.surface(cylinder),
        nacre_topo::Surface::Cylinder { .. }
    ) {
        return None;
    }
    let own = model.world_cylinder_rat(cylinder).ok()?;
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
pub(crate) fn axis_param_of_plane(
    coeffs: &[nacre_exact::Rat; 4],
    def: &nacre_topo::CylinderRat,
) -> Option<nacre_exact::Rat> {
    nacre_exact::axis_param_of_plane(coeffs, &def.origin(), &def.dir())
}

/// **The band of its own axis a cylinder's closed trace on the plane `coeffs` sweeps** —
/// `[t − Δ, t + Δ]` in the axis parameter of the raw `def.dir()`, about the plane's axis meet `t`.
/// A point of the cylinder is `o + s·m + r·û` (`û` a unit radial vector), and on the plane
/// `s = t − r(n·û)/(n·m)`; `n·û` peaks at `|n⊥|`, the normal off the axis, so `Δ = r|n⊥|/|n·m|`,
/// formed as `Δ²` and rounded outward ([`nacre_exact::sqrt_upper_rat`]) — never narrower than the
/// ellipse. Across the axis `Δ = 0`: the circle's own `[t, t]`, with no radius asked. `None` is a
/// plane along the axis, `Rat` overflow, or a radius wider than `Rat` on an oblique plane.
pub(crate) fn trace_band(
    coeffs: &[nacre_exact::Rat; 4],
    def: &nacre_topo::CylinderRat,
) -> Option<[nacre_exact::Rat; 2]> {
    let n = [coeffs[0], coeffs[1], coeffs[2]];
    let m = def.dir();
    let t = axis_param_of_plane(coeffs, def)?;
    if class_carries_circle(&n, &m) {
        return Some([t, t]);
    }
    let nperp = nacre_exact::off_axis_rat(&n, &m)?;
    let nm = nacre_exact::dot_rat(&n, &m)?;
    let nm2 = nm.checked_mul(nm)?;
    let delta2 = def
        .r2()
        .narrow()?
        .checked_mul(nacre_exact::dot_rat(&nperp, &nperp)?)?
        .checked_mul(nacre_exact::Rat::new(nm2.denom(), nm2.numer())?)?;
    let delta = nacre_exact::sqrt_upper_rat(delta2)?;
    Some([t.checked_sub(delta)?, t.checked_add(delta)?])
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
/// whole or in arcs, which the roads above ask this of before they read a circle; a result face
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
pub(crate) fn class_carries_circle(n: &[nacre_exact::Rat; 3], dir: &[nacre_exact::Rat; 3]) -> bool {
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
pub(crate) fn across_axis_plane(
    planes: impl IntoIterator<Item = [nacre_exact::Rat; 4]>,
    def: &nacre_topo::CylinderRat,
) -> Option<[nacre_exact::Rat; 4]> {
    let m = def.dir();
    planes
        .into_iter()
        .find(|w| class_carries_circle(&[w[0], w[1], w[2]], &m))
}

/// **The plane of a point's name whose section places the point along its generator** — one not
/// along the axis: a plane across it where the name holds one ([`across_axis_plane`] — a circle
/// stands at one height on every generator, so two such points compare with no generator), else an
/// oblique one, whose section passes the point on its generator too. `None` when every plane of the
/// name runs along the axis.
pub(crate) fn section_plane(
    planes: impl IntoIterator<Item = [nacre_exact::Rat; 4]>,
    def: &nacre_topo::CylinderRat,
) -> Option<[nacre_exact::Rat; 4]> {
    let m = def.dir();
    let planes: Vec<[nacre_exact::Rat; 4]> = planes.into_iter().collect();
    across_axis_plane(planes.iter().copied(), def).or_else(|| {
        planes.into_iter().find(|w| {
            nacre_exact::axis_relation(&[w[0], w[1], w[2]], &m)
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
pub(super) fn lateral_axial_reach(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_topo::CylinderRat,
) -> Option<[nacre_exact::Rat; 2]> {
    let mut hull: Option<[nacre_exact::Rat; 2]> = None;
    for w in lateral_boundary_sections(model, face, def)? {
        let [lo, hi] = trace_band(&w, def)?;
        hull = Some(match hull {
            None => [lo, hi],
            Some([a, b]) => [a.min(lo), b.max(hi)],
        });
    }
    for other in pair_neighbours(model, face) {
        let [lo, hi] = neighbour_band(model, other, def)?;
        hull = Some(match hull {
            None => [lo, hi],
            Some([a, b]) => [a.min(lo), b.max(hi)],
        });
    }
    let [lo, hi] = hull?;
    (lo < hi).then_some([lo, hi])
}

/// **The planes whose sections bound a lateral face** — the world coefficients of every boundary
/// carrier not along the axis (a rim's, an arc's: a circle's or an ellipse's), each once, over every
/// loop. An edge on another cylinder too is on no plane, and is not among them ([`pair_neighbours`]).
/// `None` where a carrier has no narrow world description.
pub(crate) fn lateral_boundary_sections(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_topo::CylinderRat,
) -> Option<Vec<[nacre_exact::Rat; 4]>> {
    let m = def.dir();
    let mut out: Vec<[nacre_exact::Rat; 4]> = Vec::new();
    for he in std::iter::once(&face.outer)
        .chain(&face.inner)
        .flat_map(|l| &l.half_edges)
    {
        let carrier = boundary_carrier(model, face, he);
        if is_cylinder(model, carrier) {
            continue;
        }
        let coeffs = world_narrow(model, carrier).ok()?;
        if nacre_exact::axis_relation(&[coeffs[0], coeffs[1], coeffs[2]], &m)
            != nacre_exact::AxisRelation::Along
            && !out.contains(&coeffs)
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
pub(super) fn neighbour_band(
    model: &Model,
    other: Handle<Surface>,
    def: &nacre_topo::CylinderRat,
) -> Option<[nacre_exact::Rat; 2]> {
    pair_band(&super::corners::world_cylinder(model, other).ok()?, def)
}

/// **The band of the axis of `def` its curve with `other` lies in**, as axis parameters rounded
/// outward. The two axes are not parallel. `None` where the arithmetic runs out of width.
///
/// With `m` this axis' direction and `d` the other's, write `n = m − k·d` for the part of `m` across
/// `d`, where `k = m·d/|d|²`, and `e` for the part of `d` across `m`. Then `m·sin² = n + k·e`, `sin²`
/// that of the angle between the two. A point `p` of the curve is on both cylinders. So `n·p` is
/// within `r_d·|n|` of its value on the other axis, and `e·p` within `r_m·|e|` of its value on this one.
fn pair_band(
    other: &nacre_topo::CylinderRat,
    def: &nacre_topo::CylinderRat,
) -> Option<[nacre_exact::Rat; 2]> {
    use nacre_exact::{Rat, dot_rat, off_axis_rat, sqrt_upper_rat};
    let (d, m) = (other.dir(), def.dir());
    let (n, e) = (off_axis_rat(&m, &d)?, off_axis_rat(&d, &m)?);
    let (zero, one) = (Rat::from_int(0), Rat::from_int(1));
    let inverse = |x: Rat| Rat::new(x.denom(), x.numer());
    let (mm, md) = (dot_rat(&m, &m)?, dot_rat(&m, &d)?);
    let k = md.checked_mul(inverse(dot_rat(&d, &d)?)?)?;
    let sin2 = one.checked_sub(k.checked_mul(md)?.checked_mul(inverse(mm)?)?)?;
    // `r·|v|`, rounded up.
    let reach = |r2: &nacre_exact::BigRat, v: &[Rat; 3]| {
        sqrt_upper_rat(r2.narrow()?.checked_mul(dot_rat(v, v)?)?)
    };
    let lean = if k == zero {
        zero
    } else {
        reach(def.r2(), &e)?.checked_mul(k.max(zero.checked_sub(k)?))?
    };
    let half = reach(other.r2(), &n)?.checked_add(lean)?;
    let between = nacre_exact::vec_sub_rat(&other.origin(), &def.origin())?;
    let middle = dot_rat(&n, &between)?;
    let scale = inverse(mm.checked_mul(sin2)?)?;
    Some([
        middle.checked_sub(half)?.checked_mul(scale)?,
        middle.checked_add(half)?.checked_mul(scale)?,
    ])
}

fn is_cylinder(model: &Model, h: Handle<Surface>) -> bool {
    matches!(model.surface(h), nacre_topo::Surface::Cylinder { .. })
}

/// **Is a boundary carrier of a face of `def` a cylinder on a parallel axis?** — the edge on it is
/// then a ruling, as one on a wall along the axis is.
fn is_parallel_cylinder(model: &Model, h: Handle<Surface>, def: &nacre_topo::CylinderRat) -> bool {
    is_cylinder(model, h)
        && super::corners::world_cylinder(model, h)
            .is_ok_and(|c| nacre_exact::parallel_rat(&c.dir(), &def.dir()))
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
pub(super) fn lateral_t_range(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_topo::CylinderRat,
) -> Option<[nacre_exact::Rat; 2]> {
    let ts = lateral_circle_heights(model, face, def)?;
    let (lo, hi) = (ts.iter().min()?, ts.iter().max()?);
    (lo < hi).then_some([*lo, *hi])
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
pub(super) fn lateral_circle_heights(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_topo::CylinderRat,
) -> Option<Vec<nacre_exact::Rat>> {
    use nacre_exact::Rat;
    let m = def.dir();
    let mut ts: Vec<Rat> = Vec::new();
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
        let coeffs = world_narrow(model, cap).ok()?;
        // A carrier parallel to the axis is a ruling's wall: it has no station and is not one.
        // An oblique carrier's section has no one height, so the question has no answer.
        match nacre_exact::axis_relation(&[coeffs[0], coeffs[1], coeffs[2]], &m) {
            nacre_exact::AxisRelation::Along => continue,
            nacre_exact::AxisRelation::Oblique => return None,
            nacre_exact::AxisRelation::Across => {}
        }
        let t = axis_param_of_plane(&coeffs, def)?;
        if !ts.contains(&t) {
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
pub(super) fn lateral_theta_extent(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_topo::CylinderRat,
) -> Theta {
    rim_arc_union(model, face, def).map_or(Theta::Whole, Theta::Arc)
}

/// [`lateral_theta_extent`]'s union, `None` where it reads the whole circle.
fn rim_arc_union(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_topo::CylinderRat,
) -> Option<RimArc> {
    use nacre_exact::Rat;
    use nacre_topo::Vertex;
    let m = def.dir();
    let radial =
        |vh: Handle<Vertex>, cap: [Rat; 4]| rim_radial(model, face, def, vh, &cap).ok()?.as_rat();
    let mut acc: Option<RimArc> = None;
    for he in &face.outer.half_edges {
        let carrier = boundary_carrier(model, face, he);
        if is_parallel_cylinder(model, carrier, def) {
            continue; // a ruling
        }
        let coeffs = world_narrow(model, carrier).ok()?;
        if nacre_exact::axis_relation(&[coeffs[0], coeffs[1], coeffs[2]], &m)
            == nacre_exact::AxisRelation::Along
        {
            continue; // a ruling on a wall, not a rim
        }
        let [va, vb] = model.edge(he.edge).vertices;
        if va == vb {
            return None; // a whole rim: the whole circle
        }
        let arc = RimArc {
            from: radial(va, coeffs)?,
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
                    if arc != cur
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

/// A radial vector `r₀ + √c·r₁` — rational vectors and one radical. A rim corner's radial vector
/// is rational for a seam vertex and for a pierce corner whose root is; a wall off the axis cuts
/// the rim at an irrational root, and this is how such a corner is held without rounding it.
#[derive(Clone, Copy, Debug)]
pub(super) struct QuadVec {
    r0: [nacre_exact::Rat; 3],
    r1: [nacre_exact::Rat; 3],
    c: nacre_exact::Rat,
}

impl QuadVec {
    /// The vector itself when it is rational (no radical part, or a square radicand).
    pub(super) fn as_rat(&self) -> Option<[nacre_exact::Rat; 3]> {
        let mut out = [nacre_exact::Rat::from_int(0); 3];
        for (k, o) in out.iter_mut().enumerate() {
            *o = nacre_exact::QuadVal::new(self.r0[k], self.r1[k], self.c)?.as_rat()?;
        }
        Some(out)
    }

    /// `(self × v)·m` for a rational `v`.
    fn turn_to(
        &self,
        v: &[nacre_exact::Rat; 3],
        m: &[nacre_exact::Rat; 3],
    ) -> Option<nacre_exact::QuadVal> {
        let a = nacre_exact::dot_rat(&nacre_exact::cross3_rat(&self.r0, v)?, m)?;
        let b = nacre_exact::dot_rat(&nacre_exact::cross3_rat(&self.r1, v)?, m)?;
        nacre_exact::QuadVal::new(a, b, self.c)
    }

    /// `self · v` for a rational `v`.
    fn dot(&self, v: &[nacre_exact::Rat; 3]) -> Option<nacre_exact::QuadVal> {
        nacre_exact::QuadVal::new(
            nacre_exact::dot_rat(&self.r0, v)?,
            nacre_exact::dot_rat(&self.r1, v)?,
            self.c,
        )
    }

    /// The sign of `f(self, other)` for a bilinear `f` — `(u × v)·m` or `u·v` — over two radicals:
    /// `f(r₀,s₀) + √c·f(r₁,s₀) + √c′·f(r₀,s₁) + √(c·c′)·f(r₁,s₁)`.
    fn bilinear_sign(
        &self,
        other: &QuadVec,
        f: impl Fn(&[nacre_exact::Rat; 3], &[nacre_exact::Rat; 3]) -> Option<nacre_exact::Rat>,
    ) -> Option<nacre_exact::Orient> {
        nacre_exact::biquad_sign(
            f(&self.r0, &other.r0)?,
            f(&self.r1, &other.r0)?,
            f(&self.r0, &other.r1)?,
            f(&self.r1, &other.r1)?,
            self.c,
            other.c,
        )
    }
}

/// **A rim corner's radial vector** — the corner's direction off the axis: the corner minus the axis
/// point on its cap `cap`, less any part along the axis (none on a cap across it; an oblique cap
/// meets the axis away from the corner's own height). A pierce corner is the meet line's point at
/// its rank, held with its radical — the meet [`pierce_on`] solves, so a corner it cannot read
/// fails by its cause. One rule for both readers: [`lateral_theta_extent`] folds it to a rational
/// vector, [`lateral_cover_on_ruling`] reads it as it is.
///
/// `def` is the statement of the **face's own handle** ([`CylFaceInfo::stated`]): the corner's
/// `rank` counts from that statement's seam. The vector is the same whichever statement of the
/// surface the centre is read in.
pub(super) fn rim_radial(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_topo::CylinderRat,
    vh: Handle<nacre_topo::Vertex>,
    cap: &[nacre_exact::Rat; 4],
) -> Result<QuadVec, CornerFail> {
    use nacre_topo::Vertex;
    let (o, m) = (def.origin(), def.dir());
    let width = CornerFail::Width;
    let centre = nacre_exact::axis_plane_meet(cap, &o, &m).ok_or(width)?;
    let from_crossing = |(line, s): (nacre_exact::quad::MeetLine, nacre_exact::quad::QuadVal)| {
        let (b, d) = (line.base(), line.dir());
        let r0 = (|| {
            let along = nacre_exact::vec_add_rat(&b, &nacre_exact::vec_scale_rat(&d, s.a())?)?;
            nacre_exact::vec_sub_rat(&along, &centre)
        })()
        .ok_or(width)?;
        let r1 = nacre_exact::vec_scale_rat(&d, s.b()).ok_or(width)?;
        // Both parts off the axis: the projection is linear, and leaves a vector across the
        // axis as it is.
        Ok(QuadVec {
            r0: nacre_exact::off_axis_rat(&r0, &m).ok_or(width)?,
            r1: nacre_exact::off_axis_rat(&r1, &m).ok_or(width)?,
            c: s.c(),
        })
    };
    match *model.vertex(vh) {
        // A seam vertex ends only a whole rim (`[v, v]`), which both readers answer as the whole
        // circle before asking for a corner.
        Vertex::OnSeam(_) => Err(CornerFail::Shape),
        Vertex::Pierce {
            planes,
            cylinder,
            rank,
        } => {
            if cylinder != face.surface {
                return Err(CornerFail::Shape);
            }
            from_crossing(pierce_on(model, planes, def, rank)?)
        }
        // Two arcs of parallel cylinders meet at the corner. On axes that are not parallel the corner
        // has no radical spelling, and answers as one the rule cannot state.
        Vertex::CylinderPair {
            plane,
            cylinders,
            rank,
        } if cylinders.contains(&face.surface) => {
            from_crossing(super::corners::pair_on(model, plane, cylinders, rank)?)
        }
        Vertex::ThreePlane(_) | Vertex::CylinderPair { .. } | Vertex::PairCurve { .. } => {
            Err(CornerFail::Shape)
        }
    }
}

/// Whether the rim arc `from → to` (counter-clockwise about `m`) holds the directions just beside
/// the rational radial direction `x` — counter-clockwise of it (`ccw`), the arc **half-open** with
/// `from` in and `to` out, or clockwise of it, `from` out and `to` in. Half-open so that where two
/// arcs of one rim meet on the line — at the node between them — the rim is counted once, and an
/// arc that ends on the line is counted on the side it lies. [`arc_contains`]'s three-way reading,
/// over [`QuadVec`] ends.
fn arc_holds_beside(
    from: &QuadVec,
    to: &QuadVec,
    x: &[nacre_exact::Rat; 3],
    m: &[nacre_exact::Rat; 3],
    ccw: bool,
) -> Option<bool> {
    use nacre_exact::Orient;
    let turn = |u: &[nacre_exact::Rat; 3], v: &[nacre_exact::Rat; 3]| {
        nacre_exact::dot_rat(&nacre_exact::cross3_rat(u, v)?, m)
    };
    let ft = from.bilinear_sign(to, turn)?;
    let fx = from.turn_to(x, m)?.sign();
    // `(x × to)·m = −(to × x)·m`.
    let xt = -to.turn_to(x, m)?.sign();
    let held = match ft {
        Orient::Positive => fx != Orient::Negative && xt != Orient::Negative,
        Orient::Negative => !(xt == Orient::Negative && fx == Orient::Negative),
        Orient::Zero => {
            from.bilinear_sign(to, nacre_exact::dot_rat)? == Orient::Positive
                || fx != Orient::Negative
        }
    };
    let at_end = |end: &QuadVec, turn: Orient| -> Option<bool> {
        Some(turn == Orient::Zero && end.dot(x)?.sign() == Orient::Positive)
    };
    let out = if ccw {
        at_end(to, xt)?
    } else {
        at_end(from, fx)?
    };
    Some(held && !out)
}

/// A station of a lateral face on one ruling — the axis parameter where a boundary section stands
/// on the generator, and the plane of that section.
pub(crate) type Station = (nacre_exact::Rat, Handle<Surface>);

/// **Where a lateral face lies on one ruling** — the axis-parameter intervals the ruling through
/// `foot` (a point on the cylinder) shares with the face, in the parameter
/// [`axis_param_of_plane`] gives a station.
///
/// On its chart a lateral face is bounded by arcs of plane sections (each a graph over `θ`) and
/// rulings (`θ` fixed), so the vertical line `θ = θ₀` meets its boundary only where an arc's
/// angular range holds `θ₀` — at the height its section stands on that generator: those stations,
/// sorted, alternate in and out, and paired they are the face's stretches of the line. Every loop counts — a window is an inner loop, as the rim
/// opposite the outer loop is — which is what the face's angular extent and axial span, a
/// bounding rectangle, cannot say.
///
/// `None` is a face this cannot read, and the caller keeps its conservative answer: a corner off
/// the rational seam, a ruling edge on the line itself (its
/// plane holds the line — the face ends there, which is the gate's own question, not this one's),
/// or stations that do not pair.
pub(super) fn lateral_cover_on_ruling(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_topo::CylinderRat,
    stated: &nacre_topo::CylinderRat,
    foot: &[nacre_exact::Rat; 3],
) -> Option<Vec<[nacre_exact::Rat; 2]>> {
    let read = lateral_stations_on_ruling(model, face, def, stated, foot, None).ok()?;
    Some(read.iter().map(|p| [p[0].0, p[1].0]).collect())
}

/// **Where a lateral face lies on each side of one ruling** — `[ccw, cw]`: the axis-parameter
/// intervals over which the face holds the generators just counter-clockwise of the ruling through
/// `foot` (about the axis), and just clockwise of it, each end the [`Station`] it is. Both sides
/// together are where the face runs through the line (the knife's stretches,
/// [`super::LateralThrough`]); one side alone is where the line is the face's edge. The stations are
/// [`lateral_cover_on_ruling`]'s, each arc counted on the side it lies ([`arc_holds_beside`]); a
/// ruling edge on the line is the face's boundary there and a seam on it is no boundary at all, so
/// neither is a station. `Err` is a face this cannot read, by its cause
/// ([`lateral_stations_on_ruling`]).
pub(super) fn lateral_sides_on_ruling(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_topo::CylinderRat,
    stated: &nacre_topo::CylinderRat,
    foot: &[nacre_exact::Rat; 3],
) -> Result<[Vec<[Station; 2]>; 2], RejectReason> {
    Ok([
        lateral_stations_on_ruling(model, face, def, stated, foot, Some(true))?,
        lateral_stations_on_ruling(model, face, def, stated, foot, Some(false))?,
    ])
}

/// The stations both readings above pair: `beside` `None` is the cover (counter-clockwise
/// half-open, and a ruling edge on the line unread), `Some(ccw)` one side of the line.
///
/// `Err` names why the face could not be read, as the gate names everything it forms: a value
/// `Rat` does not hold is width ([`RejectReason::WitnessNotRational`]); a neighbour with no world
/// statement, or a corner [`rim_radial`] cannot state, by the corner reader's cause
/// ([`CornerFail::stated_reason`]); and a shape this reading does not spell — an edge on another
/// cylinder that is not parallel, or, in the cover, on the face's own (a seam), a corner it cannot spell, stations that
/// do not pair, the cover's ruling edge on the line — is the lateral the gate could not read,
/// [`RejectReason::CylinderGateUndecided`].
///
/// Two statements of the one surface come in. `def` is the class's: the stations' heights are its
/// axis parameters and `beside` turns about its axis. `stated` is the face's own handle's
/// ([`CylFaceInfo::stated`]): an arc's two vertices run counter-clockwise about **its** axis and
/// its corners rank from its seam, so each arc is read there, on the side of the line that
/// `beside` is in that statement. The cover's half-open side is not turned: it is counter-clockwise
/// about the face's own axis. The two sides differ only for a face that touches the line at one
/// vertex, its two boundary arcs leaving it the same way — a stretch of no length against none,
/// which the tangency rows' `on_face` reads (`cyl_gate::tangency_rows`); no fixture has one (todo).
fn lateral_stations_on_ruling(
    model: &Model,
    face: &nacre_topo::Face,
    def: &nacre_topo::CylinderRat,
    stated: &nacre_topo::CylinderRat,
    foot: &[nacre_exact::Rat; 3],
    beside: Option<bool>,
) -> Result<Vec<[Station; 2]>, RejectReason> {
    let width = RejectReason::WitnessNotRational;
    let unread = RejectReason::CylinderGateUndecided;
    let (o, m) = (def.origin(), def.dir());
    let own_m = stated.dir();
    let own_side = beside.map(|ccw| ccw != axes_oppose(&own_m, &m));
    // The ruling's radial direction: `foot − o` off the axis.
    let w = nacre_exact::vec_sub_rat(foot, &o).ok_or(width)?;
    let x = nacre_exact::off_axis_rat(&w, &m).ok_or(width)?;
    // The generator's point at the axis origin's height, `o + x`: a section's height on this
    // generator is where the plane meets it — for a plane across the axis, its height everywhere.
    let g = nacre_exact::vec_add_rat(&o, &x).ok_or(width)?;
    let mut stations: Vec<Station> = Vec::new();
    for lp in std::iter::once(&face.outer).chain(face.inner.iter()) {
        for he in &lp.half_edges {
            let e = model.edge(he.edge);
            let [a, b] = e.surfaces;
            let other = if a == face.surface { b } else { a };
            if other == face.surface && beside.is_some() {
                continue; // a seam: the face runs on across it
            }
            if is_cylinder(model, other) {
                // Another cylinder on a parallel axis: a ruling edge, read as a wall's below.
                let c = super::corners::world_cylinder(model, other).map_err(|_| unread)?;
                let on_line = || {
                    nacre_exact::quad::cylinder_radial_side(foot, &c.origin(), &c.dir(), c.r2())
                        == nacre_exact::Orient::Zero
                };
                if !nacre_exact::parallel_rat(&c.dir(), &m) || beside.is_none() && on_line() {
                    return Err(unread);
                }
                continue;
            }
            let coeffs =
                world_narrow(model, other).map_err(|f| f.stated_reason().unwrap_or(unread))?;
            let n = [coeffs[0], coeffs[1], coeffs[2]];
            if nacre_exact::axis_relation(&n, &m) == nacre_exact::AxisRelation::Along {
                // A ruling edge: off the line it never meets it; on it, the face ends there.
                if nacre_exact::plane_side_rat(&coeffs, foot) == nacre_exact::Orient::Zero
                    && beside.is_none()
                {
                    return Err(unread);
                }
            } else {
                let [va, vb] = e.vertices;
                let radial = |vh| {
                    rim_radial(model, face, stated, vh, &coeffs)
                        .map_err(|f| f.stated_reason().unwrap_or(unread))
                };
                let held = va == vb
                    || arc_holds_beside(
                        &radial(va)?,
                        &radial(vb)?,
                        &x,
                        &own_m,
                        own_side.unwrap_or(true),
                    )
                    .ok_or(width)?;
                if held {
                    stations.push((
                        nacre_exact::axis_param_of_plane(&coeffs, &g, &m).ok_or(width)?,
                        other,
                    ));
                }
            }
        }
    }
    if !stations.len().is_multiple_of(2) {
        return Err(unread);
    }
    stations.sort_unstable_by_key(|&(h, _)| h);
    Ok(stations.chunks(2).map(|p| [p[0], p[1]]).collect())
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
pub(super) fn arc_extent(
    theta: &Theta,
    r2: &nacre_exact::BigRat,
    axis: &[nacre_exact::Rat; 3],
    d: &[nacre_exact::Rat; 3],
) -> Option<(
    nacre_exact::Rat,
    nacre_exact::Rat,
    nacre_exact::Rat,
    nacre_exact::Rat,
)> {
    use nacre_exact::Rat;
    let zero = Rat::from_int(0);
    // `d⊥`, `d` off the axis: the direction of the radial term's peak.
    let dperp = nacre_exact::off_axis_rat(d, axis)?;
    let dperp2 = nacre_exact::dot_rat(&dperp, &dperp)?;
    // The radial peak `ρ² = r²|d⊥|²`, formed only by a side that reaches it: a wide square (`r2`
    // past `Rat`) declines there, and an end an arc stops at — or one direction — needs no radius.
    let rho2 = || r2.narrow()?.checked_mul(dperp2);
    match theta {
        _ if dperp2 == zero => Some((zero, zero, zero, zero)), // `d ∥ axis`
        Theta::Whole => {
            let rho2 = rho2()?;
            Some((zero, rho2, zero, rho2))
        }
        Theta::At(x) => {
            let dx = nacre_exact::dot_rat(d, x)?;
            Some((dx, zero, dx, zero))
        }
        Theta::Arc(arc) => {
            let (f, t) = (
                nacre_exact::dot_rat(d, &arc.from)?,
                nacre_exact::dot_rat(d, &arc.to)?,
            );
            let (hi_off, hi_rad) = if arc_contains(arc, &rat_dir(&dperp), axis)? {
                (zero, rho2()?)
            } else {
                (f.max(t), zero)
            };
            let neg = nacre_exact::vec_neg_rat(&dperp)?;
            let (lo_off, lo_rad) = if arc_contains(arc, &rat_dir(&neg), axis)? {
                (zero, rho2()?)
            } else {
                (f.min(t), zero)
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
pub(crate) fn plus_theta_is_above(
    jd: &Judge<'_, WorkingPlane>,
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
pub(crate) fn chord_before(
    jd: &Judge<'_, WorkingPlane>,
    def: &nacre_topo::CylinderRat,
    r: &[nacre_exact::Rat; 3],
    a: usize,
    b: usize,
) -> Result<bool, RejectReason> {
    use nacre_exact::{Orient, Rat, cross3_rat};
    let m = def.dir();
    let inward = |c: usize| -> Option<[Rat; 3]> {
        let w = jd.world_rat(c)?;
        let d = cross3_rat(&m, &[w[0], w[1], w[2]])?;
        if nacre_exact::dot_sign_rat(&d, r) == Orient::Positive {
            nacre_exact::vec_neg_rat(&d)
        } else {
            Some(d)
        }
    };
    let (da, db) = inward(a)
        .zip(inward(b))
        .ok_or(RejectReason::WitnessNotRational)?;
    match nacre_exact::turn_sign_rat(&da, &db, &m) {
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
pub(crate) fn axis_above(
    jd: &Judge<'_, WorkingPlane>,
    wc: usize,
    def: &nacre_topo::CylinderRat,
) -> Option<bool> {
    let w = jd.planes[wc].world.as_ref().ok()?;
    Some(w.sense.sign() * nacre_exact::plane_residual_sign(&w.name, def.origin()) > 0)
}

#[cfg(test)]
#[path = "../tests/cyl_geom.rs"]
mod tests;
