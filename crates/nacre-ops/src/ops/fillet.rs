use super::*;
use crate::construct::RatFrame;

/// **Why a fillet was refused** — one name per cause, each the operation's own.
///
/// `edge` is the edge's position in [`Operation::Fillet`]'s `edges`. A boolean that places a tool,
/// or asks whether the tool lies wholly in what it rounds, refuses through [`OpError::Boolean`], as
/// any boolean does.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum FilletRefusal {
    /// `edges` is empty.
    NoEdges,
    /// `edges` names one edge twice, at positions `a` and `b`.
    DuplicateEdge { a: usize, b: usize },
    /// The radius is zero, negative or not a number.
    RadiusNotPositive,
    /// The radius has no rational truth (`Rat::from_decimal` — `~1e38` above, `~1e-22` below).
    RadiusOutsideDecimalWindow,
    /// The edge is not used by two faces of the solid's shells.
    EdgeNotOfSolid { edge: usize },
    /// The edge is not a straight edge between two plane faces: a face beside it is curved, an end
    /// of it is not a three-plane point, or its two ends are one point.
    NotStraightBetweenPlanes { edge: usize },
    /// A plane at the edge or at its ends has no narrow world name — no world name
    /// ([`nacre::topo::Model::world_plane_name`](nacre_topo::Model::world_plane_name)), or a wide one
    /// ([`nacre::exact::PlaneName::narrow`](nacre_exact::PlaneName::narrow) is `None`) —, so the
    /// fillet has no rational frame to build in.
    PlaneUnstated { edge: usize },
    /// A face beside the edge has an irrational unit normal (`x + y = 1`), so the tool's centre
    /// is irrational.
    NormalNotRational { edge: usize },
    /// The two faces do not meet at a right angle: the tool's arc would not be a whole number of
    /// quarter turns ([`OpError::ArcSweepNotQuarterTurn`]'s wall).
    NotRightAngle { edge: usize },
    /// A face at an end of the edge does not stand square to it, so a tool ending square there
    /// would stop short of it or run into it.
    EndNotSquare { edge: usize },
    /// The band of width `radius` beside the edge does not lie on `face`: material or a void
    /// reaches it from the wrong side — the radius is wider than the face, or a step or a groove is
    /// beside the edge.
    StripNotOnFace { edge: usize, face: Handle<Face> },
    /// The tool reaches past what it rounds: on a convex edge part of it is not material (the
    /// walls at the corner thinner than `radius·(1 − 1/√2)`, a hole), on a concave edge part of it
    /// is.
    ToolCrossesBoundary { edge: usize },
    /// The radius neighbourhoods of two edges overlap — for each edge, the square of side `radius`
    /// beside it and its mirrors across the edge's two faces —, so the two are not filleted in one
    /// operation: two edges at one corner of a box (a vertex blend, which this operation does not
    /// build), or the inner and outer edge of an L two thick at radius 3, whose roundings would not
    /// touch.
    NeighbourhoodsMeet { a: usize, b: usize },
    /// The boolean engine refused a question the fillet asks of it: whether a band beside an edge
    /// lies on its face, or whether two edges' radius neighbourhoods meet. The refusal is the
    /// [`source`](std::error::Error::source).
    // Unreached in the suite.
    ProbeUndecided(BoolError),
    /// Rounding an edge left other than one solid — the rounding cuts a part off the body, as a
    /// boss standing on the rounded corner.
    ResultNotOneSolid { solids: usize },
}

impl std::fmt::Display for FilletRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NoEdges => f.write_str("the fillet names no edge"),
            Self::DuplicateEdge { a, b } => {
                write!(f, "edges {a} and {b} of the fillet are one edge")
            }
            Self::RadiusNotPositive => f.write_str("the fillet radius is not positive"),
            Self::RadiusOutsideDecimalWindow => {
                f.write_str("the fillet radius is outside the decimal window")
            }
            Self::EdgeNotOfSolid { edge } => write!(f, "edge {edge} is not an edge of the solid"),
            Self::NotStraightBetweenPlanes { edge } => {
                write!(f, "edge {edge} is not a straight edge between two planes")
            }
            Self::PlaneUnstated { edge } => {
                write!(f, "a plane at edge {edge} has no narrow world name")
            }
            Self::NormalNotRational { edge } => {
                write!(f, "a face beside edge {edge} has an irrational unit normal")
            }
            Self::NotRightAngle { edge } => {
                write!(
                    f,
                    "the faces beside edge {edge} do not meet at a right angle"
                )
            }
            Self::EndNotSquare { edge } => {
                write!(f, "a face at an end of edge {edge} is not square to it")
            }
            Self::StripNotOnFace { edge, face } => write!(
                f,
                "the band of the radius beside edge {edge} does not lie on face {}",
                face.index()
            ),
            Self::ToolCrossesBoundary { edge } => {
                write!(f, "the tool of edge {edge} reaches past what it rounds")
            }
            Self::NeighbourhoodsMeet { a, b } => {
                write!(f, "the radius neighbourhoods of edges {a} and {b} meet")
            }
            Self::ProbeUndecided(_) => f.write_str("a probe of the fillet was refused"),
            Self::ResultNotOneSolid { solids } => {
                write!(f, "the fillet left {solids} solids")
            }
        }
    }
}

impl std::error::Error for FilletRefusal {
    // A refusal that wraps another cause says its own context and hands the cause on as the
    // source, as `StepError::Io` does.
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::ProbeUndecided(e) => Some(e),
            _ => None,
        }
    }
}

/// **One edge read for its fillet**, in exact rationals: the frame `(origin; d₁, d₂)` whose
/// `ŵ = d₁ × d₂` runs the edge's length from `origin`, and which side of the two faces the
/// material is on.
#[derive(Clone, Debug)]
struct Wedge {
    /// The edge's end the sweep starts from: the one the other end lies along `+ŵ` of.
    origin: [Rat; 3],
    /// Into face `faces[0]` from the edge, square to it.
    d1: [Rat; 3],
    /// Into face `faces[1]`.
    d2: [Rat; 3],
    length: Rat,
    /// The material is on the corner's side — the tool is cut away rather than added.
    convex: bool,
    faces: [Handle<Face>; 2],
    planes: [[Rat; 4]; 2],
}

fn sub3(a: &[Rat; 3], b: &[Rat; 3]) -> Option<[Rat; 3]> {
    Some([
        a[0].checked_sub(b[0])?,
        a[1].checked_sub(b[1])?,
        a[2].checked_sub(b[2])?,
    ])
}

fn scale3(v: &[Rat; 3], k: Rat) -> Option<[Rat; 3]> {
    Some([
        v[0].checked_mul(k)?,
        v[1].checked_mul(k)?,
        v[2].checked_mul(k)?,
    ])
}

/// The overflow every rational step here can end in: the frame has no exact form to build in.
fn wide() -> OpError {
    OpError::PlaneWithoutExactForm
}

fn refused(r: FilletRefusal) -> OpError {
    OpError::Fillet(r)
}

/// Every face of `solid`, outer shell and cavities.
fn solid_faces(model: &Model, solid: Handle<Solid>) -> Vec<Handle<Face>> {
    let s = model.solid(solid);
    std::iter::once(s.outer)
        .chain(s.cavities.iter().copied())
        .flat_map(|sh| model.shell(sh).faces.iter().copied())
        .collect()
}

fn half_edges(face: &Face) -> impl Iterator<Item = &HalfEdge> {
    std::iter::once(&face.outer)
        .chain(face.inner.iter())
        .flat_map(|l| l.half_edges.iter())
}

/// A plane's world statement in `Rat` — its narrow coefficients and the way they face
/// ([`crate::planes::WorldName`]) — or [`FilletRefusal::PlaneUnstated`]: the fillet builds in the
/// world's rational frame.
fn stated(
    model: &Model,
    plane: Handle<Surface>,
    edge: usize,
) -> Result<([Rat; 4], Orientation), OpError> {
    let unstated = || refused(FilletRefusal::PlaneUnstated { edge });
    let w = crate::planes::WorldName::of(model, plane).map_err(|_| unstated())?;
    Ok((*w.name.narrow().ok_or_else(unstated)?, w.sense))
}

/// A plane face's world statement ([`stated`]) and its outward unit normal: the statement's
/// normal, scaled to unit, times its sense and the face's orientation — the truth, not a cache.
/// `face` lies on a plane: [`wedge`] asks that before any statement is read.
fn outward(
    model: &Model,
    face: Handle<Face>,
    edge: usize,
) -> Result<([Rat; 4], [Rat; 3]), OpError> {
    let f = model.face(face);
    let (c, sense) = stated(model, f.surface, edge)?;
    let n = [c[0], c[1], c[2]];
    let len = nacre_exact::sqrt_rat(nacre_exact::dot3_rat(&n, &n).ok_or_else(wide)?)
        .ok_or(refused(FilletRefusal::NormalNotRational { edge }))?;
    let sign = Rat::from_int(i128::from(sense.sign() * f.orientation.sign()));
    let k = Rat::new(len.denom(), len.numer())
        .and_then(|inv| inv.checked_mul(sign))
        .ok_or_else(wide)?;
    Ok((c, scale3(&n, k).ok_or_else(wide)?))
}

/// The world point of a three-plane vertex on `planes`, exactly.
fn corner(model: &Model, planes: [Handle<Surface>; 3], edge: usize) -> Result<[Rat; 3], OpError> {
    let mut rows = [[Rat::from_int(0); 4]; 3];
    for (row, s) in rows.iter_mut().zip(planes) {
        *row = stated(model, s, edge)?.0;
    }
    nacre_exact::three_planes_rat(rows).ok_or_else(wide)
}

/// **Read `e` as a straight right-angle edge between two plane faces of `solid`.**
///
/// The two faces are the ones whose loops use it; each one's outward unit normal `nᵢ` is read off
/// its world name. With `n₁ · n₂ = 0`, `t = n₁ × n₂` is a unit along the edge, and the direction
/// into face `i` is `dᵢ = nᵢ × tᵢ`, `tᵢ` being the way that face's loop walks the edge — a face's
/// outer loop runs counter-clockwise about its outward normal and its holes the other way, so the
/// face lies to the left of every half-edge. The corner is convex when face 2 leaves the edge
/// against face 1's outward normal (`n₁ · d₂ < 0`).
fn wedge(
    model: &Model,
    solid: Handle<Solid>,
    e: Handle<Edge>,
    edge: usize,
) -> Result<Wedge, OpError> {
    let faces = solid_faces(model, solid);
    let uses: Vec<(Handle<Face>, HalfEdge)> = faces
        .iter()
        .flat_map(|&fh| {
            half_edges(model.face(fh))
                .filter(|he| he.edge == e)
                .map(move |he| (fh, *he))
                .collect::<Vec<_>>()
        })
        .collect();
    let [(f1, he1), (f2, he2)] = uses[..] else {
        return Err(refused(FilletRefusal::EdgeNotOfSolid { edge }));
    };
    // What the edge is — two plane faces, two three-plane ends — is asked of the truth's kinds
    // before any world statement is read, so a turned body gets the same name as a square one.
    let ends = model.edge(e).vertices;
    let not_straight = || refused(FilletRefusal::NotStraightBetweenPlanes { edge });
    let (Vertex::ThreePlane(at0), Vertex::ThreePlane(at1)) =
        (*model.vertex(ends[0]), *model.vertex(ends[1]))
    else {
        return Err(not_straight());
    };
    let on_plane =
        |f: Handle<Face>| matches!(model.surface(model.face(f).surface), Surface::Plane { .. });
    if ends[0] == ends[1] || !on_plane(f1) || !on_plane(f2) {
        return Err(not_straight());
    }
    let ((name1, n1), (name2, n2)) = (outward(model, f1, edge)?, outward(model, f2, edge)?);
    let (p0, p1) = (corner(model, at0, edge)?, corner(model, at1, edge)?);
    let zero = Rat::from_int(0);
    if nacre_exact::dot3_rat(&n1, &n2).ok_or_else(wide)? != zero {
        return Err(refused(FilletRefusal::NotRightAngle { edge }));
    }
    let t = nacre_exact::cross3_rat(&n1, &n2).ok_or_else(wide)?;
    let run = sub3(&p1, &p0).ok_or_else(wide)?;
    let along = nacre_exact::dot3_rat(&run, &t).ok_or_else(wide)?;
    // `run` joins two points of the faces' meet line and `t` is a unit (`n₁ ⊥ n₂`, both unit), so
    // this is zero only where the edge's two ends are one point — the check above, asked of the
    // points. Unreached in the suite.
    if along == zero {
        return Err(not_straight());
    }
    // The way a half-edge walks the edge, as a multiple of `t`.
    let walk = |he: HalfEdge| -> Option<[Rat; 3]> {
        let k = if he.forward == (along > zero) { 1 } else { -1 };
        scale3(&t, Rat::from_int(k))
    };
    let d1 = nacre_exact::cross3_rat(&n1, &walk(he1).ok_or_else(wide)?).ok_or_else(wide)?;
    let d2 = nacre_exact::cross3_rat(&n2, &walk(he2).ok_or_else(wide)?).ok_or_else(wide)?;
    let convex = nacre_exact::dot3_rat(&n1, &d2).ok_or_else(wide)? < zero;
    let w = nacre_exact::cross3_rat(&d1, &d2).ok_or_else(wide)?;
    let s = nacre_exact::dot3_rat(&run, &w).ok_or_else(wide)?;
    let (origin, length) = if s > zero {
        (p0, s)
    } else {
        (p1, zero.checked_sub(s).ok_or_else(wide)?)
    };
    // Each end: every other face meeting there stands square to the edge — its normal along `t`.
    for &v in &ends {
        for &fh in &faces {
            if fh == f1 || fh == f2 {
                continue;
            }
            let face = model.face(fh);
            let meets = half_edges(face).any(|he| model.edge(he.edge).vertices.contains(&v));
            if !meets {
                continue;
            }
            let square = matches!(model.surface(face.surface), Surface::Plane { .. }) && {
                let (c, _) = stated(model, face.surface, edge)?;
                nacre_exact::cross3_rat(&[c[0], c[1], c[2]], &t).ok_or_else(wide)? == [zero; 3]
            };
            if !square {
                return Err(refused(FilletRefusal::EndNotSquare { edge }));
            }
        }
    }
    Ok(Wedge {
        origin,
        d1,
        d2,
        length,
        convex,
        faces: [f1, f2],
        planes: [name1, name2],
    })
}

/// A prism of `profile`, drawn in the wedge's frame `(origin; d₁, d₂)` and swept its length along
/// `ŵ` — every plane of it stated in the world, so a wall on a face's plane interns onto that
/// face's surface.
fn prism(model: &mut Model, w: &Wedge, profile: &Profile2d) -> Result<Handle<Solid>, OpError> {
    let frame = RatFrame::orthonormal(w.origin, w.d1, w.d2).ok_or_else(wide)?;
    let normal = frame.normal().ok_or_else(wide)?;
    let (outer, holes) =
        crate::construct::prism_rings_in(model, frame, profile, w.length, None).ok_or_else(wide)?;
    let normal = Vector3::from_array(normal.map(Rat::to_f64));
    build_prism(model, outer, holes, normal, None, None).map(|(s, _)| s)
}

/// The rectangle `[u₀, u₁] × [v₀, v₁]` of the wedge's frame.
fn rect(u: [Rat; 2], v: [Rat; 2]) -> Profile2d {
    Profile2d::from_rat_rings(
        vec![[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]],
        vec![],
    )
}

/// **The tool**: the corner square `[0, r]²` less the disk of radius `r` about `(r, r)`.
fn tool(r: Rat, r2: Rat) -> Profile2d {
    let zero = Rat::from_int(0);
    Profile2d::from_normalized_rings(
        Ring2d::normalized(
            vec![[zero, zero], [r, zero], [zero, r]],
            vec![
                Edge2d::Line,
                Edge2d::Arc {
                    center: [r, r],
                    r2,
                    ccw: false,
                },
                Edge2d::Line,
            ],
        ),
        vec![],
    )
}

/// The neighbourhood a fillet reads: the corner square and its two mirrors across the faces, as
/// one six-cornered ring.
fn neighbourhood(r: Rat) -> Option<Profile2d> {
    let zero = Rat::from_int(0);
    let m = zero.checked_sub(r)?;
    Some(Profile2d::from_rat_rings(
        vec![[zero, m], [r, m], [r, r], [m, r], [m, zero], [zero, zero]],
        vec![],
    ))
}

/// Which of `planes` a planar face of `solids` lies on, if any — read by narrow world coefficients
/// ([`crate::planes::world_narrow`]), which are one spelling per plane.
///
/// A face without them is not on any of them: a result face carries its plane class's
/// representative handle, the lowest face row's, and the class of a face on `planes[i]` holds the
/// body's face there and the probe's (the probe, the first operand, has the lowest rows) — both
/// stated.
fn face_on(model: &Model, solids: &[Handle<Solid>], planes: &[&[Rat; 4]]) -> Option<usize> {
    for &s in solids {
        for fh in solid_faces(model, s) {
            let surface = model.face(fh).surface;
            if !matches!(model.surface(surface), Surface::Plane { .. }) {
                continue;
            }
            let Ok(c) = crate::planes::world_narrow(model, surface) else {
                continue;
            };
            if let Some(i) = planes.iter().position(|p| **p == c) {
                return Some(i);
            }
        }
    }
    None
}

/// **The band and tool test**: does each face's band of width `r` beside the edge lie on that face
/// — material on the corner's side of it and none on the other, or the reverse for a concave
/// corner — and does the tool lie wholly in the material it cuts away, or wholly in the void it
/// fills?
///
/// Asked of the boolean engine. The bands, one probe per side: `K` is the corner square `[0, r]²`
/// (the corner's side of both bands) and `Bᵢ` its mirror across face `i` (the far side of band
/// `i`). A probe's result lies inside the probe, and the probe meets face `i`'s plane only in band
/// `i`, so a result face on that plane is the band touched, over an area, by the wrong state: a
/// void under it, material over it. The bands do not see past the tool: walls at the corner
/// thinner than `r·(1 − 1/√2)` pass them and the tool reaches through them, so the tool is asked
/// too — `T − S` (convex) or `T ∩ S` (concave) is empty, the tool touching the body only on the
/// bands and its caps.
///
/// The tool probe pairs the same two solids as the boolean that places the tool, so its refusal is
/// that boolean's, [`OpError::Boolean`]. Each probe's result is read and dropped: the live set
/// goes back to `live` after each.
fn band_test(
    model: &mut Model,
    solid: Handle<Solid>,
    w: &Wedge,
    edge: usize,
    r: Rat,
    tool: Handle<Solid>,
) -> Result<(), OpError> {
    let (zero, m) = (
        Rat::from_int(0),
        Rat::from_int(0).checked_sub(r).ok_or_else(wide)?,
    );
    let k = prism(model, w, &rect([zero, r], [zero, r]))?;
    let b1 = prism(model, w, &rect([zero, r], [m, zero]))?;
    let b2 = prism(model, w, &rect([m, zero], [zero, r]))?;
    let live = model.live_solids().to_vec();
    // Convex: no void under the bands (`K − S`), no material over them (`Bᵢ ∩ S`); concave the
    // mirror. The probe is the first operand ([`face_on`]). The last column says which faces'
    // planes each probe reads.
    let probes = if w.convex {
        [
            (BoolKind::Cut, k, solid, [true, true]),
            (BoolKind::Common, b1, solid, [true, false]),
            (BoolKind::Common, b2, solid, [false, true]),
        ]
    } else {
        [
            (BoolKind::Common, k, solid, [true, true]),
            (BoolKind::Cut, b1, solid, [true, false]),
            (BoolKind::Cut, b2, solid, [false, true]),
        ]
    };
    for (kind, a, b, reads) in probes {
        let out = crate::boolean::boolean(model, kind, a, b);
        model.restore_live(live.clone());
        let solids = out.map_err(|e| refused(FilletRefusal::ProbeUndecided(e)))?;
        let which: Vec<usize> = (0..2).filter(|&j| reads[j]).collect();
        let planes: Vec<&[Rat; 4]> = which.iter().map(|&j| &w.planes[j]).collect();
        if let Some(i) = face_on(model, &solids, &planes) {
            return Err(refused(FilletRefusal::StripNotOnFace {
                edge,
                face: w.faces[which[i]],
            }));
        }
    }
    let kind = if w.convex {
        BoolKind::Cut
    } else {
        BoolKind::Common
    };
    let out = crate::boolean::boolean(model, kind, tool, solid);
    model.restore_live(live);
    if !out.map_err(OpError::Boolean)?.is_empty() {
        return Err(refused(FilletRefusal::ToolCrossesBoundary { edge }));
    }
    Ok(())
}

/// **Fillet `edges` of `solid` with `radius`** — [`Operation::Fillet`].
///
/// Each edge is read ([`wedge`]), its tool built, and its bands and tool tested ([`band_test`]) on
/// the solid as given; edges whose neighbourhoods are apart are then filleted one after another
/// with those tools, so the order does not matter. Whatever refuses, the live set is the one it
/// found.
pub(crate) fn fillet(
    model: &mut Model,
    solid: Handle<Solid>,
    edges: &[Handle<Edge>],
    radius: f64,
) -> Result<Handle<Solid>, OpError> {
    if !model.live_solids().contains(&solid) {
        return Err(OpError::SolidNotLive);
    }
    if edges.is_empty() {
        return Err(refused(FilletRefusal::NoEdges));
    }
    for (b, e) in edges.iter().enumerate() {
        if let Some(a) = edges[..b].iter().position(|x| x == e) {
            return Err(refused(FilletRefusal::DuplicateEdge { a, b }));
        }
    }
    if radius.is_nan() || radius <= 0.0 {
        return Err(refused(FilletRefusal::RadiusNotPositive));
    }
    let r = Rat::from_decimal(radius).ok_or(refused(FilletRefusal::RadiusOutsideDecimalWindow))?;
    let r2 = r.checked_mul(r).ok_or_else(wide)?;
    let wedges = edges
        .iter()
        .enumerate()
        .map(|(i, &e)| wedge(model, solid, e, i))
        .collect::<Result<Vec<_>, _>>()?;
    let live = model.live_solids().to_vec();
    let out = place_tools(model, solid, &wedges, r, r2);
    if out.is_err() {
        model.restore_live(live);
    }
    out
}

/// The half of [`fillet()`] that pushes cells; its caller puts the live set back on any refusal.
fn place_tools(
    model: &mut Model,
    solid: Handle<Solid>,
    wedges: &[Wedge],
    r: Rat,
    r2: Rat,
) -> Result<Handle<Solid>, OpError> {
    let profile = tool(r, r2);
    let tools = wedges
        .iter()
        .map(|w| prism(model, w, &profile))
        .collect::<Result<Vec<_>, _>>()?;
    let live = model.live_solids().to_vec();
    for (i, (w, &t)) in wedges.iter().zip(&tools).enumerate() {
        band_test(model, solid, w, i, r, t)?;
        model.restore_live(live.clone());
    }
    if wedges.len() > 1 {
        let n = neighbourhood(r).ok_or_else(wide)?;
        let hoods = wedges
            .iter()
            .map(|w| prism(model, w, &n))
            .collect::<Result<Vec<_>, _>>()?;
        let probed = model.live_solids().to_vec();
        for a in 0..hoods.len() {
            for b in a + 1..hoods.len() {
                let out = crate::boolean::boolean(model, BoolKind::Common, hoods[a], hoods[b]);
                model.restore_live(probed.clone());
                if !out
                    .map_err(|e| refused(FilletRefusal::ProbeUndecided(e)))?
                    .is_empty()
                {
                    return Err(refused(FilletRefusal::NeighbourhoodsMeet { a, b }));
                }
            }
        }
        model.restore_live(live.clone());
    }
    let mut body = solid;
    for (w, t) in wedges.iter().zip(tools) {
        let kind = if w.convex {
            BoolKind::Cut
        } else {
            BoolKind::Fuse
        };
        // The tool probe asked this pair first for the first edge; a later edge pairs its tool
        // with the body the earlier ones left.
        let solids = crate::boolean::boolean(model, kind, body, t).map_err(OpError::Boolean)?;
        let [one] = solids[..] else {
            return Err(refused(FilletRefusal::ResultNotOneSolid {
                solids: solids.len(),
            }));
        };
        body = one;
    }
    Ok(body)
}

#[cfg(test)]
#[path = "../tests/fillet.rs"]
mod tests;
