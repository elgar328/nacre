use super::*;
/// **The definition of a corner where a straight wall meets an arc wall on a cap**: the wall's
/// plane and the cap's plane meet in a line, and that line crosses the arc's cylinder at this
/// point — [`Vertex::Pierce`], the same definition the boolean mints for its pierce corners.
///
/// The rank is this corner's ruling's place about the cylinder ([`crate::realize::wall_rulings`],
/// the order the realization reads): the wall and the cylinder are stated in one frame (they share
/// one motion — the prism's walls) and read with the hand that frame has in the world
/// ([`nacre_topo::ReadFrame`]), and the corner, carried along the axis to the plane the rulings'
/// feet are on ([`crate::realize::pair_feet_plane`]), is one ruling's foot. The cap only picks the
/// point on the ruling, so its frame is not asked. A wall tangent to the cylinder — a fillet's, a
/// slot's straight side — touches it along one ruling, rank 0.
pub(super) fn pierce_def(
    model: &Model,
    plane: Handle<Surface>,
    cap: Handle<Surface>,
    cylinder: Handle<Surface>,
    at: &[NumDef; 3],
) -> Result<Vertex, OpError> {
    let nacre_topo::Surface::Cylinder { def, motion } = model.surface(cylinder) else {
        return Err(OpError::DegenerateGeometry);
    };
    if model.surface_motion(plane) != *motion {
        return Err(OpError::PlaneWithoutExactForm);
    }
    let wall = model
        .surface_name(plane)
        .and_then(|n| n.narrow().copied())
        .ok_or(OpError::PlaneWithoutExactForm)?;
    // The rulings are ranked on rationals; a cylinder stated off them is named for that, before
    // any arithmetic on the corner is.
    let frame = model.statement_frame(*motion);
    let def = frame.cylinder(
        &def.rat()
            .map_err(|_| OpError::CylinderWithoutRationalForm)?,
    );
    // The corner is read as a rational point. A profile that states it otherwise is named at the
    // prism's door; one the placement carried out of `Rat` has no exact form here — the name the
    // other door gives too.
    let at = frame.point(crate::realize::narrow3(at).ok_or(OpError::PlaneWithoutExactForm)?);
    let rulings = crate::realize::wall_rulings(&def, &frame.plane(wall))
        .ok_or(OpError::PlaneWithoutExactForm)?;
    let across = crate::realize::pair_feet_plane(&def).ok_or(OpError::PlaneWithoutExactForm)?;
    let foot = nacre_exact::axis_plane_meet(&across, &at, &def.dir())
        .ok_or(OpError::PlaneWithoutExactForm)?;
    // No ruling is this corner's only if the sketch put the corner off the wall or the circle,
    // which the sketch's own checks refuse before a prism is asked.
    let rank = crate::realize::ruling_rank(&rulings, &foot).ok_or(OpError::DegenerateGeometry)?;
    let [a, b] = if plane.index() < cap.index() {
        [plane, cap]
    } else {
        [cap, plane]
    };
    Ok(Vertex::Pierce {
        planes: [a, b],
        cylinder,
        rank: u8::try_from(rank).expect("a wall shares two rulings with a cylinder at most"),
    })
}

/// **The definition of a corner where two arcs of different circles meet on a cap**: the cap's
/// plane and the two arcs' cylinders — [`Vertex::CylinderPair`], ranked about the lower handle.
///
/// The rank is the corner's place among the points the cap and the two cylinders share, in the
/// one order a pair is read in. A prism's two walls share one motion and one axis, so what they
/// share is rulings, whose order no cap changes: the corner, carried along the axis to the plane
/// the rulings' feet are on ([`crate::realize::pair_feet_plane`]), is one ruling's foot
/// ([`crate::realize::pair_feet`], the list the realization reads too), and the cap's frame is not
/// asked. One circle on both sides would be a line of points, not a corner.
pub(super) fn pair_def(
    model: &Model,
    cap: Handle<Surface>,
    a: Handle<Surface>,
    b: Handle<Surface>,
    at: &[NumDef; 3],
) -> Result<Vertex, OpError> {
    if a == b {
        return Err(OpError::DegenerateGeometry);
    }
    let cylinders = if a.index() < b.index() {
        [a, b]
    } else {
        [b, a]
    };
    let def = |h: Handle<Surface>| match model.surface(h) {
        nacre_topo::Surface::Cylinder { def, motion } => Ok((def, *motion)),
        _ => Err(OpError::DegenerateGeometry),
    };
    let ((c0, m0), (c1, m1)) = (def(cylinders[0])?, def(cylinders[1])?);
    if m0 != m1 {
        return Err(OpError::DegenerateGeometry);
    }
    // The rulings are ranked on rationals, as `pierce_def`'s are.
    let (Ok(c0), Ok(c1)) = (c0.rat(), c1.rat()) else {
        return Err(OpError::CylinderWithoutRationalForm);
    };
    let frame = model.statement_frame(m0);
    let pair = [&c0, &c1].map(|c| frame.cylinder(c));
    // A corner the placement carried out of `Rat`, or an overflow, is a point with no exact form
    // here, the name `pierce_def` gives the same decline.
    let at = frame.point(crate::realize::narrow3(at).ok_or(OpError::PlaneWithoutExactForm)?);
    let feet = crate::realize::pair_feet(&pair);
    let across = crate::realize::pair_feet_plane(&pair[0]).ok_or(OpError::PlaneWithoutExactForm)?;
    let foot = nacre_exact::axis_plane_meet(&across, &at, &pair[0].dir())
        .ok_or(OpError::PlaneWithoutExactForm)?
        .map(NumDef::from);
    // No ruling is this corner's where the sketch put the corner off one of the circles, which
    // `ArcEndOffCircle` refuses before a prism is asked, or where the two handles state one
    // surface, which has no list of rulings.
    let rank = feet
        .iter()
        .position(|f| (0..3).all(|k| f[k].cmp_value(&foot[k]) == core::cmp::Ordering::Equal))
        .ok_or(OpError::DegenerateGeometry)?;
    Ok(Vertex::CylinderPair {
        plane: cap,
        cylinders,
        rank: u8::try_from(rank).expect("two parallel cylinders share two rulings at most"),
    })
}

pub(super) fn push_line_edge(
    model: &mut Model,
    a: Handle<Vertex>,
    b: Handle<Vertex>,
    carriers: [Handle<Surface>; 2],
    memo: &mut crate::realize::PlaneMemo,
) -> Result<Handle<Edge>, OpError> {
    crate::realize::push_edge_realized(model, carriers, [a, b], nacre_topo::EdgePiece::Only, memo)
        .map_err(|_| OpError::DegenerateGeometry)
}

/// Put a stated plane in the arena and hand back its handle and the frame the statement implies.
///
/// **The statement faces `−normal`** (and the f64 cache with it), a convention every datum arm
/// and `Model::new`'s seeds share, for two reasons. (i) A positive extrude on a datum or seed frame
/// sweeps along `ŵ`, the stated normal, and its base cap faces `−ŵ`
/// (`prism::base_cap_orientation`), so the plane holds that cap `Forward` — locked by
/// `a_positive_extrude_on_a_stated_plane_holds_its_base_cap_forward`. (ii)
/// `WorkingPlane::frame_sign` — a plane's *stored* normal against its root face's outward — is
/// then `+1` for such a cap. A world plane stated again interns onto its seed unflipped.
///
/// **The convention is spelled in several places** — the seeds, `stated_side` below, the
/// through-vertices arm's `through_sense`, the offset arm's `parity` — and they flip together or
/// not at all: flipping only the seeds and the stated arm turns the frames round, and 574
/// `nacre-ops` tests fail.
///
/// Which point anchors the cache is a choice the arena keeps (interning discards the newcomer's
/// cache), and `tests/instruments/plane_anchor.rs` measures what that choice costs: on the tilted
/// population
/// where anchors can disagree at all, the judgment path does not read the disagreeing part and the
/// result holds to 1.1e-15 at the worst anchor.
pub(super) fn datum_plane(
    model: &mut Model,
    def: &DatumDef,
) -> Result<(Handle<Surface>, SketchFrame), OpError> {
    /// What the three vertices state, once the causes are told apart.
    ///
    /// (`Named` is 288 B beside a unit variant — the same shape and the same verdict as
    /// `PlanePoints`: it lives for one call on one stack frame, and boxing would buy nothing.)
    #[allow(clippy::large_enum_variant)]
    enum ThroughStatement {
        /// One shared frame — the named road: the vertices' meets in that frame
        /// (**any width** — a meet wider than `Rat` still names its plane
        /// through `plane_name_from_meets`), and the frame.
        Named(
            [nacre_exact::MeetPoint; 3],
            Option<Handle<nacre_topo::MotionNode>>,
        ),
        /// No one frame holds all three: either a vertex the door cannot place at all (a
        /// straddle) or three placeable vertices whose frames differ. No
        /// rational triple, no name, and the plane takes the judged road.
        Nameless,
    }

    /// The same solve `Model::through_points_rat` performs, with its single `None` split into the
    /// causes that have different owners.
    ///
    /// The split is the point. One `None` standing for two different facts hides how much of the
    /// population each one is, so a change that opens one of them could not read how much it opens.
    ///
    /// A carrier triple that does not meet is **not** on the list: those three planes met, or the
    /// vertex would not exist.
    ///
    /// **The motion comes back with the points, because it *is* which frame they are written in.**
    /// Returned alone, the points leave the caller to choose a motion — and choosing `None` files a
    /// plane stated in a frame as a world plane. `DatumDef::Offset` returns `(points, motion)` from
    /// one decision for the same reason.
    #[allow(clippy::type_complexity)]
    fn through_points_by_cause(
        model: &Model,
        vs: [Handle<Vertex>; 3],
    ) -> Result<ThroughStatement, OpError> {
        // **Which frame a vertex is solvable in is [`nacre_topo::Model::vertex_meet`]'s
        // answer, not a second copy of its rule.** Comparing `surface_motion(tri[0])` against the
        // other two here would call a turned solid's corner a straddle — the invariant-plane
        // restatement leaves its cap world-stated while the walls carry a node — and, worse,
        // could *disagree* with the door: `push_plane_through` derives the interning name through
        // `vertex_meet` and asserts the statement's motion carries that frame, so a producer that
        // says "no frame" while the door says "this one" stops there (a frame-local name filed as a
        // world plane — `a_datum_through_frame_local_vertices_is_not_a_world_plane`).
        // One decision, one place.
        // **Every vertex is asked what it is before any is solved.** A straddling vertex makes
        // the statement nameless on the spot (below), so a refusal asked inside the same pass would
        // be skipped for every vertex after it in handle order — and the depth question would be
        // answered by which vertex happened to be older.
        for vh in &vs {
            let tri = match *model.vertex(*vh) {
                nacre_topo::Vertex::ThreePlane(tri) => tri,
                // A through-vertices datum needs three-plane meets; a seam vertex has no
                // point-meet at all, a pierce point has no rational one, and a cylinder-pair point
                // is met on cylinders, not planes, and a pair-curve point has no plane at all — the
                // same honest reject, spelled per variant.
                nacre_topo::Vertex::OnSeam(_)
                | nacre_topo::Vertex::Pierce { .. }
                | nacre_topo::Vertex::CylinderPair { .. }
                | nacre_topo::Vertex::PairCurve { .. } => {
                    return Err(OpError::VertexNotThreePlane);
                }
            };
            if tri.iter().any(|h| model.surface_name(*h).is_none()) {
                // The one population still refused here: a carrier that is itself a nameless
                // datum (a datum on a nameless datum — depth). Its triangle needs the judged
                // machinery recursively, which is the depth question. This is
                // the **only** thing `VerticesInMixedFrames` names; measure before splitting
                // the label further.
                return Err(OpError::VerticesInMixedFrames);
            }
        }
        let mut pts: [Option<nacre_exact::MeetPoint>; 3] = [None, None, None];
        let mut frames = [None; 3];
        for (i, vh) in vs.iter().enumerate() {
            let Some((meet, frame)) = model.vertex_meet(*vh) else {
                // A straddling vertex — no rational coordinate anywhere, but a complete
                // definition (the meet of its carriers). The judged road takes it, as
                // long as every carrier can hand out a witness triangle of its own.
                //
                // **"The carriers meet" is not assertable here.** An `expect` is right only after
                // the frames agree. Solving three names *stated in different frames* is not the
                // same question — they are not three planes in one coordinate system, so
                // `three_planes_big` declines for a straddling vertex as a matter of course. An
                // assertion here would measure the proposition next door. The invariant lives where
                // it is meaningful: past this `else`, every `pts[i]` is `Some`, so the named road
                // below has the meets by construction rather than by `expect`.
                return Ok(ThroughStatement::Nameless);
            };
            pts[i] = Some(meet);
            frames[i] = Some(frame);
        }
        // Pure vertices in differing frames — the judged road. The collinearity question is
        // *not* asked there: with no shared frame there is no exact solve to ask it in, and the
        // judged constructor's failure is reported as undecided, never as proven collinear.
        if !(frames[1] == frames[0] && frames[2] == frames[0]) {
            return Ok(ThroughStatement::Nameless);
        }
        // The meets are kept at whatever width they need — the name is a
        // function of the *plane*, and `plane_name_from_meets` derives it without ever asking a
        // coordinate to fit `Rat`.
        let meets = pts.map(|p| p.expect("filled above"));
        if nacre_exact::plane_name_from_meets([&meets[0], &meets[1], &meets[2]]).is_none() {
            return Err(OpError::CollinearVertices);
        }
        Ok(ThroughStatement::Named(meets, frames[0].flatten()))
    }

    /// Which way the caller's stated normal faces against the handle the door returned. Every arm
    /// pushes its statement facing `−stated` (the base cap's outward), so it is that handle's
    /// facing reversed — unless the door handed back a handle already facing the other way
    /// (`flipped`: two statements of one plane compared, the door's own answer).
    fn stated_side(flipped: bool) -> Orientation {
        if flipped {
            Orientation::Forward
        } else {
            Orientation::Reversed
        }
    }

    match def {
        DatumDef::Stated(sp) => {
            let d = sp.def.as_ref().ok_or(OpError::PlaneWithoutExactForm)?;
            let cache = Plane::from_point_normal(sp.origin(), -sp.normal())
                .ok_or(OpError::DegenerateGeometry)?;
            // Every `PlaneDef` orders its points so `u × v` is the stated normal; the cache faces
            // the other way (the base cap's outward).
            let (plane, flipped) = crate::realize::push_plane_realized(
                model,
                cache,
                d.points(),
                None,
                Orientation::Reversed,
            );
            // `Named`, unconditionally — never derived. The canonical frame of the ZX plane has
            // `+u = −x̂` while the script convention (and `SketchPlane::world_zx`) says `+ẑ`, so a
            // placement inferred from the plane would silently turn some sketches. The values are
            // the `PlaneDef`'s own rationals, and `SketchFrame::named`'s checks hold structurally:
            // `origin = points[0]` is on the plane, and `ref_dir = points[1] − points[0]` lies in
            // it and is nonzero because the triple is not collinear.
            let placement = nacre_topo::FramePlacement::Named {
                origin: d.origin(),
                ref_dir: d.ref_dir(),
            };
            // **`flip` makes the frame face the normal the caller stated** — the only place
            // the caller's *direction* can survive.
            //
            // A plane's canonical name has no direction, and planes intern: state `z = 0` facing
            // `+ẑ` and state it facing `−ẑ`, and both come back as **one handle whose `ŵ` is `+ẑ`**
            // (measured). So a frame built with `flip: false` would silently answer "up" to a
            // caller who said "down". Facing the direction their own point order fixes makes the
            // returned frame mean what they said, which is what lets an operation take a frame
            // rather than a plane and sweep the same way.
            let frame = frame_toward(model, plane, placement, stated_side(flipped))
                .ok_or(OpError::PlaneWithoutExactForm)?;
            Ok((plane, frame))
        }
        DatumDef::ThroughVertices(vs) => {
            // **Every reject here happens before anything is pushed.** The causes are told
            // apart first, then the plane is built — so a refusal leaves the model exactly as it
            // found it, and the name of the refusal says which stage owns it.
            let mut sorted = *vs;
            sorted.sort_by_key(|v| v.index());
            if sorted[0] == sorted[1] || sorted[1] == sorted[2] {
                return Err(OpError::DuplicateVertex);
            }
            let statement = through_points_by_cause(model, sorted)?;

            // **The caller's order is the stated normal**, by the right-hand rule — the one
            // place their choice of side can survive, since the stored triple is sorted and a
            // canonical name carries no direction. The pushed statement faces against it
            // (`through_sense` below, exactly), so the frame faces it as the `Stated` arm's does.
            //
            // `stated` itself is the vertices' world caches crossed — rounded, and read only to
            // point the plane's cache, which is a cache's use.
            let world = vs.map(|v| model.vertex_point(v));
            let stated = (world[1] - world[0])
                .cross(world[2] - world[0])
                .normalize()
                .ok_or(OpError::CollinearVertices)?;
            // `stated` is the caller's order; the plane stores the sorted order, which spans
            // `stated` times the permutation's sign — and the cache faces `−stated`. Exact: a
            // permutation's parity is a count, not a measurement.
            let inversions = (0..3)
                .flat_map(|i| (i + 1..3).map(move |j| (i, j)))
                .filter(|&(i, j)| vs[i].index() > vs[j].index())
                .count();
            let through_sense = if inversions % 2 == 0 {
                Orientation::Reversed
            } else {
                Orientation::Forward
            };

            let ThroughStatement::Named(meets, motion) = statement else {
                // **The judged road**: every vertex pure, frames
                // differing — no name exists, and the frame is derived from the defining points
                // as intervals. **Validation comes before the push**: the judged constructor can
                // refuse (an undecidable basis), and rejecting after `push_plane_through` would
                // leave a frameless nameless plane in the arena — the reject-after-commit shape
                // this arm's own header forbids. The shared derivation
                // (`through_judged_points`) is the one `frame_chain` will re-run, so what was
                // validated is what gets framed.
                let jpts = crate::rotated_vertex::through_judged_points(model, sorted)
                    .ok_or(OpError::PlaneWithoutExactForm)?; // unreachable: causes told apart above
                let ft = nacre_judge::FrameThrough::of(jpts, false)
                    .ok_or(OpError::ThroughFrameUndecided)?;
                // The cache anchors at the validated realization of the first stored vertex —
                // the definition walked through its own chain, as on the named road below.
                let anchor =
                    Point3::from_array(ft.anchor_approx().ok_or(OpError::ThroughFrameUndecided)?);
                let cache =
                    Plane::from_point_normal(anchor, -stated).ok_or(OpError::DegenerateGeometry)?;
                let (plane, flipped) = crate::realize::push_plane_through_realized(
                    model,
                    cache,
                    sorted,
                    None,
                    through_sense,
                );
                let frame = frame_toward(
                    model,
                    plane,
                    nacre_topo::FramePlacement::Canonical,
                    stated_side(flipped),
                )
                .ok_or(OpError::PlaneWithoutExactForm)?;
                return Ok((plane, frame));
            };

            // **The cache is a world description, and the meets are not world coordinates
            // unless the carriers share no motion.** Placing them means walking the very chain
            // the definition names (`replay`); a pre-motion meet read as a world point is how a
            // plane's cache and its truth end up describing different planes.
            //
            // **Split by width so the narrow bits stay put**: a `Narrow` meet takes the road
            // letter for letter. A `Wide` meet has no
            // `Rat` triple to replay — and no f64 realization of it survives an exact lift
            // either (a value like 5⁻⁴⁰ rounds to a dyadic whose denominator leaves `i128`) —
            // so its cache anchors at the **first stored vertex's own world cache** — that
            // vertex's realization, already in the world — a rounded cache like every anchor
            // (`plane_anchor.rs` measured what anchor wobble costs — nothing the judging reads).
            let anchor = match (&meets[0], motion) {
                (nacre_exact::MeetPoint::Narrow(p), None) => {
                    Point3::from_array(p.map(|r| r.to_f64()))
                }
                (nacre_exact::MeetPoint::Narrow(p), Some(leaf)) => {
                    let chain = crate::rotated_vertex::motion_chain(model, leaf)
                        .ok_or(OpError::PlaneWithoutExactForm)?;
                    let w =
                        crate::rotated_vertex::replay(nacre_judge::WitnessPoint::at(*p), &chain)
                            .ok_or(OpError::PlaneWithoutExactForm)?;
                    Point3::from_array(w.coord_approx())
                }
                (nacre_exact::MeetPoint::Wide(_), _) => model.vertex_point(sorted[0]),
            };
            let cache =
                Plane::from_point_normal(anchor, -stated).ok_or(OpError::DegenerateGeometry)?;
            let (plane, flipped) = crate::realize::push_plane_through_realized(
                model,
                cache,
                sorted,
                motion,
                through_sense,
            );
            let frame = frame_toward(
                model,
                plane,
                nacre_topo::FramePlacement::Canonical,
                stated_side(flipped),
            )
            .ok_or(OpError::PlaneWithoutExactForm)?;
            Ok((plane, frame))
        }
        DatumDef::Offset { frame, dist } => {
            // Zero is the one offset that would duplicate a plane the model already holds; see
            // `OpError::ZeroOffset`. Checked before the lift so the reject names the real fault.
            if *dist == 0.0 {
                return Err(OpError::ZeroOffset);
            }
            let d =
                nacre_exact::Rat::from_decimal(*dist).ok_or(OpError::DistOutsideDecimalWindow)?;
            let base = frame.plane;

            // **Normalize to the plane's canonical frame, folding `flip` into the sign.** A
            // parallel plane is fixed by `(plane, signed distance)` — a placement's origin and
            // `+u` do not move it — so building in the caller's frame would give one geometric
            // plane as many handles as there are frames naming it. Every frame on one plane has
            // the same `ŵ` before its `flip` — the narrow, wide and judged roads all take it from
            // the plane, never from the placement — so the caller's side is their `flip`. (That
            // their frame realizes at all is the constructors' promise: `SketchFrame::named`
            // builds the frame before it hands one out.)
            let canonical = nacre_topo::FramePlacement::Canonical;
            let cb = crate::rotated_vertex::frame_world_basis(model, base, &canonical, false)
                .ok_or(OpError::PlaneWithoutExactForm)?;
            let d = if frame.flip() {
                nacre_exact::Rat::from_int(0)
                    .checked_sub(d)
                    .ok_or(OpError::DistOutsideDecimalWindow)?
            } else {
                d
            };

            // **Say it in the world when the world can hold it** — the same node-omission
            // normalization frames use. A plane stated under a frame node lives at the
            // key `(name, Some(node))`, so an offset of the world XY plane would *not* intern with
            // a box's cap on the same plane. Where the canonical frame has a rational world basis
            // (`exact_frame` — the one gate the extrude road asks, asked of the truth), the offset
            // plane is rational in the world and is stated there.
            let canonical_frame = SketchFrame {
                plane: base,
                placement: canonical,
                flip: false,
            };
            // The base plane's handedness: a frame carried through a reflection spans
            // `x × y = parity · ŵ`, on either road.
            let parity = nacre_judge::chain_parity(
                &crate::rotated_vertex::frame_chain(model, base, &canonical, false)
                    .ok_or(OpError::PlaneWithoutExactForm)?,
            );
            let (points, motion) = match exact_frame(model, &canonical_frame) {
                // An overflowing pullback is a **named reject**, not a quiet switch to the frame
                // road — that switch is exactly where the duplicate handle would appear.
                // `rf`'s normal is the carried `ŵ`, a reflection included, so `d` along it lands on
                // the side the caller asked for.
                Some(rf) => (
                    rf.offset_plane_points(d)
                        .ok_or(OpError::PlaneWithoutExactForm)?,
                    None,
                ),
                None => {
                    let zero = nacre_exact::Rat::from_int(0);
                    let one = nacre_exact::Rat::from_int(1);
                    let node = push_frame_node(model, canonical_frame);
                    (
                        [[zero, zero, d], [one, zero, d], [zero, one, d]],
                        Some(node),
                    )
                }
            };

            // The cache rides the canonical realization: anchor `o + d·ŵ`, facing `−ŵ` — the same
            // `−normal` convention `Stated` and every base cap keep.
            //
            // **`d` here is the *signed* distance, not the caller's `dist`.** Using the raw one
            // puts the cache on the far side of the plane its own truth names whenever the caller's
            // frame is flipped — an incoherent surface.
            let signed = d.to_f64();
            let anchor = Point3::from_array(core::array::from_fn(|k| cb.0[k] + signed * cb.3[k]));
            let w = Vector3::from_array(cb.3);
            let cache = Plane::from_point_normal(anchor, -w).ok_or(OpError::DegenerateGeometry)?;
            // Both roads' points span `x × y = parity · ŵ` in the world, and the cache faces `−ŵ`.
            let sense = if parity == 1 {
                Orientation::Reversed
            } else {
                Orientation::Forward
            };
            let (plane, _flipped) =
                crate::realize::push_plane_realized(model, cache, points, motion, sense);
            Ok((plane, SketchFrame::canonical(plane)))
        }
    }
}
