use super::*;
/// **The circle a planar face's boundary rides**, when its ring has one.
///
/// **The question `ring_own_circle` asks, minus the part that made it too narrow.** That one
/// answers "is this ring *the whole* circle" — every edge an arc, chained the whole way round — and
/// so says `None` for a **cut** cap, which is a disk just the same with a chord across it. What a
/// face needs in order to name a point of its own interior is only *which circle bounds it*, and
/// that is: the ring's **arcs all ride one cylinder**, and the face's plane is **perpendicular to
/// that axis** (so the section really is a circle: on a class oblique to the axis the arcs are an
/// ellipse's, and the chord algebra below is the circle's). A ring with no arc at all has no
/// circle — which is how a **wall panel**
/// (`[plane, ruling, plane, ruling]`) is turned away here rather than guessed at.
///
/// `ring_own_circle` is the special case with no chords; the two are kept apart because they answer
/// different questions — "is the ring a circle" versus "which circle bounds the face".
///
/// **Measured over the lib suite: 123 acceptances, and the clause that refuses most is the
/// first** — 65 rings with no arc at all (the wall panels). Two cylinders' arcs on one planar face are
/// refused, since either circle bounds only part of the ring, and so is a plane that is *not*
/// perpendicular to the axis, where an ellipse would be called a circle and the "centre" put off the
/// face.
///
/// **The perpendicular test is not redundant with the gate**: the gate lets an oblique plane
/// through when every lateral face of the cylinder provably misses it, or when the class draws the
/// cylinder's section on its own arrangement — whole, or in arcs whose rings this sees. On such a
/// ring the test turns the ellipse away, and the face's other witnesses answer.
/// [`crate::planes::class_carries_circle`] carries the argument.
fn face_circle<'a>(
    jd: &Judge<'_, WorkingPlane>,
    plane: usize,
    ring: &'a [RingEdge],
) -> Option<&'a nacre_topo::CylinderRat> {
    let mut arcs = ring.iter().filter_map(|e| match &e.carrier {
        Carrier::Arc(a) => Some(&**a),
        _ => None,
    });
    let first = arcs.next()?;
    if arcs.any(|a| a.cyl != first.cyl) {
        return None;
    }
    // The face's plane must be perpendicular to the axis: its normal is parallel to `m`.
    let coeffs = jd.world_rat(plane)?;
    let n = [coeffs[0], coeffs[1], coeffs[2]];
    if !crate::planes::class_carries_circle(&n, &first.def.dir()) {
        return None;
    }
    Some(&first.def)
}

/// **Points of the face's plane to offer the ring**, centre first — every one of them strictly
/// inside the circle, by derivation rather than by search.
///
/// The steps run along the class chart's own rational axes ([`Chart2dRat::axes`], the one spelling
/// for a rational basis of a plane) with `λ = r / (|e|² + 1)`. Then `λ²|e|² = r²·x/(x+1)²` for
/// `x = |e|²`, and `x/(x+1)²` is at most `1/4` (at `x = 1`), so `|λe| < r` — one rational
/// inequality, no magic constant and no halving loop. Which of them is inside the **face** is the
/// ring's question, not this one's.
///
/// **And two points per chord**: a cap the wall cuts *off* the diameter can be a
/// segment thinner than any step from the centre reaches (an offset boss's Common, 0.2 deep
/// against `r/2 = 0.25`), and its corners are pierce names the vertex probe drops — the first
/// face with no witness at all. The chord's normal `c` in the face's plane is the wall's `n` less
/// what of it leaves that plane — `n` itself where the wall is upright on the face, and
/// `|k|²n − (n·k)k` where it leans, `k` the face's normal. On the line through the centre along
/// it, `o − t·c`, the chord is at `t = q = (n·o + d)/(n·c)` and the circle at `t² = T = r²/|c|²`
/// (both rational); the far side's point `t = 2qT/(q² + T)` lies beyond the chord (`|t| > |q|`
/// iff `T > q²`, the chord inside the circle) and inside the circle (`t² < T` iff
/// `(q² − T)² > 0`), the near side's `t = q/2` between the chord and the centre. A chord through
/// the centre (`q = 0`) is the axis steps' case and adds nothing. Which side is the face's is,
/// again, the ring's question. Not complete: a face whose second chord runs along that normal
/// line (a quarter of a segment) has the far point *on* that chord — named `RingHasNoWitness`
/// when it comes, in a multi-body result.
fn ring_interior_candidates(
    jd: &Judge<'_, WorkingPlane>,
    plane: usize,
    def: &nacre_topo::CylinderRat,
    centre: &[nacre_exact::Rat; 3],
    ring: &[RingEdge],
) -> Option<Vec<[nacre_exact::Rat; 3]>> {
    use nacre_exact::Rat;
    let coeffs = jd.world_rat(plane)?;
    let n = [coeffs[0], coeffs[1], coeffs[2]];
    let chart = Chart2dRat::of_normal(&n)?;
    let (e1, e2) = chart.axes();
    let mut out = vec![*centre];
    let r2 = def.r2();
    // **The chart's own two axes, not a search.** A chord can lie *along* one of them (that
    // step then stays on the boundary), and the other's ray meets the circle where the ring
    // answers whatever lies there — a root on the seam included, which is the cyclic order's first
    // point ([`nacre_exact::quad::SeamOrder::seam_first`]). Read as a tie instead, a root on the
    // seam left sixteen cap faces with `None` for every axis candidate, split exactly that way, and
    // diagonal steps `e1 ± e2` were needed to step off both; ordered, no face of the suite or the
    // census needs one (measured: no diagonal candidate was ever the first inside).
    for e in [e1, e2] {
        let len2 = nacre_exact::dot_rat(e, e)?;
        // A step strictly inside the circle along `e`. With a rational radius it is `r/(|e|²+1)`
        // — the spelling the corpus was measured with, kept verbatim so a stated radius walks the
        // same points it always did. Without one it is `min(r², 1)/(2(|e|²+1))`, inside because
        // `λ|e| ≤ 1/4 < 1 ≤ r` when `r ≥ 1` and `λ|e| ≤ r²/4 < r` when `r < 1`; the assertion
        // below is the judge either way.
        let lam = match nacre_exact::sqrt_rat_big(r2) {
            Some(r) => Rat::new(
                r.numer().checked_mul(len2.denom())?,
                r.denom()
                    .checked_mul(len2.numer().checked_add(len2.denom())?)?,
            )?,
            None => {
                let one = Rat::from_int(1);
                let top = if *r2 < nacre_exact::BigRat::from(one) {
                    r2.narrow()?
                } else {
                    one
                };
                let bottom = Rat::from_int(2).checked_mul(len2.checked_add(one)?)?;
                top.checked_mul(Rat::new(bottom.denom(), bottom.numer())?)?
            }
        };
        for sign in [
            Rat::from_int(1),
            Rat::from_int(0).checked_sub(Rat::from_int(1))?,
        ] {
            let k = lam.checked_mul(sign)?;
            let p = nacre_exact::vec_add_rat(centre, &nacre_exact::vec_scale_rat(e, k)?)?;
            debug_assert_eq!(
                nacre_exact::quad::cylinder_radial_side(&p, &def.origin(), &def.dir(), r2),
                nacre_exact::Orient::Negative,
                "a step of r/(|e|^2+1) along a chart axis stays strictly inside the circle"
            );
            out.push(p);
        }
    }
    // The chords' points, one wall class each.
    let mut walls: Vec<usize> = Vec::new();
    for e in ring {
        if let Carrier::Plane { wall, .. } = e.carrier
            && !walls.contains(&wall)
        {
            walls.push(wall);
        }
    }
    let zero = Rat::from_int(0);
    let recip = |v: Rat| Rat::new(v.denom(), v.numer());
    for wall in walls {
        let Some(w) = jd.world_rat(wall) else {
            continue;
        };
        let wn = [w[0], w[1], w[2]];
        let Some((across, steps, crosses)) = (|| {
            let leaves = nacre_exact::dot_rat(&wn, &n)?;
            let across = if leaves == zero {
                wn
            } else {
                nacre_exact::vec_sub_rat(
                    &nacre_exact::vec_scale_rat(&wn, nacre_exact::dot_rat(&n, &n)?)?,
                    &nacre_exact::vec_scale_rat(&n, leaves)?,
                )?
            };
            let nn = nacre_exact::dot_rat(&across, &across)?;
            let q = nacre_exact::dot_rat(&wn, centre)?
                .checked_add(w[3])?
                .checked_mul(recip(nacre_exact::dot_rat(&wn, &across)?)?)?;
            if q == zero {
                return None; // through the centre: the axis steps' case
            }
            let t_cap = r2.narrow()?.checked_mul(recip(nn)?)?;
            let q2 = q.checked_mul(q)?;
            let t_far = Rat::from_int(2)
                .checked_mul(q)?
                .checked_mul(t_cap)?
                .checked_mul(recip(q2.checked_add(t_cap)?)?)?;
            let t_near = q.checked_mul(Rat::new(1, 2)?)?;
            Some((across, [t_far, t_near], q2 < t_cap))
        })() else {
            continue;
        };
        for t in steps {
            let p = nacre_exact::vec_sub_rat(centre, &nacre_exact::vec_scale_rat(&across, t)?)?;
            debug_assert!(
                !crosses
                    || nacre_exact::quad::cylinder_radial_side(&p, &def.origin(), &def.dir(), r2)
                        == nacre_exact::Orient::Negative,
                "the near and far points of a chord inside the circle stay strictly inside it"
            );
            out.push(p);
        }
    }
    Some(out)
}

/// **Coordinate probes of a component whose faces carry no vertex.**
///
/// The witness is a **cap disk's centre**: the face is planar with a circular outer bound, so the
/// centre is the axis point at that plane's own axis parameter — the rule `bands.rs` already reads
/// a class's position along an axis with ([`axis_param_of_plane`](crate::planes::axis_param_of_plane)).
/// It is strictly inside the circle for any positive radius, so a whole cap answers with it.
///
/// **A holed cap names a point between its rims** ([`holed_cap_candidates`]). The centre
/// of an annulus is in its hole, not on the face, and a witness that is not on the boundary is a
/// confidently wrong depth rather than an abstention — but passing a holed cap over
/// leaves a **tube** (two annular caps, two bands, no vertex anywhere) with no witness at all and
/// the multi-body fuse refused `RingHasNoWitness` (measured, the bushing). The remedy is the one
/// the
/// cut cap already uses: candidates derived from the face's own radii, and the **face asked** which
/// is on it. A face none of them is on is still passed over.
///
/// **Which candidate is on the face is one question for every cap**, the one coordinate reading
/// of a face ([`rational_point_in_face`]): the first it says [`Said::In`] of is the witness, and
/// every other answer moves to the next candidate. The reading is of the point brought onto the
/// face's plane, so it is asked only of a point on it: another would be called on the face and cast
/// its rays from somewhere else. `Err` is that reading's, a producer defect, a candidate off the
/// plane, or a cap disk on a class its cylinder's axis runs along — two stages disagreeing
/// ([`CentreFail::Along`]); a centre the class's width or geometry could not form passes the face
/// over.
///
/// Several directions per point, because one ray can graze and the remedy is another direction;
/// the order is not load-bearing.
pub(crate) fn coord_probes(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    faces: &[CompFace],
) -> Result<Vec<Probe>, BoolError> {
    let mut out = Vec::new();
    for f in faces {
        let CompSurf::Plane(q) = &f.surf else {
            continue;
        };
        // **A cut cap is a disk too, and it names its own interior the same way.** The
        // witness is the circle's centre, and a face whose boundary a wall has cut still *has* a
        // circle ([`face_circle`]); its centre may then
        // lie **on** the chord rather than inside the face — exactly what happens when the axis
        // rides the wall, which makes the chord a diameter. So the centre is offered as one
        // candidate among several and the **face** says which one is on it.
        let def = match &f.outer {
            BoundEdges::Circle(def) => &**def,
            BoundEdges::Ring(r) => match face_circle(jd, *q, r) {
                Some(def) => def,
                None => continue,
            },
            _ => continue,
        };
        let centre = match circle_centre_rat(jd, *q, def) {
            Ok(c) => c,
            Err(f) => match f.said() {
                Err(defect) => return Err(reject(defect)),
                Ok(_) => continue,
            },
        };
        let cand = if !f.inner.is_empty() {
            jd.world_rat(*q)
                .and_then(|w| holed_cap_candidates(&w, def, &centre, f))
        } else {
            match &f.outer {
                // A whole circle: the centre alone, strictly inside for any positive radius.
                BoundEdges::Circle(_) => Some(vec![centre]),
                // **Derived, not searched.** Each step is `centre ± λ·e` along the class chart's
                // own rational axes ([`Chart2dRat::axes`] — the one spelling for "a rational basis
                // of this plane"), with `λ = r / (|e|² + 1)`. Then `λ²|e|² = r²·x/(x+1)²` for
                // `x = |e|²`, and `x/(x+1)² ≤ 1/4` at its maximum, so every candidate is strictly
                // inside the circle — a rational inequality, no magic constant and no halving loop.
                //
                // **Which one is inside the *face* is asked, not derived.** Deriving it would
                // mean spelling "the material side of the chord" in some frame, and this road has
                // no oracle for that sign; the face already answers the question exactly
                // ([`rational_point_in_face`]), and an abstention just moves to the next
                // candidate. The centre goes first, so a cap the wall cuts off-centre still
                // answers with it.
                //
                // Measured: the centre and the axis steps answer 40 of 40 faces of the
                // through-axis corpus; the offset wall's thin segment answers by a chord point (8
                // faces), and the fall-through below is the named residual — a segment cut again
                // along the chord's own normal line.
                BoundEdges::Ring(r) => ring_interior_candidates(jd, *q, def, &centre, r),
                BoundEdges::Lateral(_) => continue,
            }
        };
        let Some(cand) = cand else {
            continue;
        };
        let mut on_face = None;
        for c in cand {
            if jd
                .world_rat(*q)
                .is_none_or(|w| nacre_exact::plane_side_rat(&w, &c) != nacre_exact::Orient::Zero)
            {
                return Err(reject(RejectReason::CylinderStagesDisagree));
            }
            if matches!(rational_point_in_face(jd, cyls, *q, &c, f)?, Said::In) {
                on_face = Some(c);
                break;
            }
        }
        let Some(p) = on_face else {
            continue;
        };
        out.extend(
            probe_dirs(&def.dir())
                .into_iter()
                .map(|dir| Probe::Coord { p, dir }),
        );
    }
    Ok(out)
}

/// The directions a coordinate probe casts along: the axis both ways and one perpendicular both
/// ways — several, because one ray can graze and the remedy is another direction; the order is not
/// load-bearing. One spelling for [`coord_probes`], [`corner_probes`], and the component
/// road's edge supply, which hands in a **plane's normal** where the other two hand in a cylinder's
/// axis: the argument is only "a nonzero direction to build a frame from".
pub(crate) fn probe_dirs(m: &[nacre_exact::Rat; 3]) -> Vec<[nacre_exact::Rat; 3]> {
    use nacre_exact::Rat;
    let zero = Rat::from_int(0);
    let nonzero = |v: &[Rat; 3]| v.iter().any(|c| *c != zero);
    let mut dirs = vec![*m];
    dirs.extend(nacre_exact::vec_neg_rat(m));
    for k in 0..3 {
        let mut e = [zero; 3];
        e[k] = Rat::from_int(1);
        match nacre_exact::cross3_rat(&e, m) {
            Some(w) if nonzero(&w) => {
                dirs.push(w);
                dirs.extend(nacre_exact::vec_neg_rat(&w));
                break;
            }
            _ => {}
        }
    }
    dirs
}

/// **Coordinate probes at a component's rational pierce corners** — the corners a
/// prism with arcs has where its walls meet its cylinders (a slot's, a fillet's, a D-prism's:
/// no three-plane name anywhere, and [`coord_probes`]' cap witness is not always on the face).
/// A corner whose root is rational ([`pierce_coords_rat`]) is a point of the boundary as exact as
/// a named vertex, cast along its own cylinder's directions. Each corner once.
pub(crate) fn corner_probes(
    jd: &Judge<'_, WorkingPlane>,
    cyls: &[crate::planes::WorkingCyl],
    nodes: impl Iterator<Item = NodeId>,
) -> Vec<Probe> {
    let mut seen = std::collections::HashSet::new();
    let mut out = Vec::new();
    for n in nodes {
        if !seen.insert(n) {
            continue;
        }
        let Some((_, cyl, _)) = pierce_name(n) else {
            continue;
        };
        let Some(p) = pierce_coords_rat(jd, cyls, n) else {
            continue;
        };
        let Some(c) = cyls.get(cyl) else {
            continue;
        };
        out.extend(
            probe_dirs(&c.def.dir())
                .into_iter()
                .map(|dir| Probe::Coord { p, dir }),
        );
    }
    out
}

/// **The candidate points of a holed planar cap** — a face whose outer bound is a circle (or a cut
/// cap that still has one, [`face_circle`]) and whose holes are circles or rings: the annular cap
/// of a tube, a boss's cap around a pin's hole.
///
/// The candidates are **derived from the face's own radii** and the cylinder's own rational frame:
/// `centre + ρ·û` for `û` each of the four rational unit directions of the circle's chart
/// (`ref_dir/|ref_dir|`, `(m × ref_dir)/(|m||ref_dir|)` and their negatives — rational exactly when
/// both norms are, which every prism on a world frame has; a rotated frame has none and the face is
/// passed over) and `ρ` the half-radius and, per circle hole, the **mid-radius** `(R + r_hole)/2` —
/// the ring between two concentric rims, in that order: radius by radius, each in the four
/// directions. On a cap that leans the step is slid along the axis back into the cap's plane, which
/// keeps its distance `ρ` from the axis. Which candidate is *on the face* is [`coord_probes`]'
/// question, the one it asks of every cap's candidates.
///
/// `None`: no rational frame ([`nacre_exact::cyl_unit_frame`] — a `ref_dir` parallel or not
/// perpendicular to the axis, or a norm that is not rational) or no rational radius — the caller
/// passes the face over. A candidate whose arithmetic overflows ends the list there: those before
/// it are still asked.
fn holed_cap_candidates(
    plane: &[nacre_exact::Rat; 4],
    def: &nacre_topo::CylinderRat,
    centre: &[nacre_exact::Rat; 3],
    f: &CompFace,
) -> Option<Vec<[nacre_exact::Rat; 3]>> {
    use nacre_exact::Rat;
    let (u1, u2) = nacre_exact::cyl_unit_frame(&def.dir(), &def.ref_dir())?;
    let neg = nacre_exact::vec_neg_rat::<3>;
    let dirs = [u1, neg(&u1)?, u2, neg(&u2)?];
    // Probe circles midway between the outer rim and each hole's, at rational radii — which
    // needs the radii themselves. A face whose squared radii have no rational root is not probed
    // this way; `None` is the answer this function already gives when it has no rational frame.
    let big_r = def.radius_rat()?;
    let half = Rat::new(1, 2)?;
    let mut radii = vec![big_r.checked_mul(half)?];
    for hole in &f.inner {
        if let BoundEdges::Circle(h) = hole {
            radii.push(big_r.checked_add(h.radius_rat()?)?.checked_mul(half)?);
        }
    }
    let (n, m) = ([plane[0], plane[1], plane[2]], def.dir());
    let along = nacre_exact::dot_rat(&n, &m)?;
    let mut out = Vec::new();
    for rho in &radii {
        for u in &dirs {
            let at = || -> Option<[Rat; 3]> {
                let step = nacre_exact::vec_scale_rat(u, *rho)?;
                let rise = nacre_exact::dot_rat(&n, &step)?
                    .checked_mul(Rat::new(along.denom(), along.numer())?)?;
                let step = nacre_exact::vec_sub_rat(&step, &nacre_exact::vec_scale_rat(&m, rise)?)?;
                nacre_exact::vec_add_rat(centre, &step)
            };
            let Some(p) = at() else {
                return Some(out);
            };
            out.push(p);
        }
    }
    Some(out)
}

/// **Points inside a component's side faces**, for a component with no vertex and no cap that names
/// one — two rods' common part is bounded by pieces of their curve alone, and a point the curve
/// crosses itself at names no plane to ask along.
///
/// On a ruling the face's boundary is read as heights: a rim, the branches of a piece
/// ([`LateralLoop::Piece`]) over it, and the planes of a ring's arcs — of those over it and of those
/// that are not, whose height is one too many and parts no more than a gap in two. Strictly between
/// two neighbours there is a rational height. The point there is where a line across the axis meets
/// the cylinder, and it is offered where [`loop_parity`] says it is `RingSide::Inside`.
///
/// The rulings are taken over each loop's own arcs, where at least that loop has a height; an arc
/// with an end that is not stated offers none. **Two
/// rulings an arc and two heights a gap**: a ray lies in the plane along the axis its ruling names
/// and in the one across the axis its height names, and one edge of another component in either is
/// in the way of every ray of that ruling, or of that height.
pub(crate) fn lateral_probes(jd: &Judge<'_, WorkingPlane>, faces: &[CompFace]) -> Vec<Probe> {
    use nacre_exact::NumDef;
    use nacre_exact::cylinder_pair::{Frame, Ruling};
    let mut out = Vec::new();
    for f in faces {
        let (CompSurf::Cylinder(def), BoundEdges::Lateral(loops)) = (&f.surf, &f.outer) else {
            continue;
        };
        let frame = Frame::new(def);
        let two_over = |ends: Option<&[Ruling; 2]>| {
            let first = frame.ruling_between(ends.map(|[a, b]| [a, b]));
            // Past the first and short of where the arc ends: once round, where it has no end.
            let end = ends.map_or(&first, |[_, b]| b);
            let second = frame.ruling_between(Some([&first, end]));
            [first, second]
        };
        let heights_on = |at: &Ruling| -> Option<Vec<NumDef>> {
            let mut heights = Vec::new();
            for lp in loops {
                match lp {
                    LateralLoop::Rim(c) => {
                        heights.push(frame.height_of(&jd.world_rat(*c)?, at)?);
                    }
                    LateralLoop::Piece(piece) => {
                        for branch in &piece.branches {
                            // Where the branch stands, not how often it is crossed: ends too.
                            if branch.over(at).ok()? != ArcSpan::Outside {
                                heights.push(piece.pair.height_on(branch.upper, at)?);
                            }
                        }
                    }
                    LateralLoop::Ring(edges) => {
                        for e in edges {
                            if let Carrier::Arc(arc) = &e.carrier {
                                heights.push(frame.height_of(&jd.world_rat(arc.plane)?, at)?);
                            }
                        }
                    }
                }
            }
            heights.sort_by(|a, b| a.cmp_value(b));
            Some(heights)
        };
        let mut offer = |at: &Ruling| -> Option<()> {
            let wall = frame.wall_of(at)?;
            for gap in heights_on(at)?.windows(2) {
                let [lo, hi] = gap else { continue };
                // Two bounds may meet over this ruling: branches of a piece where their arcs end, planes
                // of a ring's arcs anywhere.
                if lo.cmp_value(hi) != core::cmp::Ordering::Less {
                    continue;
                }
                let Some(high) = NumDef::rational_between(lo, hi) else {
                    continue;
                };
                let low = NumDef::rational_between(lo, &high.into());
                for z in [Some(high), low].into_iter().flatten() {
                    let rays = roots_on(jd, def, loops, wall, z);
                    out.extend(rays.into_iter().map(|ray| Probe::Root(Box::new(ray))));
                }
            }
            Some(())
        };
        for lp in loops {
            let arcs: Vec<Option<[Ruling; 2]>> = match lp {
                LateralLoop::Rim(_) => vec![None],
                LateralLoop::Piece(piece) => {
                    piece.branches.iter().map(|b| b.ends.clone()).collect()
                }
                LateralLoop::Ring(edges) => edges
                    .iter()
                    .filter_map(|e| {
                        let Carrier::Arc(arc) = &e.carrier else {
                            return None;
                        };
                        let (lo, hi) = if arc.ccw {
                            (e.node, e.to)
                        } else {
                            (e.to, e.node)
                        };
                        let [lo, hi] = [lo, hi].map(|n| {
                            Some(frame.ruling_of(&stated_coords(jd, arc.cyl, &arc.def, n)?).0)
                        });
                        Some(Some([lo?, hi?]))
                    })
                    .collect(),
            };
            for at in arcs.iter().flat_map(|a| two_over(a.as_ref())) {
                // A ruling with a height that cannot be read offers nothing.
                let _ = offer(&at);
            }
        }
    }
    out
}

/// The rays from the points at the axis parameter `z` that `wall`, a plane along the axis, holds
/// inside the face `loops` bounds: a wall crosses the cylinder in two rulings, and either will do.
fn roots_on(
    jd: &Judge<'_, WorkingPlane>,
    def: &nacre_topo::CylinderRat,
    loops: &[LateralLoop],
    wall: [nacre_exact::Rat; 4],
    z: nacre_exact::Rat,
) -> Vec<RootRay> {
    use nacre_exact::quad::{CylinderMeet, line_meet_exact};
    let Some(across) = super::in_faces::rim_plane(def, z) else {
        return Vec::new();
    };
    let Ok(CylinderMeet::Pair { line, s }) = line_meet_exact(&wall, &across, def) else {
        return Vec::new();
    };
    s.into_iter()
        .filter(|&s| {
            let x = ChartPoint::realized(across, line.clone(), s);
            loop_parity(jd, def, loops, &x) == Ok(nacre_geom::intersect::RingSide::Inside)
        })
        .map(|from| RootRay {
            walls: [wall, across],
            line: line.clone(),
            from,
        })
        .collect()
}

/// **Two rational planes whose meet is the line through `p` along `dir`.**
///
/// The normals are **basis crosses** (`ê_k × dir`), whose components are a shuffle of `dir`'s —
/// no products, nothing to overflow. That is the same rule `SketchPlane::normal_def` states, and
/// for the same reason: the "obvious" second direction `n × u` squares the inputs' widths.
pub(super) fn planes_through_line(
    p: &[nacre_exact::Rat; 3],
    dir: &[nacre_exact::Rat; 3],
) -> Option<[[nacre_exact::Rat; 4]; 2]> {
    use nacre_exact::Rat;
    let zero = Rat::from_int(0);
    let basis = |k: usize| -> [Rat; 3] {
        let mut e = [zero; 3];
        e[k] = Rat::from_int(1);
        e
    };
    let mut ns: Vec<[Rat; 3]> = Vec::new();
    for k in 0..3 {
        if let Some(n) = nacre_exact::cross3_rat(&basis(k), dir)
            && n.iter().any(|c| *c != zero)
            && (ns.is_empty() || !nacre_exact::parallel_rat(&ns[0], &n))
        {
            ns.push(n);
        }
        if ns.len() == 2 {
            break;
        }
    }
    let [n0, n1] = <[[Rat; 3]; 2]>::try_from(ns).ok()?;
    let plane = |n: [Rat; 3]| nacre_exact::plane_coeffs_at_rat(&n, p);
    Some([plane(n0)?, plane(n1)?])
}
