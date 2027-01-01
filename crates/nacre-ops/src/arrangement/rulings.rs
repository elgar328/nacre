use super::*;
use crate::planes::WorldNum;
/// **What a lateral face leaves on a recorded wall class** — the ∥ sibling of
/// [`circle_on_class`], and like it, an answer **per extent** rather than one for the whole
/// ruling.
///
/// Asked only after the circle road answered "no circle"; **empty** (silently) unless the gate
/// **recorded** the pair — the wall within the radius (through the axis or offset from it), or
/// touching the cylinder along one ruling, where the face states its half of a plane-pair line on
/// it ([`lateral_half_of_plane_pair_lines`]), the points its boundary meets that ruling at (its
/// whole rims' and its arcs' — [`rim_points`], [`WallCycle::touches`]) and, where the operation
/// parts the material along that ruling, the knife it leaves there ([`tangent_knife`]) — and
/// declining rather than contributing
/// *partially* when it does but a piece cannot be stated — a half-contributed rectangle would
/// leave the class's 1-skeleton dangling, which is a worse lie than an honest incomplete-trace
/// mark.
///
/// The class cuts **two** rulings. Each boundary cycle is read against the class once
/// ([`cycle_on_wall`]) and leaves stations on both; each ruling is then swept along the axis
/// ([`sweep_line`]) over its stations and the face's whole rims — `Transversal` where the solid
/// straddles the wall, `Graze` where a cycle's own edge the class holds lies on the ruling, and
/// nothing where the face is not there or ends on another plane's line (a panel, a chain rim, a
/// band with holes, all by the one rule).
#[allow(clippy::too_many_arguments)]
pub(super) fn rulings_on_class<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cf: &crate::planes::CylFaceInfo<N>,
    fp: usize,
    fl: &combinatorics::FaceLoops,
    wc: usize,
    k: usize,
    which: SolidSide,
    cyls: &[crate::planes::WorkingCyl<N>],
    aliases: &Aliases,
    found: &mut Aliases,
) -> Result<OnWall, DeclineKind> {
    // **The gate's answer, first** — a class touching the cylinder
    // ([`WorkingCyl::touches`](crate::planes::WorkingCyl::touches)) gets the lateral's half of a
    // plane-pair line and no rectangle (below); otherwise
    // [`WorkingCyl::draws_rulings`](crate::planes::WorkingCyl::draws_rulings) — a class that cuts
    // the lateral, or one with no world statement that sections it on this its own arrangement
    // only, [`Silence::Sectioned`]. A pair without either record was proven clear (or never in
    // question), and contributing its rectangle anyway breaks the straddling family: the boss's own
    // wall class is a d=0 pair, and its coplanar bottom cap's chord lands on a line the plate
    // already traces. The rectangle goes exactly to the pairs whose record draws rulings.
    let sections = cyls.get(k).is_some_and(|cy| cy.sections_along(wc));
    // **A class touching the cylinder along one ruling** draws no ruling piece where the tangent
    // divides nothing; where the operation parts the material along it, the lateral leaves its
    // knife there. Where the face's own edge lies on that ruling with another plane across it, the
    // lateral states its half of that plane-pair line, by the rule the secant rulings use, on the
    // class's one ruling (`side = 0`).
    if cyls.get(k).is_some_and(|cy| cy.touches(wc)) {
        let Some(def) = cf.def.as_ref() else {
            return Err(DeclineKind::Ruling);
        };
        let shape = lateral_shape(jd, cyls, fl, def, k)?;
        let above = axis_above(jd, wc, def).ok_or(DeclineKind::Ruling)?;
        let mut grazes = Vec::new();
        let mut touches = rim_points(jd, def, &shape.rims, wc, k, 0)?;
        for (inner, ring) in &shape.cycles {
            // A closed piece of another cylinder's curve states no plane-pair line.
            let Some(nr) = ring.poly() else {
                continue;
            };
            let read = cycle_on_wall(jd, cf, def, wc, k, true, *inner, nr, aliases, cyls, found)?;
            touches.extend(&read.touches);
            let edges: Vec<usize> = read.quiet.iter().map(|&(_, i)| i).collect();
            lateral_half_of_plane_pair_lines(
                jd,
                wc,
                nr,
                &edges,
                which,
                &|_, _| Ok(above),
                &mut grazes,
            )?;
        }
        let knife = if cyls[k].parting.contains(&wc) {
            tangent_knife(jd, cf, def, fp, wc, k, which, above, &touches, cyls, found)?
        } else {
            Vec::new()
        };
        return Ok((knife, grazes, touches));
    }
    if !cyls.get(k).is_some_and(|cy| cy.draws_rulings(wc)) {
        return Ok((Vec::new(), Vec::new(), Vec::new()));
    }
    let Some(def) = cf.def.as_ref() else {
        return Err(DeclineKind::Ruling);
    };
    // The record is the crossing statement: a cut pair's plane runs within the
    // radius, so the wall meets the lateral in two rulings; the cycles' reading says where. The
    // premise is the gate's, asserted rather than re-derived — and it survived
    // the tangent wall opening precisely because a tangency is written to `tangencies`
    // and **not** as a cut: "within" still means within. A recorded pair's class has world
    // coefficients (the gate records a crossing only from them); a sectioned class's premise is
    // the gate's interval reading of the same inequality.
    debug_assert!(
        sections
            || jd.world_rat(wc).is_some_and(|w| {
                nacre_exact::point_plane_clearance(&w, &def.origin(), def.r2())
                    == nacre_exact::Orient::Negative
            }),
        "a recorded pair's plane runs within the radius"
    );
    // The face's shape from its cycles — the same reading the ⊥ road makes.
    let shape = lateral_shape(jd, cyls, fl, def, k)?;
    if has_piece(&shape) {
        return rulings_by_points(jd, cf, def, &shape, wc, k, which, cyls, found);
    }
    let LateralShape { rims, cycles, .. } = shape;
    let mut read: Vec<(&combinatorics::NamedRing, WallCycle)> = Vec::with_capacity(cycles.len());
    for (inner, ring) in &cycles {
        // A lateral another cylinder bounds went the other way above.
        let Some(nr) = ring.poly() else {
            return Err(DeclineKind::CylFaceHole);
        };
        let r = cycle_on_wall(jd, cf, def, wc, k, false, *inner, nr, aliases, cyls, found)?;
        read.push((nr, r));
    }
    let mat = SegKind::Transversal {
        mat: cf.orient_sign,
    };
    let mut out = Vec::with_capacity(2);
    let mut grazes = Vec::new();
    for side in [1i8, -1i8] {
        let mut stations: Vec<(LineEvent, NodeId)> = rim_points(jd, def, &rims, wc, k, side)?
            .into_iter()
            .map(|node| (LineEvent::Toggle, node))
            .collect();
        for (nr, r) in &read {
            // **The lateral's half of a plane-pair line** on this ruling is stated in the plane
            // vocabulary; its side is read exactly as a run's on this ruling is (`body_side`): the
            // same cycle, the same ruling, the same traversal.
            let edges: Vec<usize> = r
                .quiet
                .iter()
                .filter(|&&(s, _)| s == side)
                .map(|&(_, i)| i)
                .collect();
            lateral_half_of_plane_pair_lines(
                jd,
                wc,
                nr,
                &edges,
                which,
                &|a, b| body_side(jd, cf, def, wc, k, side, a, b).map(|(_, above)| above),
                &mut grazes,
            )?;
            stations.extend(
                r.stations
                    .iter()
                    .filter(|&&(s, ..)| s == side)
                    .map(|&(_, e, x)| (e, x)),
            );
        }
        let pieces = sweep_ruling(jd, def, k, &mut stations, mat, cyls, found)?;
        #[cfg(test)]
        if pieces
            .iter()
            .any(|(_, kind)| matches!(kind, SegKind::Graze { .. }))
        {
            let o = def.origin().map(|x| x.to_f64());
            let at = |n: NodeId| ruling_probe::height(jd, def, n);
            ruling_probe::CARVED.push(ruling_probe::Carved {
                origin: o,
                span: [at(pieces[0].0[0]), at(pieces[pieces.len() - 1].0[1])],
                kinds: pieces.iter().map(|&(_, k)| k).collect(),
            });
        }
        for (end, kind) in pieces {
            out.push(RulingTrace {
                cyl: k,
                side,
                end,
                solid: which,
                kind,
                #[cfg(test)]
                orient: cf.orient_sign,
            });
        }
    }
    Ok((out, grazes, Vec::new()))
}

/// **The rulings of a lateral another cylinder bounds** (`cyl_trace::has_piece`) — each of the class's
/// two rulings cut at every point the face's boundary has on it: the meets with the boundary's
/// sections, the ends of its edges along the ruling, and the points the class has on this cylinder's
/// curves ([`WorkingPlane::pair_points`]). The middle of each part answers for it, as on a section
/// ([`super::cyl_trace`]'s `trace_by_points`). A part on the boundary is a graze where the class holds
/// the edge over it, silent where another plane does (its half of a plane-pair line is stated apart),
/// and `Ruling` where no edge says.
///
/// Two names at one height are one point, recorded for the next round.
#[allow(clippy::too_many_arguments)]
fn rulings_by_points<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cf: &crate::planes::CylFaceInfo<N>,
    def: &nacre_exact::Cylinder<N>,
    shape: &LateralShape,
    wc: usize,
    k: usize,
    which: SolidSide,
    cyls: &[crate::planes::WorkingCyl<N>],
    found: &mut Aliases,
) -> Result<OnWall, DeclineKind> {
    use combinatorics::Wall;
    use nacre_geom::intersect::RingSide;
    let rings: Vec<(bool, &combinatorics::NamedRing)> = shape
        .cycles
        .iter()
        .filter_map(|(i, r)| Some((*i, r.poly()?)))
        .collect();
    let loops = lateral_loops(jd, cyls, shape, &rings)?;
    let frame = nacre_exact::cylinder_pair::Frame::new(def);
    let place = |n: NodeId| {
        let p = combinatorics::stated_coords(jd, k, def, n).ok_or(DeclineKind::Width)?;
        Ok(frame.ruling_of(&p))
    };
    let half = nacre_exact::NumDef::from(Rat::new(1, 2).expect("a half"));
    let mut grazes = Vec::new();
    let mut lines = Vec::new();
    for side in [1i8, -1] {
        let above = |a, b| body_side(jd, cf, def, wc, k, side, a, b).map(|(_, above)| above);
        let mut nodes: Vec<NodeId> = Vec::new();
        for &c in &shape.sections {
            nodes.push(
                combinatorics::crossing_on_ruling(jd, def, c, wc, k, side)
                    .map_err(|_| DeclineKind::Ruling)?,
            );
        }
        for p in jd.planes[wc]
            .pair_points
            .iter()
            .copied()
            .filter(|&p| jd.point_on(p, k))
        {
            let n = NodeId::pair_point(p);
            let on = combinatorics::node_ruling_side(jd, def, wc, n).ok_or(DeclineKind::Ruling)?;
            if on == side {
                nodes.push(n);
            }
        }
        // The boundary's own edges along this ruling, with what the class holds of each.
        let mut runs: Vec<([NodeId; 2], Option<SegKind>)> = Vec::new();
        for (_, nr) in &rings {
            let n = nr.walls.len();
            let mut quiet = Vec::new();
            for i in 0..n {
                let Wall::Ruling { plane, .. } = nr.walls[i] else {
                    continue;
                };
                let ends = [nr.triples[i], nr.triples[(i + 1) % n]];
                #[expect(
                    clippy::disallowed_methods,
                    reason = "a point question: does an edge's end lie on the class"
                )]
                let on_class = |&e: &NodeId| combinatorics::side_of(jd, cyls, e, wc) == Some(0);
                if !ends.iter().all(on_class)
                    || combinatorics::node_ruling_side(jd, def, wc, ends[0]) != Some(side)
                {
                    continue;
                }
                nodes.extend(ends);
                let kind = if plane == wc {
                    let body_above = above(ends[0], ends[1])?;
                    Some(SegKind::Graze { body_above })
                } else {
                    quiet.push(i);
                    None
                };
                runs.push((ends, kind));
            }
            lateral_half_of_plane_pair_lines(jd, wc, nr, &quiet, which, &above, &mut grazes)?;
        }
        nodes.sort_unstable();
        nodes.dedup();
        let mut at = Vec::with_capacity(nodes.len());
        for n in nodes {
            let (ruling, z) = place(n)?;
            at.push((n, ruling, z));
        }
        at.sort_by(|a, b| a.2.cmp_value(&b.2));
        for w in 1..at.len() {
            if at[w - 1].2.cmp_value(&at[w].2).is_eq() {
                found.record_same_point_traced(jd, cyls, at[w - 1].0, at[w].0)?;
                at[w].0 = at[w - 1].0;
            }
        }
        at.dedup_by(|a, b| a.0 == b.0);
        // Which parts each run lies over.
        let mut over: Vec<(core::ops::Range<usize>, Option<SegKind>)> = Vec::new();
        for (ends, kind) in runs {
            let mut span = [0; 2];
            for (s, e) in span.iter_mut().zip(ends) {
                let z = place(e)?.1;
                let on = at.iter().position(|x| x.2.cmp_value(&z).is_eq());
                *s = on.ok_or(DeclineKind::Ruling)?;
            }
            over.push((span[0].min(span[1])..span[0].max(span[1]), kind));
        }
        let mut pieces: Vec<([NodeId; 2], SegKind)> = Vec::new();
        for (w, ends) in at.windows(2).enumerate() {
            let [(from, ruling, lo), (to, _, hi)] = ends else {
                unreachable!("windows of two");
            };
            let p = frame.point(ruling, &lo.add(hi).mul(&half));
            let x = combinatorics::StatedPoint::new(def, &frame, &p);
            let kind = match combinatorics::loop_parity(jd, def, &loops, &x)
                .map_err(|_| DeclineKind::Ruling)?
            {
                RingSide::Inside => Some(SegKind::Transversal {
                    mat: cf.orient_sign,
                }),
                RingSide::Outside => None,
                RingSide::OnBoundary => {
                    (over.iter().find(|(span, _)| span.contains(&w)))
                        .ok_or(DeclineKind::Ruling)?
                        .1
                }
            };
            let Some(kind) = kind else { continue };
            // One piece while the face says the same.
            match pieces.last_mut() {
                Some((ends, of)) if *of == kind && ends[1] == *from => ends[1] = *to,
                _ => pieces.push(([*from, *to], kind)),
            }
        }
        lines.extend(pieces.into_iter().map(|(end, kind)| RulingTrace {
            cyl: k,
            side,
            end,
            solid: which,
            kind,
            #[cfg(test)]
            orient: cf.orient_sign,
        }));
    }
    Ok((lines, grazes, Vec::new()))
}

/// **Where a lateral face's whole rims meet ruling `side` of class `wc`** — one point per rim, its
/// section's crossing with the ruling ([`combinatorics::crossing_on_ruling`]): a whole rim goes all
/// the way round, so it meets every ruling. A secant class's sweep toggles the face there; on a
/// tangent class (`side = 0`) they are vertices of its one ruling.
fn rim_points<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    rims: &[(usize, bool)],
    wc: usize,
    k: usize,
    side: i8,
) -> Result<Vec<NodeId>, DeclineKind> {
    rims.iter()
        .map(|&(c, _)| {
            combinatorics::crossing_on_ruling(jd, def, c, wc, k, side)
                .map_err(|_| DeclineKind::Ruling)
        })
        .collect()
}

/// **The pieces of a ruling the lateral covers, swept over its stations** — the stations put in
/// order along the generator (their sections' heights, the one spelling
/// [`combinatorics::height_order_on_generator`]; a point it cannot place declines), two names at
/// one height read as one point (an exact proof, recorded for the next round and read under the
/// first name, as the plane road's sweep does), then [`sweep_line`] with `mat` where the face is.
#[allow(clippy::too_many_arguments)]
fn sweep_ruling<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    k: usize,
    stations: &mut [(LineEvent, NodeId)],
    mat: SegKind,
    cyls: &[crate::planes::WorkingCyl<N>],
    found: &mut Aliases,
) -> Result<Vec<([NodeId; 2], SegKind)>, DeclineKind> {
    let order = |a: NodeId, b: NodeId| {
        combinatorics::height_order_on_generator(jd, k, def, a, b).ok_or(DeclineKind::Ruling)
    };
    combinatorics::try_sort_by(stations, |x, y| Ok(order(x.1, y.1)?.then(x.0.cmp(&y.0))))?;
    let same: Vec<bool> = stations
        .windows(2)
        .map(|w| Ok(order(w[0].1, w[1].1)? == core::cmp::Ordering::Equal))
        .collect::<Result<_, DeclineKind>>()?;
    for i in 0..same.len() {
        if same[i] && stations[i].1 != stations[i + 1].1 {
            found.record_same_point_traced(jd, cyls, stations[i].1, stations[i + 1].1)?;
            stations[i + 1].1 = stations[i].1;
        }
    }
    sweep_line(stations, &same, |n| n, mat)
}

/// **The knife a lateral leaves on a wall that touches it, where this boolean parts the material
/// there** ([`crate::planes::WorkingCyl::parting`]) — the stretches of the tangent ruling the face
/// runs through, each stated twice as a graze on the axis side: the face's two halves leave the
/// wall along it and bend to the axis on both sides, two faces of one solid leaving the plane to
/// one side, which is a knife ([`is_knife`]). Whether it is an edge of the class's faces is the
/// knife's rule (`arrange_class`), and the chart reads the cells beside it only where it is. Where
/// the face ends on the line instead, an edge of it held by another face of its solid, the knife
/// there is the plane vocabulary's: the face's half of that plane-pair line and the other face's
/// half, a segment the fold leaves a segment (`crossings::fold_onto_rulings`).
///
/// **The stretches are the gate's reading** ([`crate::planes::WorkingCyl::through`]), not this
/// road's: where the face holds the generators on both sides of the line is a question about
/// sides **about the axis**, and the plane-side walk the secant rulings read a ring by
/// ([`combinatorics::ring_against_plane`]) cannot ask it of a tangent wall — the whole cylinder
/// lies on one side of it, and the plane through the axis that tells a secant wall's two rulings
/// apart holds the opposite generator too. Each end is a point this road has put on the line for the
/// face's boundary (`touches`), found by its height; other names at that height are one point with it,
/// recorded so for the next round. On a line another class shares
/// ([`crate::planes::SharedRuling`]) the knife's pieces fold into that line's station's tangent
/// halves (`cyl_chart::Station::tangent_rulings`).
///
/// A face the gate wrote nothing for, or could not read, declines (`Ruling`): every face on a
/// cylinder whose pair writes a row is read, and `parting` comes from the stretches of those rows.
/// No face declines so in the suite, the ignored sweep, the census or the kit.
#[allow(clippy::too_many_arguments)]
fn tangent_knife<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cf: &crate::planes::CylFaceInfo<N>,
    def: &nacre_exact::Cylinder<N>,
    fp: usize,
    wc: usize,
    k: usize,
    which: SolidSide,
    above: bool,
    touches: &[NodeId],
    cyls: &[crate::planes::WorkingCyl<N>],
    found: &mut Aliases,
) -> Result<Vec<RulingTrace>, DeclineKind> {
    #[cfg(not(test))]
    let _ = cf;
    let pieces = cyls[k]
        .through
        .iter()
        .find(|t| t.wall == wc && t.face == fp)
        .ok_or(DeclineKind::Ruling)?
        .read
        .as_ref()
        .map_err(|_| DeclineKind::Ruling)?;
    let points: Vec<(NodeId, crate::planes::AxisParam<N>)> = if pieces.is_empty() {
        Vec::new()
    } else {
        touches
            .iter()
            .map(|&n| Some((n, combinatorics::axis_param_on_cylinder(jd, cyls, n, def)?)))
            .collect::<Option<_>>()
            .ok_or(DeclineKind::Ruling)?
    };
    let mut name = |at: nacre_exact::QuadVal<N>| -> Result<NodeId, DeclineKind> {
        let at = crate::planes::AxisParam::from(at);
        let mut first = None;
        for (n, h) in &points {
            if h.cmp_value(&at).ok_or(DeclineKind::Ruling)?.is_ne() {
                continue;
            }
            match first {
                None => first = Some(*n),
                Some(f) if f != *n => found.record_same_point_traced(jd, cyls, f, *n)?,
                Some(_) => {}
            }
        }
        first.ok_or(DeclineKind::Ruling)
    };
    let mut out = Vec::with_capacity(2 * pieces.len());
    for [lo, hi] in pieces {
        let end = [name(lo.clone())?, name(hi.clone())?];
        for _ in 0..2 {
            out.push(RulingTrace {
                cyl: k,
                side: 0,
                end,
                solid: which,
                kind: SegKind::Graze { body_above: above },
                #[cfg(test)]
                orient: cf.orient_sign,
            });
        }
    }
    Ok(out)
}

/// What a lateral face leaves on a wall class ([`rulings_on_class`]): its ruling pieces, its halves
/// of the plane-pair lines it ends on, and on a class touching the cylinder the points its boundary
/// meets that class's ruling at.
type OnWall = (Vec<RulingTrace>, Vec<Seg>, Vec<NodeId>);

/// What one boundary cycle of a lateral leaves on a wall class ([`cycle_on_wall`]).
struct WallCycle {
    /// Stations on the class's rulings, `(side, event, name)` — `side` the ruling's identity
    /// ([`combinatorics::node_ruling_side`]).
    stations: Vec<(i8, LineEvent, NodeId)>,
    /// The cycle's edges lying on a ruling of the class with another plane across them, `(side,
    /// edge)` — plane-pair lines the lateral ends on ([`lateral_half_of_plane_pair_lines`]).
    quiet: Vec<(i8, usize)>,
    /// On a tangent class, where the cycle's arcs meet its one ruling — inside an arc or at its
    /// end: points of the line every statement of it is cut at (`Trace::tangent_points`).
    touches: Vec<NodeId>,
}

/// Where an arc of a cycle meets a wall class's rulings: the points strictly inside it, and the
/// point at each of its two ends (`at[0]` the edge's start, `at[1]` its end) — each with the
/// ruling it lies on.
#[derive(Clone, Default)]
struct ArcMeet {
    inside: Vec<(i8, NodeId)>,
    at: [Option<(i8, NodeId)>; 2],
}

/// **One boundary cycle of a lateral read against a wall class** — a class along the axis, which
/// meets the lateral in its rulings: two for a secant class, one for a tangent one (`tangent`).
///
/// **Whether the boundary crosses the class where it meets it is the walk's**
/// ([`combinatorics::ring_against_plane`]), the one rule every line road reads a ring by: a
/// contact — one corner on a ruling, or a run of the cycle's edges along it — is a crossing
/// exactly when its two off-line neighbours lie on opposite sides of the class. A ruling edge
/// with a point on the class lies in it (both run along the axis), so it is `On`; an arc leaving
/// a node on the class leaves to the side its tangent points ([`combinatorics::arc_departure`]).
///
/// **Where an arc meets a ruling is read once per arc and side**, before the walk: the class
/// crosses the arc's section at one point on each of its two rulings
/// ([`combinatorics::crossing_on_ruling`], the name every road gives that point), which the arc
/// holds strictly inside, at an end, or not at all ([`combinatorics::theta_place`]). An end there
/// is one point under two names, an exact proof recorded for the next round
/// ([`Aliases::record_same_point`]). The walk counts an arc's crossings off this reading — an end
/// is never inside, so the count needs no end the walk found — and a `Crossing` is named by it. A
/// tangent class meets each section's plane in a line that touches the cylinder, at the one point
/// of its one ruling (`side = 0`, the double root): the same reading places it on the arc, but an
/// arc holding it touches the class there and crosses nothing, so the walk counts no crossing and
/// the point goes out as a vertex of the ruling ([`WallCycle::touches`]).
///
/// The walk's features become stations on the ruling they lie on ([`combinatorics::node_ruling_side`]):
/// - a **crossing** inside an arc toggles the face there;
/// - a **corner** on a ruling — one node, two arcs meeting there — toggles it exactly when the
///   walk's flanks differ, named by the arriving arc's end;
/// - a **run** of the cycle's edges along the ruling holds the face on one side, `σ·τ·κ·side`
///   (`body_side`), and past each of its ends the face holds both sides exactly where the off-line
///   neighbour leaves to the side it does not hold ([`combinatorics::past_run_ends`]). Each stretch
///   of it is stated by whoever holds its edges, and where the holder changes the run goes on, the
///   face still on one side:
///   - a stretch held by the class is a `Graze` over its extent, toggling the face exactly when what
///     lies past its two ends differs — over a whole run, when its flanks differ: a panel's arcs
///     both lie on its own side (no toggle: absent above and below); a chain's arrive from the
///     outer half and leave into the inner (toggle: transversal below, absent above); a band's
///     notch hole has both on the hole's side (no toggle);
///   - a stretch held by another plane `t` is the plane pair `wc ∩ t`, which `t`'s own trace states
///     as a graze run on this class: its edges go out as `quiet` for the lateral's half in the plane
///     vocabulary, and it toggles the face at each end past which the face holds both — the two
///     ends of a notch in the face, one end of a lateral climbing a box's edge on its own rod's
///     tangent line (the `tangent_junction` scoreboard), neither end of a panel, neither end that
///     meets a stretch the class holds (the `ruling_holders` scoreboard: a hole whose wall changes
///     on the ruling).
///
/// Past every feature, then, the face differs exactly when its flanks do; who holds a run says
/// only who states its line.
///
/// Declined by name: wherever a point, an order or a side cannot be formed exactly — an arc's
/// meeting with a ruling, a node's ruling, two points on a generator or about the axis — and a
/// cycle the walk cannot read or that lies wholly in the class (`Ruling`); a run whose nodes stand
/// on two rulings or of no length (`CylHoleFeature`).
#[allow(clippy::too_many_arguments)]
fn cycle_on_wall<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cf: &crate::planes::CylFaceInfo<N>,
    def: &nacre_exact::Cylinder<N>,
    wc: usize,
    k: usize,
    tangent: bool,
    inner: bool,
    nr: &combinatorics::NamedRing,
    aliases: &Aliases,
    cyls: &[crate::planes::WorkingCyl<N>],
    found: &mut Aliases,
) -> Result<WallCycle, DeclineKind> {
    use crate::combinatorics::{EdgeMeet, Feature, PastRun, RingWalk, ThetaPlace, Wall};
    #[cfg(not(test))]
    let _ = inner;
    let ring = &nr.triples;
    let n = ring.len();
    // **Identity is the table's** — a crossing named here and a corner the cycle carries can be
    // one point under two names, and the seeds have usually told the table so
    // (`Aliases::record_on_cylinder`). Where the geometry proves two names one point the tables do
    // not hold yet (one angle on an arc's circle, one height on a ruling), the proof is recorded in
    // `found` for the next round, not refused.
    let same =
        |found: &Aliases, x: NodeId, y: NodeId| aliases.one_point(x, y) || found.one_point(x, y);
    let mut meets: Vec<ArcMeet> = vec![ArcMeet::default(); n];
    let mut touches: Vec<NodeId> = Vec::new();
    let sides: &[i8] = if tangent { &[0] } else { &[1, -1] };
    for (i, meet) in meets.iter_mut().enumerate() {
        let Wall::Arc {
            ccw: nu, plane: c, ..
        } = nr.walls[i]
        else {
            continue;
        };
        let (a, b) = (ring[i], ring[(i + 1) % n]);
        let (lo, hi) = if nu { (a, b) } else { (b, a) };
        for &side in sides {
            let node = combinatorics::crossing_on_ruling(jd, def, c, wc, k, side)
                .map_err(|_| DeclineKind::Ruling)?;
            let (end, inside) = if same(found, node, a) {
                (Some(a), false)
            } else if same(found, node, b) {
                (Some(b), false)
            } else {
                match combinatorics::theta_place(jd, k, def, lo, hi, node)
                    .ok_or(DeclineKind::Ruling)?
                {
                    ThetaPlace::At(e) => {
                        found.record_same_point_traced(jd, cyls, [lo, hi][e], node)?;
                        (Some([lo, hi][e]), false)
                    }
                    ThetaPlace::Inside => (None, true),
                    ThetaPlace::Outside => (None, false),
                }
            };
            // A touch is no crossing: the walk's count and the run ends read `meets` alone.
            if tangent {
                if inside {
                    touches.push(node);
                }
                touches.extend(end);
                continue;
            }
            if inside {
                meet.inside.push((side, node));
            }
            // A closed arc's two ends are one node.
            if end == Some(a) {
                meet.at[0] = Some((side, node));
            }
            if end == Some(b) {
                meet.at[1] = Some((side, node));
            }
        }
    }
    // A piece meets a plane touching this cylinder at named points alone, its ends.
    if tangent {
        for i in (0..n).filter(|&i| matches!(nr.walls[i], Wall::Piece { .. })) {
            for x in [ring[i], ring[(i + 1) % n]] {
                #[expect(
                    clippy::disallowed_methods,
                    reason = "a point question: does a piece's end lie on the class"
                )]
                let on = combinatorics::side_of(jd, cyls, x, wc) == Some(0);
                if on {
                    touches.push(x);
                }
            }
        }
    }
    let features = match combinatorics::ring_against_plane(
        jd,
        cyls,
        ring,
        wc,
        |i| match nr.walls[i] {
            Wall::Ruling { .. } => Some(EdgeMeet::On),
            Wall::Arc { cyl: c, ccw, plane } => {
                combinatorics::arc_departure(jd, cyls, ring[i], plane, wc, c, ccw)
            }
            // A cylinder lies on its axis' side of a plane touching it, and so does its curve with
            // another: one along the touch is refused with the pair, by the plane that holds it.
            Wall::Piece { .. } if tangent => (|| {
                let w = jd.world_rat(wc)?;
                Some(EdgeMeet::Departs {
                    side: jd.outward_fix(wc)?
                        * nacre_exact::point_side(&w, &def.origin()).signum() as i8,
                    tangent: ring[i] == ring[(i + 1) % n],
                })
            })(),
            Wall::Plane(_) | Wall::Piece { .. } => None,
        },
        |i, _| u8::try_from(meets[i].inside.len()).ok(),
    ) {
        RingWalk::Met(f) => f,
        // A cycle lying wholly in the class is no face; a node the walk cannot name is the
        // refusal every other consumer makes of it.
        RingWalk::AllOn | RingWalk::Unnameable => return Err(DeclineKind::Ruling),
    };
    let held = |i: usize| matches!(nr.walls[i], Wall::Ruling { plane: t, .. } if t == wc);
    // The ruling a run stands on: every node of it on one.
    let run_side = |nodes: &[NodeId]| -> Result<i8, DeclineKind> {
        let mut out = None;
        for &x in nodes {
            let s = combinatorics::node_ruling_side(jd, def, wc, x).ok_or(DeclineKind::Ruling)?;
            match out {
                None => out = Some(s),
                // An edge whose two ends answer differently is not a ruling at all — it
                // would have to cross the plane through the axis. Named rather than silently
                // mis-placed.
                Some(p) if p != s => return Err(DeclineKind::CylHoleFeature),
                Some(_) => {}
            }
        }
        out.ok_or(DeclineKind::Ruling)
    };
    let mut read = WallCycle {
        stations: Vec::new(),
        quiet: Vec::new(),
        touches,
    };
    let mut run_ends: Vec<(i8, NodeId)> = Vec::new();
    for f in features {
        match f {
            Feature::Crossing { edge, nth, .. } => {
                let Wall::Arc { ccw, .. } = nr.walls[edge] else {
                    unreachable!(
                        "a ruling runs along the axis as the class does: it lies in the class or \
                         wholly on one side, so its two ends never straddle it"
                    );
                };
                let (side, node) = match meets[edge].inside[..] {
                    [x] => x,
                    [x, y] => {
                        let x_first =
                            combinatorics::met_first(jd, k, def, ccw, ring[edge], x.1, y.1)
                                .ok_or(DeclineKind::Ruling)?;
                        if (nth == 0) == x_first { x } else { y }
                    }
                    // Where the walk asked, it was given this count. Where it did not — ends on
                    // opposite sides — the arc's section meets the class once on each ruling, and
                    // an arc between the two sides holds exactly one of those points strictly
                    // inside, and the ends' sides and the points' places are both proven readings.
                    _ => unreachable!("the walk counts an arc's crossings off its reading"),
                };
                read.stations.push((side, LineEvent::Toggle, node));
            }
            Feature::Run {
                first,
                len: 1,
                flanks_differ,
                ..
            } => {
                // A corner on a ruling: the boundary crosses the class there or touches it, by the
                // walk's flanks. Its two edges are arcs (a ruling edge from a node on the class lies
                // in it, and would lengthen the run), and the arriving one's reading names it.
                if tangent || !flanks_differ {
                    continue;
                }
                let at = meets[(first + n - 1) % n].at[1].or(meets[first].at[0]);
                let (side, node) = at.ok_or(DeclineKind::Ruling)?;
                read.stations.push((side, LineEvent::Toggle, node));
            }
            Feature::Run {
                first,
                len,
                flanks_differ,
                flank,
                ..
            } => {
                let edges: Vec<usize> = (0..len - 1).map(|j| (first + j) % n).collect();
                let nodes: Vec<NodeId> = (0..len).map(|j| ring[(first + j) % n]).collect();
                let (start, end) = (nodes[0], nodes[len - 1]);
                // The run lies on one generator and is travelled one way, so its ruling, its travel
                // `τ` and the side the face holds are the run's, and what the face holds past each
                // of its two ends is read once ([`combinatorics::past_run_ends`]). A tangent class
                // reads none of a cycle's stations, only its `quiet` edges and `touches`.
                let reading = if tangent {
                    None
                } else {
                    let side = run_side(&nodes)?;
                    let (tau, body_above) = body_side(jd, cf, def, wc, k, side, start, end)?;
                    let past = combinatorics::past_run_ends(
                        body_above,
                        flank,
                        jd.planes[wc].frame_sign,
                        flanks_differ,
                    );
                    Some((side, tau, body_above, past))
                };
                let side = reading.map_or(0, |r| r.0);
                // **Each stretch of the run is stated by whoever holds its edges**: the class's own
                // (`held`) is a `Graze`, another plane's `t` is the plane pair `wc ∩ t` as `quiet`.
                // Where the holder changes the run goes on, so the face holds one side past that
                // node; past an end of the run it holds what `past_run_ends` read. A stretch the
                // class holds toggles the face exactly when what lies past its two ends differs; one
                // another plane holds toggles it at each end past which the face holds both sides.
                let mut j0 = 0;
                while j0 < len - 1 {
                    let holds = held(edges[j0]);
                    let j1 = (j0..len - 1)
                        .find(|&j| held(edges[j]) != holds)
                        .unwrap_or(len - 1);
                    let (a, b) = (nodes[j0], nodes[j1]);
                    // A tangent class seated on the lateral states its edge itself
                    // (`trace_plane`'s tangent ruling); nothing to add here.
                    if holds && tangent {
                        j0 = j1;
                        continue;
                    }
                    if let Some((side, tau, body_above, past)) = reading {
                        let both = [
                            j0 == 0 && past[0] == PastRun::Both,
                            j1 == len - 1 && past[1] == PastRun::Both,
                        ];
                        if holds {
                            let (n_lo, n_hi) = if tau > 0 { (a, b) } else { (b, a) };
                            #[cfg(test)]
                            ruling_probe::GRAZE_SIDE.push(ruling_probe::GrazeSide {
                                inner,
                                body_above,
                                ny: jd.planes[wc].plane.normal().as_array()[1],
                                origin: def.origin().map(|x| x.to_f64()),
                                span: [
                                    ruling_probe::height(jd, def, n_lo),
                                    ruling_probe::height(jd, def, n_hi),
                                ],
                            });
                            read.stations
                                .push((side, LineEvent::GrazeStart { body_above }, n_lo));
                            read.stations.push((
                                side,
                                LineEvent::GrazeEnd {
                                    toggle: both[0] != both[1],
                                },
                                n_hi,
                            ));
                        } else {
                            for (both, at) in both.into_iter().zip([a, b]) {
                                if both {
                                    read.stations.push((side, LineEvent::Toggle, at));
                                }
                            }
                        }
                    }
                    if !holds {
                        read.quiet.extend(edges[j0..j1].iter().map(|&i| (side, i)));
                    }
                    run_ends.extend([(side, a), (side, b)]);
                    j0 = j1;
                }
            }
        }
    }
    // A run's end at an arc's meeting height on its ruling is that meeting too: one height on one
    // generator, an exact proof recorded for the next round.
    for meet in &meets {
        for &(side, node) in meet.at.iter().flatten() {
            for &(s, r) in &run_ends {
                if s == side
                    && !same(found, r, node)
                    && combinatorics::height_order_on_generator(jd, k, def, r, node)
                        == Some(core::cmp::Ordering::Equal)
                {
                    found.record_same_point_traced(jd, cyls, r, node)?;
                }
            }
        }
    }
    Ok(read)
}

/// The side of `wc` the face's body lies on along an edge of its cycle that runs on ruling `side`
/// from `start` to `end`, with the ring's travel along the axis `τ` — see [`plus_theta_is_above`],
/// the one spelling of the product.
#[allow(clippy::too_many_arguments)]
fn body_side<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cf: &crate::planes::CylFaceInfo<N>,
    def: &nacre_exact::Cylinder<N>,
    wc: usize,
    k: usize,
    side: i8,
    start: NodeId,
    end: NodeId,
) -> Result<(i8, bool), DeclineKind> {
    let tau: i8 = match combinatorics::height_order_on_generator(jd, k, def, end, start)
        .ok_or(DeclineKind::Ruling)?
    {
        core::cmp::Ordering::Equal => return Err(DeclineKind::CylHoleFeature), // no length
        o => nacre_exact::Orient::from(o).signum(),
    };
    let theta_dot_stored: i8 = if plus_theta_is_above(jd, wc, side).ok_or(DeclineKind::Ruling)? {
        1
    } else {
        -1
    };
    let body_above =
        i32::from(material_theta_sign(cf.orient_sign, tau)) * i32::from(theta_dot_stored) > 0;
    Ok((tau, body_above))
}

/// **The lateral's half of a plane-pair line on a ruling of class `wc`** — the cycle's `edges`
/// lying there with another plane `t` across them ([`cycle_on_wall`]'s `quiet`).
///
/// Such an edge lies on the ruling with the face *across* it being another plane `t` —
/// the fillet's tangent edge, when `wc` passes through the axis and so contains the tangent
/// ruling; a half cylinder's flat edge, when `wc` is a wall tangent to it there. That line is a
/// plane-pair line (`wc ∩ t`), and the lateral **ends** there, so the plane vocabulary states it —
/// the half of the one rule for a line that is a ruling and a plane-pair line at once (the other
/// half: where the lateral runs on across the line, the line is the other solid's edge and the
/// ruling vocabulary states it — `split_rulings`' fold). The face `t` states the line from its
/// side (a graze run). But the solid's material near that line lies on **both** sides of `wc`, or
/// on one side twice — and an edge's mask is the sum of its faces' statements (`edge_mask`: two
/// grazes of one solid flip both bits when they lie on opposite sides, none when on one). So the
/// lateral states its side too — as a `Seg` on that line, so `merge_coincident` joins it with
/// `t`'s — and nothing in the ruling vocabulary.
///
/// The side, `body_above`, is the caller's: on a secant ruling the face leaves the line along
/// `±θ` and crosses `wc` there (first order — `body_side`); on a tangent one it leaves along `wc`
/// itself and bends to the axis on both sides of the line, so its side is the axis side
/// ([`crate::planes::axis_above`] — second order, a boss's and a bore's alike).
///
/// The two orders are the ladder CGAL's conic arrangement climbs to order two curves that touch:
/// by the first derivative, then the second.
fn lateral_half_of_plane_pair_lines<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    wc: usize,
    nr: &combinatorics::NamedRing,
    edges: &[usize],
    which: SolidSide,
    body_above: &dyn Fn(NodeId, NodeId) -> Result<bool, DeclineKind>,
    grazes: &mut Vec<Seg>,
) -> Result<(), DeclineKind> {
    let n = nr.triples.len();
    for &i in edges {
        let combinatorics::Wall::Ruling { plane: t, .. } = nr.walls[i] else {
            unreachable!("a run on a ruling is made of ruling edges");
        };
        let (a, b) = (nr.triples[i], nr.triples[(i + 1) % n]);
        let above = body_above(a, b)?;
        let pin = |x: NodeId| combinatorics::pin_for(jd, wc, t, x).ok_or(DeclineKind::Ruling);
        grazes.push(Seg {
            wall: t,
            end: [a, b],
            end_h: [pin(a)?, pin(b)?],
            solid: which,
            kind: SegKind::Graze { body_above: above },
        });
    }
    Ok(())
}
