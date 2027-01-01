use super::*;
use crate::planes::WorldNum;
use nacre_exact::Num;
/// `split_circles`' product: `None` when nothing crossed (the caller keeps its slices), else the
/// split segments, the still-whole circles, the arcs, and each cut circle's [`CutRim`].
type SplitCircles = Option<(
    Vec<MergedSeg>,
    Vec<MergedCircle>,
    Vec<Piece>,
    Vec<(usize, CutRim)>,
)>;

/// **Cut every circle a segment meets — crossing or tangent — into arcs, and the segments with
/// it.** Every segment — the class's knives too ([`is_knife`]): a curve is cut at every vertex on
/// it, and where a knife meets a circle (the end of an edge lying in this plane, or its crossing)
/// is where the other solid's faces meet the lateral.
///
/// This is the arc split. What it does *not* do is find the crossings — [`circle_crossings`] names
/// them. The work here is ordering: around the circle (θ,
/// [`nacre_exact::quad::circular_order_about_seam`]) to make arcs, and along each segment
/// ([`combinatorics::order_located`]) to make sub-segments.
///
/// A circle nothing crosses is returned **whole**, on its own road. The parallel
/// road shrinks to the population it is actually about.
pub(super) fn split_circles<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    wc: usize,
    segs: &[MergedSeg],
    circles: &[MergedCircle],
    aliases: &mut Aliases,
) -> Result<SplitCircles, BoolError> {
    // Nothing to cross. The ends below are built for the whole slice at once, so the empty case has
    // to be answered before them or an empty class would start declining. `split_rulings` opens
    // with the same line. Measured: **61993** times over the suite — this is the common case, not
    // an edge one.
    if circles.is_empty() {
        return Ok(None);
    }
    // Which nodes land on each circle, and which on each segment. Collected together because one
    // crossing is a point of both — splitting only one of them would leave the other's edge running
    // through a vertex it does not have.
    let mut on_circle: Vec<Vec<NodeId>> = vec![Vec::new(); circles.len()];
    // **A contribution's own ends are cut points, and that is a rule rather than a hope.**
    // Where a lateral face's hole starts is where the material a class sees changes, and the
    // arrangement's own principle is that such a place is a vertex. Feeding both ends of every
    // extent in here is what makes it one — after which no arc straddles a boundary and the
    // distribution below is a containment test with no partial case to arbitrate.
    for (ci, circ) in circles.iter().enumerate() {
        for &(_, _, arc) in &circ.merged {
            if let Some(ends) = arc {
                on_circle[ci].extend(ends);
            }
        }
    }
    // The points of two cylinders' curves on this class are vertices of both cylinders' traces.
    for &p in &jd.planes[wc].pair_points {
        for (ci, circ) in circles.iter().enumerate() {
            if jd.point_on(p, circ.cyl) {
                on_circle[ci].push(NodeId::pair_point(p));
            }
        }
    }
    // **Where a segment's ends are, asked once per segment — and a missing one is not
    // fatal.** A pierce end has no rational coordinate at any width, and nothing below needs a
    // coordinate to decide anything; the one thing that reads it is a **filter**.
    let seg_coords: Vec<[Option<[N; 3]>; 2]> = segs
        .iter()
        .map(|s| s.end.map(|t| combinatorics::node_coords_rat(jd, t)))
        .collect();
    // The circle of cylinder `cyl` — one per cylinder class, as `merge_circles` groups them.
    let index = |cyl: usize| {
        circles
            .iter()
            .position(|c| c.cyl == cyl)
            .expect("a cylinder this split listed")
    };
    let here: Vec<usize> = circles.iter().map(|c| c.cyl).collect();
    let (mut on_seg, cuts) = collect(
        jd,
        cyls,
        wc,
        segs,
        aliases,
        &here,
        |si, sg, cyl| {
            let circ = &circles[index(cyl)];
            let def = &cyls[cyl].def;
            let (o, m, r2) = (def.origin(), def.dir(), def.r2());
            // **The cheap rejection runs where it can be formed, and skipping it asks
            // *more*, not less.** `segment_meets_cylinder` needs both endpoints' coordinates; where
            // one is a pierce point the question goes straight to `circle_crossings`, which answers
            // `Miss` exactly when the line misses. Losing the filter costs a solve, never an answer.
            // Its premise is a segment ⊥ the axis — every segment of a class across the axis — so
            // a class sectioning the cylinder obliquely skips it: there the filter would read a
            // segment that leans along the axis as one that does not, and drop a real crossing.
            if !cyls[cyl].sections_oblique(wc)
                && let [Some(p0), Some(p1)] = &seg_coords[si]
                && (nacre_exact::same_all(p0, p1)
                    || !nacre_exact::segment_meets_cylinder(p0, p1, &o, &m, r2))
            {
                return Ok(Vec::new());
            }
            let Some(xs) = circle_crossings(jd, wc, circ, def, sg)? else {
                return Err(reject(RejectReason::WitnessNotRational));
            };
            // **A touch is a cut point like a crossing** (root `Double`): where two curves meet,
            // crossing or tangent, the point is a vertex of both, and a vertex nothing bends at
            // dissolves in the cleanup (`assembly::coplanar::dissolve_straight_angles`); a whole
            // rim keeps one (`nacre_topo::Edge::vertices`). Without
            // the vertex the cell walk cannot part a region that meets the rest only at the
            // touch: a disk tangent to two opposite edges of a face would be one face of two
            // pieces, and a hole tangent to the outer ring at one point two loops meeting where
            // neither has a vertex — what STEP calls intersecting loops.
            Ok(xs.into_iter().map(|n| (n, None)).collect())
        },
        // **A crossing shown off every arc the class carries is no cut point** — asked against each
        // arc's two ends alone ([`combinatorics::theta_between`]), under the table's name, so the
        // points of the circle's continuation are never ordered against each other: two names
        // there for one point would refuse a point no edge of this class has. An arc's own ends
        // are cut points by construction (fed in above), and a crossing that is another name of
        // one is that end. Two circles drop nothing: one with a contribution that is the whole
        // circle (every crossing is on it), and one with no contribution (where «off every arc»
        // would be an empty truth). A contribution whose ends are one point is not asked about
        // here: the split below refuses it whatever this drops.
        // What cannot be shown off stays a cut point: off an arc it is a vertex where nothing
        // crosses the segment, which costs a vertex, where dropping a crossing on an arc would
        // lose one. Cutting every crossing of the whole circle instead puts a vertex on the segment
        // where nothing crosses it (measured: 4 per op on the `tangentline slab 1.6` controls, 16 on
        // `rrect-box`, 0 on the other 353 census rows), and where that point *is* a vertex of the
        // segment already (a face through the top of a fillet's circle: the user's gusset foot,
        // `y = 0 = −2 + r`) the segment split refuses it as two names for one point.
        //
        // The crossing travels under the table's name: a class through a corner names the corner
        // again here, and the tables key by name.
        |al, cyl, n, _meet| {
            let ci = index(cyl);
            let x = al.canon_point(n);
            let on = Landing::On {
                cut: Some(ci),
                node: x,
                ties: Vec::new(),
            };
            let Some(extents) = circles[ci]
                .merged
                .iter()
                .map(|&(_, _, arc)| arc)
                .collect::<Option<Vec<[NodeId; 2]>>>()
            else {
                return on;
            };
            let off = !extents.is_empty()
                && !extents.iter().flatten().any(|&e| al.one_point(e, x))
                && extents.iter().all(|&[p, q]| {
                    combinatorics::theta_between(jd, cyl, &cyls[cyl].def, p, q, x) == Some(false)
                });
            if off { Landing::Off } else { on }
        },
    )?;
    for (ci, n) in cuts {
        on_circle[ci].push(n);
    }

    // Nothing crossed: the caller keeps its own slices and no edge is copied. The common case
    // pays for the question and not for an answer it does not need.
    if on_circle.iter().all(|v| v.is_empty()) {
        return Ok(None);
    }
    let mut out_circles = Vec::new();
    let mut arcs = Vec::new();
    let mut cut_rims: Vec<(usize, CutRim)> = Vec::new();

    for (ci, circ) in circles.iter().enumerate() {
        let raw = std::mem::take(&mut on_circle[ci]);
        if raw.is_empty() {
            out_circles.push(circ.clone());
            continue;
        }
        let is_end = |n: NodeId| {
            circ.merged
                .iter()
                .any(|&(_, _, arc)| arc.is_some_and(|e| e.contains(&n)))
        };
        // One node per point, asked of the table; an arc's own end keeps its name, because the
        // arc is looked up by it below.
        let mut nodes: Vec<NodeId> = Vec::with_capacity(raw.len());
        for n in raw {
            match nodes.iter().position(|&m| aliases.one_point(m, n)) {
                Some(i) => {
                    if is_end(n) && !is_end(nodes[i]) {
                        nodes[i] = n;
                    }
                }
                None => nodes.push(n),
            }
        }
        nodes.sort_unstable();
        // ---- the circle → arcs, in θ order about the seam ----
        // **One θ is one point** — a tie of the exact order is a proof — so the names a group
        // holds are recorded as one for the next round ([`Aliases::record_same_point`]) and the
        // group stands under one of them: an arc's end where it holds one, because the arcs are
        // looked up by their ends.
        let groups = combinatorics::theta_groups(jd, circ.cyl, &cyls[circ.cyl].def, &nodes)
            .map_err(|e| reject(e.reason()))?;
        let mut kept: Vec<NodeId> = Vec::with_capacity(groups.len());
        for g in &groups {
            let keep = g
                .iter()
                .copied()
                .find(|&i| is_end(nodes[i]))
                .unwrap_or(g[0]);
            for &i in g {
                if i != keep && !aliases.one_point(nodes[keep], nodes[i]) {
                    aliases
                        .record_same_point(jd, cyls, nodes[keep], nodes[i])
                        .or_reject()?;
                }
            }
            kept.push(nodes[keep]);
        }
        let nodes = kept;
        let order: Vec<usize> = (0..nodes.len()).collect();
        // θ position of each node, so an extent can be tested against an arc by rank alone.
        let mut at = vec![0usize; order.len()];
        for (k, &i) in order.iter().enumerate() {
            at[i] = k;
        }
        let place = |x: NodeId| {
            nodes
                .iter()
                .position(|&m| aliases.one_point(m, x))
                .map(|i| at[i])
                .expect("an extent's ends were fed into this very split")
        };
        // **A contribution's two ends are two points of its circle** ([`CircleTrace::arc`]),
        // asked here, once, by place, after the ties are recorded: the ends may be one name, two
        // names the table joined after the merge (the dedup above folds them), or two the θ order
        // above has just tied, and the rank test below would read each as covering nothing.
        if circ
            .merged
            .iter()
            .any(|&(_, _, arc)| arc.is_some_and(|[p, q]| place(p) == place(q)))
        {
            return Err(reject(RejectReason::CoincidentNodes));
        }
        for k in 0..order.len() {
            // **Each arc takes only the contributions that cover it.** A lateral face with a
            // hole marks its class over an *arc*, and the arc inside the hole is a piece of circle
            // that face does not bound at all — copying the circle's whole contribution list onto
            // it would flip the bits of a face that is not there. Cyclic containment by rank:
            // `[p, q)` runs counter-clockwise from `p`, so arc `k` is inside it exactly when `k`
            // sits between their ranks the same way round.
            let merged = circ
                .merged
                .iter()
                .filter(|&&(_, _, arc)| match arc {
                    None => true,
                    Some([p, q]) => {
                        let (a, b) = (place(p), place(q));
                        if a <= b {
                            a <= k && k < b
                        } else {
                            a <= k || k < b
                        }
                    }
                })
                .map(|&(s, kind, _)| (s, kind))
                .collect::<Vec<_>>();
            // **A piece no contribution covers is not an edge**. A partial rim — a
            // fillet's quarter, a slot's half — states its arc alone, and the rest of the circle
            // bounds no face on this class; emitted, it stood as a phantom edge that tied with
            // the tangent wall's line at the fillet's corner (`UnorderedEdges`, measured). The
            // straight road sets its knives apart (`split_class_edges`); this is the arc's twin.
            // The rim's cut nodes stay in `cut_rims` either way.
            if merged.is_empty() {
                continue;
            }
            arcs.push(Piece {
                on: OnCurve::Arc { cyl: circ.cyl },
                end: [nodes[order[k]], nodes[order[(k + 1) % order.len()]]],
                merged,
            });
        }
        // A cut rim tells the lateral's chart where a line of it is cut — a section of any plane
        // not along the axis.
        cut_rims.push((
            circ.cyl,
            CutRim {
                nodes: order.iter().map(|&k| nodes[k]).collect(),
            },
        ));
    }
    // ---- segments → sub-segments, in line order ----
    let out_segs = split_segments_at(jd, cyls, wc, segs, &mut on_seg, aliases)?;

    Ok(Some((out_segs, out_circles, arcs, cut_rims)))
}

/// **Cut every segment at the points collected on it** — the one emitter the arc split and the
/// ruling split share.
///
/// **One emitter for both splits.** Both roads collect crossings onto their segments and then have
/// to put them in order, refuse the ones that coincide, and hand each piece the sense the whole
/// segment ran in — one piece of work, so one copy. One consequence of sharing it: an end a
/// cylinder pins passes both splits or neither, rather than one road being taught and the other
/// forgotten.
///
/// **A cut point keeps the name it arrived under.** On a pencil a point is solved by its own
/// name's pair and compared as a coordinate on the line, so the order is the same whichever pair's
/// direction labels its root; re-minting it by the line's own pair names another crossing unless
/// the root is restated with it.
///
/// `on_seg[si]` is drained: a segment nobody crossed is passed through untouched, and the common
/// case copies nothing.
///
/// **A segment's two ends are two points of its line** — it is a piece of the overlay
/// ([`split_at_crossings`]) or a piece this function cut from one between points
/// [`order_recording_ties`] told apart — so this step does not ask it again; a debug build
/// asserts it on entry.
pub(super) fn split_segments_at<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    wc: usize,
    segs: &[MergedSeg],
    on_seg: &mut [Vec<NodeId>],
    aliases: &mut Aliases,
) -> Result<Vec<MergedSeg>, BoolError> {
    debug_assert!(
        segs.iter().all(|s| !aliases.one_point(s.end[0], s.end[1])),
        "a segment of no length reached the split: the overlay refuses it"
    );
    let undecided = || reject(RejectReason::WitnessNotRational);
    let mut out_segs = Vec::with_capacity(segs.len());
    for (si, sg) in segs.iter().cloned().enumerate() {
        let mut nodes = std::mem::take(&mut on_seg[si]);
        if nodes.is_empty() {
            out_segs.push(sg);
            continue;
        }
        nodes.sort_unstable();
        // Identity is the table's — two crossings the table knows as one point are one.
        nodes.dedup_by(|a, b| aliases.one_point(*a, *b));
        // **No ruler: the points are ordered by the rule, not by a parameter.** Solving every
        // crossing's `(line, s)`, putting both endpoints on that same line with `along`, and
        // sorting the parameters would stop at an end a cylinder pinned: it has no rational
        // coordinate for `along` to take. [`combinatorics::order_located`] answers the same
        // question from the pair `{wc, sg.wall}` and the points' own names, so there is no ruler to
        // lay and nothing to convert.
        //
        // **The pair is the sorted one, and that is not cosmetic.** `pierce_meet`'s canonical
        // line runs along `n_min × n_max`; asking in call order would flip every comparison on a
        // class where `wc > wall`, taking the emitted pieces and the sense with it.
        //
        // **The guard is a check on the crossings' *names*.** Every crossing on this segment must
        // be a point of `wc ∩ sg.wall`, and the name says so more cheaply than two `MeetLine`
        // comparisons. Measured **unexercised** over the suite: it is here because the sort has no
        // way to notice, not because a fixture is red.
        let pair = {
            let mut p = [wc, sg.wall];
            p.sort_unstable();
            p
        };
        let mut keyed: Vec<(combinatorics::PointOn, NodeId, combinatorics::EndPin)> = Vec::new();
        for &n in &nodes {
            if three_plane_name(n).is_some() {
                return Err(reject(RejectReason::RingNaming));
            }
            // The crossing arrives under the table's name, which may carry another
            // pair — a corner's own, or a secant's on a line two classes share on the cylinder —
            // so its pin on *this* line is derived, not assumed (`pin_for`: the plane of its pair
            // that cuts the line, else the cylinder — both planes then hold the line, the line's
            // own pair or another pair of the classes holding it), and the point is located by
            // that pin, the ends' own rule: a pierce name is a locator on a line both its planes
            // hold (`on_line`'s `names_the_line`).
            let Some(pin) = combinatorics::pin_for(jd, pair[0], pair[1], n) else {
                return Err(reject(RejectReason::RingNaming));
            };
            keyed.push((Split::of(n, pin).on(wc, sg.wall), n, pin));
        }
        // **A crossing that *is* an endpoint is one point with one name, so it is deduped rather
        // than recorded.** "One point wearing two names, a three-plane one and a pierce one" is true,
        // but only for the case it describes: a crossing at a *three-plane* end really does carry a
        // second name, and the order below ties and records it. Where the end was
        // pinned by a cylinder, its name **is** the crossing's `Pierce{planes, cyl, root}` — the
        // same vertex, arrived at twice — and shipping it twice would put a zero-length piece
        // between a point and itself.
        //
        // **"the same name" is asked of the alias table.** A tangent corner is a point
        // the cylinder crossing names `Pierce{[cap, wc], root}` and the plane road names
        // `ThreePlane([cap, t, wc])`; `Aliases::record_on_cylinder` has joined them, so the
        // crossing folds onto the end here as it would had the names been equal. The end's own
        // name and pin stay on the slot — they are the canonical ones (`merge_coincident`) and
        // the pieces emitted below are keyed by them. What the table does *not* know yet meets the
        // order below, which records it for the next round.
        //
        // This is why the ends' indices are remembered instead of read off the tail of the
        // vector: after a dedup the last two entries are no longer the two ends.
        // Measured over the suite: the dedup fires **400** times; a tie reaching the order below,
        // 0 times outside a hand-built test (`an_arc_ends_unaliased_second_name_is_recorded_by_the_round`).
        let mut ends = (0usize, 0usize);
        for k in 0..2 {
            let same = |e: &(combinatorics::PointOn, NodeId, combinatorics::EndPin)| {
                aliases.one_point(e.1, sg.end[k])
            };
            let slot = match keyed.iter().position(same) {
                Some(ix) => {
                    if keyed[ix].1 != sg.end[k] {
                        keyed[ix] = (
                            Split::of(sg.end[k], sg.end_h[k]).on(wc, sg.wall),
                            sg.end[k],
                            sg.end_h[k],
                        );
                    }
                    ix
                }
                None => {
                    keyed.push((
                        Split::of(sg.end[k], sg.end_h[k]).on(wc, sg.wall),
                        sg.end[k],
                        sg.end_h[k],
                    ));
                    keyed.len() - 1
                }
            };
            if k == 0 { ends.0 = slot } else { ends.1 = slot }
        }
        // **Nothing between them: every crossing was an end, so the segment is not cut.** It goes
        // back whole rather than being re-emitted as a single piece — which would recompute a sense
        // it already carries, and could decline where the untouched segment does not.
        if keyed.len() == 2 {
            out_segs.push(sg);
            continue;
        }
        // The comparison's **second**-argument form, once per point — the hoist `Located`'s own doc
        // measured: a first argument is built a few times, a second is stored and asked repeatedly.
        let on: Vec<combinatorics::OnLine<N>> = keyed
            .iter()
            .map(|k| combinatorics::on_line(jd, cyls, pair[0], pair[1], k.0).ok_or_else(undecided))
            .collect::<Result<_, BoolError>>()?;
        let cmp = |i: usize, j: usize| -> Option<core::cmp::Ordering> {
            let a = combinatorics::locate(jd, cyls, pair[0], pair[1], keyed[i].0)?;
            Some(combinatorics::order_located(jd, pair[0], pair[1], &a, &on[j])?.cmp(&0))
        };
        // A crossing that lands **on** an endpoint is one point wearing two names — a three-plane
        // one and a pierce one. Names the alias table knows as one point were folded above; what
        // reaches the order is a tie this round proves, recorded for the next one
        // ([`order_recording_ties`]).
        let names: Vec<NodeId> = keyed.iter().map(|k| k.1).collect();
        let order =
            order_recording_ties(jd, cyls, &names, [ends.0, ends.1], cmp, aliases, undecided)?;
        // **The sub-segments' travel sense, taken from the whole segment's own two named
        // ends — exactly, with no frame arithmetic at all.** Every sub-segment runs the way the
        // segment ran, and the pieces below are emitted in **ascending** order; so the only
        // question is whether ascending *is* the segment's direction, and the two ends answer it.
        // (The alternative — turning a meet line's `dir` into an `EdgeDir` sense — needs the
        // canonical-vs-stored turn on two classes and an `f64` dot to decide it. This needs
        // neither: `edge_dir` is still the one place a sense is made.)
        let forward = match cmp(ends.0, ends.1) {
            Some(core::cmp::Ordering::Less) => true,
            Some(core::cmp::Ordering::Greater) => false,
            // Equal is the two ends at one place, which the segment's contract excludes, and
            // `None` is a width decline.
            _ => return Err(undecided()),
        };
        let whole = combinatorics::edge_dir(
            jd,
            cyls,
            wc,
            sg.wall,
            (sg.end[0], sg.end_h[0]),
            (sg.end[1], sg.end_h[1]),
        )?
        .sense()
        .ok_or_else(undecided)?;
        let sense = if forward { whole } else { -whole };
        for w in order.windows(2) {
            let (a, b) = (&keyed[w[0]], &keyed[w[1]]);
            out_segs.push(MergedSeg {
                wall: sg.wall,
                end: [a.1, b.1],
                end_h: [a.2, b.2],
                merged: sg.merged.clone(),
                sense: Some(sense),
            });
        }
    }
    Ok(out_segs)
}

/// **Where a segment crosses a circle**, exactly — the points a `Vertex::Pierce` names.
///
/// The segment rides `wc ∩ sg.wall` and the circle is `cylinder ∩ wc`, so a crossing is
/// `plane ∩ plane ∩ cylinder` — the very shape [`nacre_exact::quad::plane_plane_cylinder`]
/// answers and
/// [`nacre_topo::Vertex::Pierce`] names. Solving along the segment instead would be shorter and
/// would yield a point with **no name**, which the next stage (splitting the circle into arcs)
/// would have to re-derive.
///
/// **It asks the judge's one door for how a plane pair's line meets a cylinder** ([`Judge::line_meet`]),
/// and only where both planes have a world statement: the arc split orders its points about the
/// circle exactly and the emitter reads the class's world statement, so a crossing the interval
/// road names has nowhere to go. On that road the door's answer is the exact meet's.
///
/// **Only a crossing pair, a tangency or a miss of [`nacre_judge::cylinder::LineMeet`]'s shapes can
/// arrive here (or an overflow), and that is provable.** A class carries a cylinder's closed trace
/// only when it meets the axis — ⊥ to it (a circle, [`class_carries_circle`]) or oblique
/// (a section, [`crate::planes::CylRecord::Sections`]) — so `n·m ≠ 0`, no line on `wc` is ∥ to the
/// axis, and the other shapes cannot occur:
/// - `CoincidentPlanes`/`ParallelPlanes` — the segment lies on that line, so the line exists;
/// - `OnRuling` — a line on the cylinder and on `wc` would have to lie inside `cylinder ∩ wc`,
///   which is a circle or an ellipse, and neither contains a line;
/// - `AxisParallelMiss` — a line on `wc` is not ∥ to the axis.
///
/// The last two are the gate's promise that a class along the axis carries no closed trace; if it
/// breaks, the answer would be a silent «no crossing», so it is refused by that promise's name
/// (`ObliqueCircleClass`) where a debug build stops. The quadratic cannot degenerate either: its
/// leading coefficient is the squared off-axis part of `d`, positive because `d` is not ∥ `m`.
///
/// `Ok(None)` is a plane with no narrow world statement, or overflow (the caller refuses by width).
///
/// **It returns the crossings' *names*, and the coordinate is derived from the name** (see
/// [`combinatorics::pierce_point`]). The pair is solved in this function's own call order —
/// `(wc, sg.wall)` — and `NodeId::pierce` puts it in canonical order, restating the root with it.
/// Solving in ascending order instead would make the correspondence true by construction and leave
/// the canonicalization unexercised, which is where a wrong rule hides; the arc split, walking
/// segments in DCEL order, does not have that luxury either.
/// **It names where the *line* crosses, and the caller says which of those are on the
/// segment.** Both roots come back: dropping the ones outside takes a fence through each
/// endpoint, and a fence is a *plane*, which an end a cylinder pins does not have. Extent is an
/// ordering question, so it belongs with the rule that answers ordering for both kinds of end
/// ([`combinatorics::closed_contains`]).
fn circle_crossings<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    wc: usize,
    circ: &MergedCircle,
    def: &nacre_exact::Cylinder<N>,
    sg: &MergedSeg,
) -> Result<Option<Vec<combinatorics::NodeId>>, BoolError> {
    use crate::combinatorics::QuadRoot;
    use nacre_judge::cylinder::LineMeet;
    if jd.world_rat(wc).is_none() || jd.world_rat(sg.wall).is_none() {
        return Ok(None);
    }
    let roots = match jd.line_meet(wc, sg.wall, def, false) {
        LineMeet::Pair(_) => vec![QuadRoot::Lo, QuadRoot::Hi],
        // `Double`, not `Lo`: the two roots coincide, so a re-sort must leave the name alone.
        LineMeet::Tangent(..) => vec![QuadRoot::Double],
        // **Reachable, and the honest answer.** The caller's `segment_meets_cylinder` filter (a
        // segment that meets the solid cylinder has a line that meets its surface) needs both
        // endpoints' coordinates, so it is skipped where one end is a pierce point, and there the
        // line genuinely can miss. "No crossings" is what a miss means.
        // Measured: **6** times over the suite.
        LineMeet::Miss => return Ok(Some(Vec::new())),
        LineMeet::Wide | LineMeet::Overflow => return Ok(None),
        shape @ (LineMeet::OnRuling(_) | LineMeet::AxisParallelMiss) => {
            debug_assert!(
                false,
                "a closed trace's class meets the axis, so its meet with any wall is not ∥ to the \
                 axis and can only miss, touch or cross the cylinder — got {shape:?}"
            );
            return Err(reject(RejectReason::ObliqueCircleClass));
        }
        other => unreachable!(
            "a segment lies on the line of its two planes, and both are named — got {other:?}"
        ),
    };
    Ok(Some(
        roots
            .into_iter()
            .map(|root| combinatorics::NodeId::pierce(wc, sg.wall, circ.cyl, root))
            .collect(),
    ))
}
/// **Where a segment crosses a cylinder's rulings on a ∥ class** — the straight sibling of
/// [`circle_crossings`], same machinery ([`nacre_exact::quad::plane_plane_cylinder`],
/// the same fences, the same names), different reachable arms: on a class **parallel** to the axis
/// the class can be tangent to the lateral — its one ruling is crossed at root `Double` — or the
/// segment's line can lie on it: a segment at an angle no lateral face holds crosses nothing, and
/// one a face holds the ruling split refuses by name rather than reasoning it unreachable.
///
/// Returns each crossing with the meet it was solved as ([`combinatorics::PiercePoint`] — exact, or
/// an interval box where a class has no world statement; the side and extent tests below read it
/// without re-solving). `None` where the exact road cannot say: the wall has no narrow world
/// statement, a `Wide` name, an overflow, or a ruling whose angle has no rational spelling.
fn lateral_crossings<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    wc: usize,
    cyl: usize,
    cy: &crate::planes::WorkingCyl<N>,
    sg: &MergedSeg,
    on_a_shared_line: bool,
    pieces: impl FnOnce() -> Vec<crate::planes::Footprint<N>>,
) -> Result<Option<Vec<LateralCrossing<N>>>, BoolError> {
    use crate::combinatorics::QuadRoot;
    use nacre_judge::cylinder::LineMeet;
    let def = &cy.def;
    if jd.world_rat(sg.wall).is_none() {
        return Ok(None);
    }
    // A class with no world statement here sections the cylinder — it carries rulings, so the gate
    // found it along the axis — which is what `line_along_axis` reads of it. Along the axis the line
    // crosses no ruling: it misses the surface, or lies on it, which no record states here.
    debug_assert!(
        jd.planes[wc].world.is_ok() || cy.sections_along(wc),
        "a class with no world statement carrying rulings sections the cylinder along its axis"
    );
    let along_axis = combinatorics::line_along_axis(jd, cy, wc, sg.wall);
    let undecided = || reject(RejectReason::CylinderGateUndecided);
    let crossing = |root: QuadRoot, at: combinatorics::PiercePoint<N>| {
        (combinatorics::NodeId::pierce(wc, sg.wall, cyl, root), at)
    };
    // A point of the segment the interval road can box: a three-plane end.
    let end_point = sg.end.iter().find_map(|&e| match e.kind() {
        NodeKind::ThreePlane(t) => Some(nacre_judge::cylinder::AxisLine::Through(
            nacre_judge::cylinder::CylPoint::Three(t),
        )),
        NodeKind::Pierce { .. } | NodeKind::PairPoint(_) => None,
    });
    match jd.line_meet(wc, sg.wall, def, along_axis) {
        LineMeet::Pair(roots) => {
            let mut out = Vec::with_capacity(2);
            for root in [QuadRoot::Lo, QuadRoot::Hi] {
                let at = roots.point(jd, cyl, def, root).ok_or_else(undecided)?;
                out.push(crossing(root, at));
            }
            Ok(Some(out))
        }
        // A **tangent** class touches the cylinder along one ruling: the segment's line meets it in
        // one point, root `Double` — the crossing the seated face's own tangent piece (`side == 0`)
        // is cut at, named as the scan names it.
        LineMeet::Tangent(line, s) => Ok(Some(vec![crossing(
            QuadRoot::Double,
            combinatorics::PiercePoint::Exact(line, nacre_exact::quad::QuadVal::plain(s)),
        )])),
        LineMeet::Miss | LineMeet::AxisParallelMiss => Ok(Some(Vec::new())),
        // The segment's line lies on the cylinder: a line the gate recorded
        // ([`crate::planes::SharedRuling`]) crosses no ruling — it *is* one, and the fold in
        // [`split_rulings`] states it there.
        LineMeet::OnRuling(_) if on_a_shared_line => Ok(Some(Vec::new())),
        LineMeet::OnRuling(line) => {
            match crate::planes::line_off_faces(jd, def, Some(&line), end_point, &pieces()) {
                Some(true) => Ok(Some(Vec::new())),
                // On a face: the ruling split does not arrange the shape yet — nor where the planes
                // degenerate.
                Some(false) => Err(reject(RejectReason::RulingBoundNotYet)),
                None => Ok(None),
            }
        }
        LineMeet::CoincidentPlanes | LineMeet::ParallelPlanes => {
            Err(reject(RejectReason::RulingBoundNotYet))
        }
        // Along the axis, the interval road cannot tell a line on the surface from one beside it;
        // either way it crosses no ruling. A line the gate recorded is a ruling (the fold states
        // it there); any other touches a face only if it lies at an angle one holds — the
        // question [`crate::planes::line_off_faces`] answers from a point of the segment.
        LineMeet::Undecided
            if along_axis
                && (on_a_shared_line
                    || crate::planes::line_off_faces(jd, def, None, end_point, &pieces())
                        == Some(true)) =>
        {
            Ok(Some(Vec::new()))
        }
        LineMeet::Undecided => Err(undecided()),
        LineMeet::Wide | LineMeet::Overflow => Ok(None),
    }
}

/// One crossing [`lateral_crossings`] found: its Pierce name, and the meet it was solved as (the
/// side and extent tests read it without re-solving).
type LateralCrossing<N = nacre_exact::Rat> = (combinatorics::NodeId, combinatorics::PiercePoint<N>);

/// **A point's coordinate along a cylinder's axis** (`m · x`), for a name with a plane — the one
/// reader the ruling split and the fold both order by. Exact where the point states it: three
/// planes with exact coordinates, a plane of the name across the axis, a pierce point's exact meet
/// (`a + b√c`); else the point itself, whose interval box the judge reads ([`Judge::axis_order`]).
/// **Exact comes first** because an interval cannot prove two coordinates equal — two ends on one
/// cap must compare as `Equal`, which only a stated value can say.
#[derive(Clone)]
enum AxisCoord<N: Num = nacre_exact::Rat> {
    Exact(nacre_exact::quad::QuadVal<N>),
    /// A point of two cylinders' curve.
    Stated(nacre_exact::NumDef),
    Pierce(Box<combinatorics::PiercePoint<N>>),
    Three([usize; 3]),
}

impl<N: WorldNum> AxisCoord<N> {
    /// The coordinate of point `n` along cylinder `cyl`'s axis. A pierce point is solved on its own
    /// name's cylinder, which need not be `cyl` (a segment's end where another cylinder cut it).
    fn of(
        jd: &Judge<'_, WorkingPlane<N>>,
        cyls: &[crate::planes::WorkingCyl<N>],
        cyl: usize,
        n: combinatorics::NodeId,
    ) -> Option<Self> {
        let def = &cyls[cyl].def;
        match n.kind() {
            NodeKind::ThreePlane(t) => {
                if let Some(p) = combinatorics::node_coords_rat(jd, n) {
                    return Some(Self::Exact(nacre_exact::quad::QuadVal::plain(
                        nacre_exact::dot(&p, &def.dir())?,
                    )));
                }
                Some(Self::across_axis(jd, def, &t)?.unwrap_or(Self::Three(t)))
            }
            NodeKind::PairPoint(_) => {
                let at = combinatorics::pair_point_at(jd, n)?;
                let m = def.dir().map(|x| x.stated());
                Some(Self::Stated(nacre_exact::NumDef::dot(&m, at)))
            }
            NodeKind::Pierce { cyl: own, .. } => Self::of_meet(
                jd,
                def,
                n,
                &combinatorics::pierce_meet(jd, own, &cyls[own].def, n)?,
            ),
        }
    }

    /// The coordinate of pierce point `n` already solved as `meet`.
    fn of_meet(
        jd: &Judge<'_, WorkingPlane<N>>,
        def: &nacre_exact::Cylinder<N>,
        n: combinatorics::NodeId,
        meet: &combinatorics::PiercePoint<N>,
    ) -> Option<Self> {
        if meet.exact().is_some() {
            return Some(Self::Exact(meet.stated_axis(def)?));
        }
        let (planes, _, _) = combinatorics::pierce_name(n)?;
        Some(
            Self::across_axis(jd, def, &planes)?
                .unwrap_or_else(|| Self::Pierce(Box::new(meet.clone()))),
        )
    }

    /// A plane of the name across the axis holds every point of it at one axis coordinate,
    /// `m·o + t·|m|²` with `t` where the axis meets it — stated exactly, so two points on one cap
    /// compare as equal. `Some(None)` where no plane of the name is across the axis; `None` on
    /// overflow.
    fn across_axis(
        jd: &Judge<'_, WorkingPlane<N>>,
        def: &nacre_exact::Cylinder<N>,
        planes: &[usize],
    ) -> Option<Option<Self>> {
        let m = def.dir();
        let Some(w) =
            crate::planes::across_axis_plane(planes.iter().filter_map(|&c| jd.world_rat(c)), def)
        else {
            return Some(None);
        };
        let t = crate::planes::axis_param_of_plane(&w, def)?;
        Some(Some(Self::Exact(nacre_exact::quad::QuadVal::plain(
            nacre_exact::dot(&def.origin(), &m)?
                .checked_add(&t.checked_mul(&nacre_exact::dot(&m, &m)?)?)?,
        ))))
    }

    /// The coordinate as a stated number; `None` for a point only its box describes.
    fn stated(&self) -> Option<nacre_exact::NumDef> {
        match self {
            Self::Exact(q) => Some(q.into()),
            Self::Stated(x) => Some(x.clone()),
            Self::Pierce(_) | Self::Three(_) => None,
        }
    }

    fn value(&self) -> nacre_judge::cylinder::AxisValue<'_, N> {
        use nacre_judge::cylinder::{AxisValue, CylPoint};
        match self {
            Self::Exact(q) => AxisValue::Stated(q),
            Self::Pierce(p) => AxisValue::Point(CylPoint::Pierce(p)),
            Self::Three(t) => AxisValue::Point(CylPoint::Three(*t)),
            Self::Stated(_) => unreachable!("compared as a stated number"),
        }
    }

    fn cmp(
        &self,
        other: &Self,
        jd: &Judge<'_, WorkingPlane<N>>,
        def: &nacre_exact::Cylinder<N>,
    ) -> Option<core::cmp::Ordering> {
        if matches!(self, Self::Stated(_)) || matches!(other, Self::Stated(_)) {
            return Some(self.stated()?.cmp_value(&other.stated()?));
        }
        jd.axis_order(def, self.value(), other.value())
    }
}

/// `split_rulings`' product — `None` when nothing crossed.
type SplitRulings = Option<(Vec<MergedSeg>, Vec<MergedRuling>)>;

/// **Cut every ruling a segment crosses into pieces, and the segments with it** — the straight
/// twin of [`split_circles`](fn@split_circles), run after it, over every segment, knives included.
/// The ends of the segments lying *along* a ruling, which meet it at no crossing, have cut it
/// already ([`cut_lines_at_their_vertices`], pass A); a knife among those then goes to the fold like
/// every segment on a recorded line ([`fold_onto_rulings`]).
///
/// **It cuts rulings against segments and at the points of two cylinders' curves, and against no
/// arc** — as its twin cuts circles. One class can carry both kinds, and an edge of either is some
/// face's boundary: where two of different cylinders meet, two lateral faces share a point of the
/// class's plane, and the class holds every such point in its table
/// ([`crate::planes::WorkingPlane::pair_points`]), where both kinds are cut. That covers circle×circle
/// and ruling×ruling as well as this pair, and [`split_class_edges`] carries a shipped backstop over
/// the pair that has an exact predicate.
///
/// The ordering vocabulary is the established one: along a segment,
/// [`nacre_exact::QuadVal::cmp_value`] on the canonical meet line; along a ruling, the same
/// comparator on the **axis coordinate** (`m · x`, evaluated exactly from each node's re-solved
/// name).
#[allow(clippy::too_many_arguments)]
pub(super) fn split_rulings<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    wc: usize,
    segs: &[MergedSeg],
    rulings: &[MergedRuling],
    aliases: &mut Aliases,
) -> Result<SplitRulings, BoolError> {
    // A class with no world statement (it sections the cylinder) refuses by the gate's name.
    let undecided = || reject(combinatorics::undecided_reason(cyls, &[wc]));
    if rulings.is_empty() {
        return Ok(None);
    }
    // **Every node of a ruling piece is a pierce name of the piece's own cylinder**, as the chart
    // reads it (`cyl_chart::ruling_side_of`) — asked of the pieces the cut at the line's vertices
    // made and below of the nodes this split cuts at. An early round's name for a point can be one
    // the settled table reads otherwise; the refusal stands because a round's refusal is read only
    // where the table stopped growing (`fixed_point`). A node named on another cylinder is a point
    // of both: a corner of one solid can stand on both surfaces where their faces do not meet, and
    // the table keeps one of its names.
    let pierce_of = |n: NodeId, cyl: usize| match combinatorics::pierce_name(n) {
        None if matches!(n.kind(), NodeKind::PairPoint(p) if jd.point_on(p, cyl)) => Ok(()),
        Some((_, c, _)) if c == cyl => Ok(()),
        Some(_) => Err(reject(RejectReason::CylinderPairContact)),
        None => Err(reject(RejectReason::CylinderStagesDisagree)),
    };
    for r in rulings {
        pierce_of(r.end[0], r.cyl)?;
        pierce_of(r.end[1], r.cyl)?;
    }
    // Each ruling's end coordinates, re-solved from the names once.
    let ruling_ends = ruling_ends(jd, cyls, rulings, &undecided)?;
    // Distinct cylinders carrying rulings here, each solved once per segment.
    let mut cyl_list: Vec<usize> = Vec::new();
    for r in rulings {
        if !cyl_list.contains(&r.cyl) {
            cyl_list.push(r.cyl);
        }
    }
    // The lines on this class that lie on a cylinder — every one a ruling station of this class's
    // own arrangement, which the gate asserts where it writes the record
    // ([`crate::planes::WorkingCyl::holds_ruling`]: the class cuts the lateral, sections it, or
    // touches it along that line) — each the other class, the cylinder and which of this class's
    // rulings, the pair read off the gate's record, never decided here, and the side asked of the
    // line once (`combinatorics::shared_lines_of`, the reading the straight-angle cleaning's table
    // is made of too): it is the identity a ruling piece carries (`MergedRuling::side`).
    let shared_here = combinatorics::shared_lines_of(jd, cyls, wc).ok_or_else(undecided)?;
    let mut on_ruling: Vec<Vec<NodeId>> = vec![Vec::new(); rulings.len()];
    let (mut on_seg, cuts) = collect(
        jd,
        cyls,
        wc,
        segs,
        aliases,
        &cyl_list,
        |_si, sg, cyl| {
            // A knife whose line lies on the cylinder runs along a ruling and crosses none, as a
            // recorded shared line does: what a knife says to a curve is where it crosses it, and
            // its ends were cut in pass A.
            let knife = is_knife(&sg.merged)?;
            let shared = knife
                || combinatorics::line_along(&shared_here, sg.wall)
                    .or_reject()?
                    .is_some_and(|l| l.cyl == cyl);
            let pieces = || crate::planes::lateral_pieces(faces, plane_ix, cyl);
            let Some(xs) = lateral_crossings(jd, wc, cyl, &cyls[cyl], sg, shared, pieces)? else {
                return Err(reject(combinatorics::undecided_reason(cyls, &[wc])));
            };
            Ok(xs.into_iter().map(|(n, meet)| (n, Some(meet))).collect())
        },
        // Which of `wc`'s rulings the crossing is on, `0` being `wc`'s tangent one — asked of the
        // point ([`ruling_side_signed`]), not read off the crossing's own root (`Double`, i.e. the
        // *line* `wc ∩ wall` touches the cylinder), which is the same statement only while `wc` is
        // the wall that touches: a line tangent to the cylinder can cross a `wc` that cuts it, and
        // then the root's `0` matches no ruling of `wc` at all. Then which piece of that ruling
        // (several faces of one solid can put several pieces on one side), by the closed extent of
        // the axis coordinate; beyond every piece, or no piece on that side, is off.
        |al, cyl, n, meet| {
            let def = &cyls[cyl].def;
            let undecided = || Landing::Fails(reject(combinatorics::undecided_reason(cyls, &[wc])));
            let meet = meet.expect("a ruling crossing carries the meet it was solved as");
            let Some(side) = meet.ruling_side(jd, wc, def) else {
                return undecided();
            };
            let Some(c) = AxisCoord::of_meet(jd, def, n, meet) else {
                return undecided();
            };
            let Some(places) = place_on_rulings(jd, def, &c, cyl, side, rulings, &ruling_ends)
            else {
                return undecided();
            };
            let (mut cut, mut landed, mut ties) = (None, false, Vec::new());
            for (ri, place) in places {
                match place {
                    // Strictly inside: the ruling splits here, and the segment with it. Pieces on
                    // one side do not overlap, so at most one holds the point inside.
                    OnPiece::Inside => {
                        debug_assert!(cut.is_none(), "two ruling pieces on one side overlap");
                        cut = Some(ri);
                        landed = true;
                    }
                    // On an end: the T-junction. One point — the axis coordinates are exact where
                    // they meet — so a crossing named otherwise than the ruling's end is that end
                    // under a second name, recorded for the next round.
                    OnPiece::End(e) => {
                        if !al.one_point(rulings[ri].end[e], n) {
                            ties.push((rulings[ri].end[e], n));
                        }
                        landed = true;
                    }
                }
            }
            if landed {
                Landing::On {
                    cut,
                    node: al.canon_point(n),
                    ties,
                }
            } else {
                Landing::Off
            }
        },
    )?;
    for (ri, n) in cuts {
        on_ruling[ri].push(n);
    }
    // The points of two cylinders' curves on this class are vertices of both cylinders' traces.
    for &p in &jd.planes[wc].pair_points {
        let n = NodeId::pair_point(p);
        for cyl in cyl_list.iter().copied().filter(|&c| jd.point_on(p, c)) {
            let def = &cyls[cyl].def;
            let side = combinatorics::node_ruling_side(jd, def, wc, n).ok_or_else(undecided)?;
            let c = AxisCoord::of(jd, cyls, cyl, n).ok_or_else(undecided)?;
            let places = place_on_rulings(jd, def, &c, cyl, side, rulings, &ruling_ends)
                .ok_or_else(undecided)?;
            for (ri, place) in places {
                match place {
                    OnPiece::Inside => on_ruling[ri].push(n),
                    // A lateral face may end there; an end under another name is that point, recorded
                    // for the next round.
                    OnPiece::End(e) if aliases.one_point(rulings[ri].end[e], n) => {}
                    OnPiece::End(e) => aliases
                        .record_same_point(jd, cyls, rulings[ri].end[e], n)
                        .or_reject()?,
                }
            }
        }
    }
    let mut folds = false;
    for sg in segs {
        folds |= combinatorics::line_along(&shared_here, sg.wall)
            .or_reject()?
            .is_some();
    }
    if on_ruling.iter().all(|v| v.is_empty()) && on_seg.iter().all(|v| v.is_empty()) && !folds {
        return Ok(None);
    }
    // ---- segments → sub-segments, the arc split's own idiom ----
    let out_segs = split_segments_at(jd, cyls, wc, segs, &mut on_seg, aliases)?;
    // ---- rulings → pieces, in axis order ----
    for (ri, nodes) in on_ruling.iter().enumerate() {
        for &n in nodes {
            pierce_of(n, rulings[ri].cyl)?;
        }
    }
    let mut out_rulings = cut_rulings(
        jd,
        cyls,
        rulings,
        |ri| ruling_ends[ri].clone(),
        on_ruling,
        &undecided,
        aliases,
    )?;
    let out_segs = if folds {
        fold_onto_rulings(jd, cyls, out_segs, &mut out_rulings, &shared_here, aliases)?
    } else {
        out_segs
    };
    Ok(Some((out_segs, out_rulings)))
}

/// **Every line of class `wc` is cut at every vertex on it.** A line `(cyl, side)` has for vertices
/// the ends of its statements — its ruling pieces, and the segments along it where the gate
/// recorded it ([`combinatorics::line_along`]), knives included: a knife's ends are where the other
/// solid's faces meet the line, and the other classes through the line put them in their rings —
/// the points a lateral face's boundary meets it at (`touches`, [`Trace::tangent_points`]), and the
/// points of two cylinders' curve on it ([`crate::planes::WorkingPlane::pair_lines`]).
///
/// Each vertex is placed on the ruling pieces of its line; a ruling piece's end, a touch and a point
/// of the curve are placed on its segments too. Strictly inside a statement it cuts it there; on an end the two
/// names are one point (the axis coordinates are exact where they meet), recorded for the next
/// round ([`Aliases::record_same_point`]). **A segment's end is not placed on another segment**:
/// two segments on one wall are the overlay's ([`split_at_crossings`]), and two walls are one line
/// to it only where the alias table has learnt the pencil — at the seed, for a line the gate records
/// and a named class cuts ([`Aliases::record_shared_ruling`]), or where a round's record of a
/// point's planes holds it ([`Aliases::record`]).
/// A knife is cut like any segment and reaches [`split_class_edges`] as one, unless it folds onto
/// a ruling piece of the same two ends ([`fold_onto_rulings`]).
///
/// Which statements a vertex is asked of is settled on the names as they came in, so what this step
/// asks does not hang on the order its ties are recorded in; a coordinate is asked only of a point
/// placed on a statement it does not end, and of a statement something is placed on. The cuts read
/// the table after every tie is in. A class whose records cannot be read (`shared` is `None`) has
/// no segment on a line here — the ruling split refuses it by name.
#[allow(clippy::too_many_arguments)]
pub(super) fn cut_lines_at_their_vertices<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    wc: usize,
    segs: Vec<MergedSeg>,
    rulings: Vec<MergedRuling>,
    touches: &[(usize, NodeId)],
    shared: Option<&[combinatorics::SharedLine]>,
    aliases: &mut Aliases,
) -> Result<(Vec<MergedSeg>, Vec<MergedRuling>), BoolError> {
    /// One point of a line, and whether it is placed on the line's segments.
    struct Vertex {
        node: NodeId,
        line: (usize, i8),
        on_segs: bool,
    }
    /// A statement of a line a vertex is placed on.
    enum Statement {
        Ruling(usize),
        Seg(usize),
    }
    fn asked<T>(
        slot: &mut Option<T>,
        ask: impl FnOnce() -> Result<T, BoolError>,
    ) -> Result<&T, BoolError> {
        if slot.is_none() {
            *slot = Some(ask()?);
        }
        Ok(slot.as_ref().expect("filled above"))
    }
    let undecided = || reject(combinatorics::undecided_reason(cyls, &[wc]));
    let seg_line: Vec<Option<(usize, i8)>> = match shared {
        Some(lines) => segs
            .iter()
            .map(|sg| {
                Ok(combinatorics::line_along(lines, sg.wall)
                    .or_reject()?
                    .map(|l| (l.cyl, l.side)))
            })
            .collect::<Result<_, BoolError>>()?,
        None => vec![None; segs.len()],
    };
    let ruled = |line: (usize, i8)| rulings.iter().any(|r| (r.cyl, r.side) == line);
    let mut vertices: Vec<Vertex> = Vec::new();
    let mut add = |node: NodeId, line: (usize, i8), on_segs: bool, table: &Aliases| match vertices
        .iter_mut()
        .find(|v| v.line == line && table.one_point(v.node, node))
    {
        Some(v) => v.on_segs |= on_segs,
        None => vertices.push(Vertex {
            node,
            line,
            on_segs,
        }),
    };
    for r in &rulings {
        for &n in &r.end {
            add(n, (r.cyl, r.side), true, aliases);
        }
    }
    for (sg, line) in segs.iter().zip(&seg_line) {
        if let Some(line) = line.filter(|&l| ruled(l)) {
            for &n in &sg.end {
                add(n, line, false, aliases);
            }
        }
    }
    for &(cyl, n) in touches {
        let line = (cyl, 0);
        if ruled(line) || seg_line.contains(&Some(line)) {
            add(n, line, true, aliases);
        }
    }
    // A point of two cylinders' curve on the line is a vertex of its rulings ([`split_rulings`]), and
    // of the segments along them: the line's other class holds it too.
    for t in &jd.planes[wc].pair_lines {
        let (other, n) = (t.other, NodeId::pair_point(t.point));
        let on = shared.map(|lines| combinatorics::line_along(lines, other));
        if let Some(l) = on.transpose().or_reject()?.flatten() {
            let line = (l.cyl, l.side);
            if ruled(line) || seg_line.contains(&Some(line)) {
                add(n, line, true, aliases);
            }
        }
    }
    let ends_it =
        |n: NodeId, end: [NodeId; 2]| aliases.one_point(n, end[0]) || aliases.one_point(n, end[1]);
    let mut visits: Vec<(usize, Statement)> = Vec::new();
    for (vi, v) in vertices.iter().enumerate() {
        for (ri, r) in rulings.iter().enumerate() {
            if (r.cyl, r.side) == v.line && !ends_it(v.node, r.end) {
                visits.push((vi, Statement::Ruling(ri)));
            }
        }
        if v.on_segs {
            for (si, sg) in segs.iter().enumerate() {
                if seg_line[si] == Some(v.line) && !ends_it(v.node, sg.end) {
                    visits.push((vi, Statement::Seg(si)));
                }
            }
        }
    }
    let mut at: Vec<Option<AxisCoord<N>>> = vec![None; vertices.len()];
    let mut ruling_extent: Vec<Option<[AxisCoord<N>; 2]>> = vec![None; rulings.len()];
    type Reach<N> = ([AxisCoord<N>; 2], [NodeId; 2]);
    let mut seg_extent: Vec<Option<Reach<N>>> = vec![None; segs.len()];
    let mut on_ruling: Vec<Vec<NodeId>> = vec![Vec::new(); rulings.len()];
    let mut on_seg: Vec<Vec<NodeId>> = vec![Vec::new(); segs.len()];
    for (vi, statement) in visits {
        let Vertex {
            node,
            line: (cyl, _),
            ..
        } = vertices[vi];
        let def = &cyls[cyl].def;
        let coord = |n| AxisCoord::of(jd, cyls, cyl, n).ok_or_else(undecided);
        let c = asked(&mut at[vi], || coord(node))?;
        let (extent, end, cuts) = match statement {
            Statement::Ruling(ri) => {
                let r = &rulings[ri];
                // A ruling piece's ends ascend its axis.
                let extent = asked(&mut ruling_extent[ri], || {
                    Ok([coord(r.end[0])?, coord(r.end[1])?])
                })?;
                (extent, r.end, &mut on_ruling[ri])
            }
            Statement::Seg(si) => {
                let sg = &segs[si];
                let (extent, end) = asked(&mut seg_extent[si], || {
                    let (a, b) = (coord(sg.end[0])?, coord(sg.end[1])?);
                    Ok(match a.cmp(&b, jd, def).ok_or_else(undecided)? {
                        core::cmp::Ordering::Greater => ([b, a], [sg.end[1], sg.end[0]]),
                        _ => ([a, b], sg.end),
                    })
                })?;
                (extent, *end, &mut on_seg[si])
            }
        };
        match on_extent(jd, def, c, extent).ok_or_else(undecided)? {
            Some(OnPiece::Inside) => cuts.push(node),
            Some(OnPiece::End(e)) if !aliases.one_point(node, end[e]) => {
                aliases
                    .record_same_point(jd, cyls, node, end[e])
                    .or_reject()?;
            }
            _ => {}
        }
    }
    let segs = if on_seg.iter().all(Vec::is_empty) {
        segs
    } else {
        for n in on_seg.iter_mut().flatten() {
            *n = aliases.canon_point(*n);
        }
        split_segments_at(jd, cyls, wc, &segs, &mut on_seg, aliases)?
    };
    let rulings = if on_ruling.iter().all(Vec::is_empty) {
        rulings
    } else {
        for n in on_ruling.iter_mut().flatten() {
            *n = aliases.canon_point(*n);
        }
        let ends = |ri: usize| {
            ruling_extent[ri]
                .clone()
                .expect("a piece with a point inside was asked its extent")
        };
        cut_rulings(jd, cyls, &rulings, ends, on_ruling, &undecided, aliases)?
    };
    Ok((segs, rulings))
}

/// Where a point lies on one piece of its line it touches — a ruling piece, or a segment along the
/// line ([`on_extent`]).
enum OnPiece {
    /// Strictly between the piece's ends.
    Inside,
    /// On end `e` of the piece (`end[e]`).
    End(usize),
}

/// **Where a point at axis coordinate `c` lands on class's ruling pieces of cylinder `cyl`, side
/// `side`** — every piece it touches ([`on_extent`]); beyond every piece is the empty list. The
/// crossings' placement (`split_rulings`). `None` is a comparison that could not answer.
fn place_on_rulings<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    c: &AxisCoord<N>,
    cyl: usize,
    side: i8,
    rulings: &[MergedRuling],
    ends: &[[AxisCoord<N>; 2]],
) -> Option<Vec<(usize, OnPiece)>> {
    let mut out = Vec::new();
    for (ri, r) in rulings.iter().enumerate() {
        if r.cyl != cyl || r.side != side {
            continue;
        }
        if let Some(place) = on_extent(jd, def, c, &ends[ri])? {
            out.push((ri, place));
        }
    }
    Some(out)
}

/// **Where axis coordinate `c` lies on the closed extent `[lo, hi]`** (ascending) of one piece of a
/// line — `Some(None)` off it (beyond a piece the surface continues, the face does not), `None` a
/// comparison that could not answer. The coordinates alone, never the names: a point on an end is
/// that end by this comparison. The upper end is asked only of a point past the lower.
fn on_extent<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    c: &AxisCoord<N>,
    [lo, hi]: &[AxisCoord<N>; 2],
) -> Option<Option<OnPiece>> {
    use core::cmp::Ordering::{Equal, Greater, Less};
    Some(match c.cmp(lo, jd, def)? {
        Less => None,
        Equal => Some(OnPiece::End(0)),
        Greater => match c.cmp(hi, jd, def)? {
            Less => Some(OnPiece::Inside),
            Equal => Some(OnPiece::End(1)),
            Greater => None,
        },
    })
}

/// Each ruling piece's two end coordinates along its axis, re-solved from the names.
fn ruling_ends<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    rulings: &[MergedRuling],
    undecided: &impl Fn() -> BoolError,
) -> Result<Vec<[AxisCoord<N>; 2]>, BoolError> {
    rulings
        .iter()
        .map(|r| {
            let coord = |n| AxisCoord::of(jd, cyls, r.cyl, n);
            match (coord(r.end[0]), coord(r.end[1])) {
                (Some(a), Some(b)) => Ok([a, b]),
                _ => Err(undecided()),
            }
        })
        .collect()
}

/// **A line is cut at every vertex on it** — each ruling piece at the nodes in `cuts[i]` (strictly
/// inside it), into pieces in axis order. The one cut both ruling steps make, at the vertices each
/// knows: the vertices of the line ([`cut_lines_at_their_vertices`]) and where a segment crosses it
/// (`split_rulings`, knives included). Both run inside the alias rounds, so a tie is recorded.
/// OCCT's extra paves: an edge is split at every vertex any interference puts on it.
fn cut_rulings<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    rulings: &[MergedRuling],
    ends: impl Fn(usize) -> [AxisCoord<N>; 2],
    mut cuts: Vec<Vec<NodeId>>,
    undecided: &impl Fn() -> BoolError,
    aliases: &mut Aliases,
) -> Result<Vec<MergedRuling>, BoolError> {
    let mut out = Vec::with_capacity(rulings.len());
    for (ri, r) in rulings.iter().cloned().enumerate() {
        let mut nodes = std::mem::take(&mut cuts[ri]);
        if nodes.is_empty() {
            out.push(r);
            continue;
        }
        nodes.sort_unstable();
        nodes.dedup();
        let mut keyed: Vec<(AxisCoord<N>, combinatorics::NodeId)> = Vec::new();
        for &n in &nodes {
            keyed.push((AxisCoord::of(jd, cyls, r.cyl, n).ok_or_else(undecided)?, n));
        }
        let [lo, hi] = ends(ri);
        keyed.push((lo, r.end[0]));
        keyed.push((hi, r.end[1]));
        let cmp = |i: usize, j: usize| keyed[i].0.cmp(&keyed[j].0, jd, &cyls[r.cyl].def);
        // Two names at one axis coordinate are one point — the coordinates are exact where they
        // tie — recorded for the next round and cut once; the piece's two ends at one coordinate
        // are a piece of no length ([`order_recording_ties`]).
        let names: Vec<NodeId> = keyed.iter().map(|k| k.1).collect();
        let n = names.len();
        let order =
            order_recording_ties(jd, cyls, &names, [n - 2, n - 1], cmp, aliases, undecided)?;
        // Ascending axis coordinate **is** the stored convention (`end[0] → end[1]` ascends
        // `+m`), so each window is already a well-formed piece.
        for pair in order.windows(2) {
            out.push(MergedRuling {
                cyl: r.cyl,
                side: r.side,
                end: [keyed[pair[0]].1, keyed[pair[1]].1],
                merged: r.merged.clone(),
                #[cfg(test)]
                orient: r.orient,
            });
        }
    }
    Ok(out)
}

/// **A segment on a line the gate recorded is that ruling's edge** — so it is stated once, in
/// the ruling vocabulary: its `(solid, kind)` contributions join the ruling piece with the same
/// two ends, and the segment goes. The chart's vertical lines come from rulings alone, and the
/// lateral continues across such a line (the prism's corner is the *other* solid's edge), so the
/// station has to be there; stated as a plane segment as well, one line would reach the walk as
/// two edges.
///
/// The splits above cut both at every point the other crosses, and pass A cut each at the other's
/// ends and both where a lateral's boundary meets a tangent line
/// ([`cut_lines_at_their_vertices`]). With the line's walls one wall ([`Aliases::canon_wall`]) the
/// overlay has cut their segments at each other's ends, so a piece either matches a ruling piece
/// end for end or shares no stretch with one. Two walls the table holds apart can share a stretch
/// unmatched: a ruling piece is cut at both walls' ends, neither wall's segment at the other's (on
/// the settled table no such pair in the suite; the census, ignored sweep and kit have no two
/// recorded walls on one line). No stretch shared is a segment off the
/// lateral — past its cap, or where the ruling is silent because the line is the lateral face's
/// own edge (`cycle_on_wall`'s `quiet` runs: there the plane vocabulary states it, the other half
/// of the one rule) — and it stays a segment. A stretch shared without a match is a shape the
/// splits did not cut, and is refused by name rather than stated twice.
///
/// **A knife folds like any segment.** Its contributions are one solid's same-side graze pair, which
/// flips no bit (`cells::edge_mask`), so joined to a ruling piece that carries nothing of that solid
/// it leaves the piece's mask as it was. That the piece carries nothing of it is an argument: the
/// knife's solid has no face filling the class plane along the line (no `Seated`, no `Tangent`); a
/// lateral's edge on a ruling is stated once, by a ruling piece where the sweep draws it or in the
/// plane vocabulary on a `quiet` run; and a tangent knife's piece (`rulings::tangent_knife`) lies
/// where the lateral runs through the line, with no edge of it there. Measured: knives joined ruling
/// pieces in the suite and the ignored sweep, never one holding its own solid, and none shared a
/// stretch unmatched; the census and the kit fold no knife. A knife sharing no stretch stays a
/// segment, and the knife rule decides whether it is an edge (`per_class::knives_as_edges`) — on a
/// tangent wall where the lateral ends on the line, that segment is the only statement of the line.
/// A knife with no piece of its ends goes through the overlap test below like any segment, so an end
/// whose axis coordinate cannot be read or compared refuses it by width (`WitnessNotRational`);
/// measured, no segment's coordinate read fails there and none is refused `RulingBoundNotYet` (suite,
/// ignored sweep, census, kit).
///
/// `Seated`, `Graze` and `Tangent` say which side of the class plane a face fills, so they mean
/// the same on a ruling. `Transversal` says the face crosses the class plane along the line — a
/// fact about the face and the plane, whichever way the line runs — and that is what
/// `cells::edge_mask` reads of it: both of its solid's bits flip. Its `mat` stays the contributing
/// face's, a side of the directed line `wc × wall` and not of the ruling's `+m`; read on a ruling
/// piece as the latter it would be wrong. A second mark of the same solid on the piece needs a
/// plane face whose interior holds its own lateral's ruling where the lateral is — two faces of
/// one valid solid meeting inside, which no valid operand has (`edge_mask` refuses two transversals
/// or a `Graze` beside one, `EdgeOccupancyConflict`, and takes a `Seated` or `Tangent` beside one as
/// seated). Which side of
/// the station holds the other solid the chart reads off the cells, not off these marks.
///
/// A plane face carried here may still touch the lateral's own edge from inside the same result
/// solid — the lateral ending on a flat face where another part of the body crosses that line. That
/// is the self-touch verdict's to refuse (`assembly::self_touch_reject`, which asks a lateral's
/// ruling edge against the solid's plane faces).
fn fold_onto_rulings<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    segs: Vec<MergedSeg>,
    rulings: &mut [MergedRuling],
    shared_here: &[combinatorics::SharedLine],
    aliases: &Aliases,
) -> Result<Vec<MergedSeg>, BoolError> {
    let undecided = || reject(RejectReason::WitnessNotRational);
    let canon = |e: [combinatorics::NodeId; 2]| {
        let mut x = [aliases.canon_point(e[0]), aliases.canon_point(e[1])];
        x.sort_unstable();
        x
    };
    let mut kept = Vec::with_capacity(segs.len());
    for sg in segs {
        let Some(&combinatorics::SharedLine { cyl, side, .. }) =
            combinatorics::line_along(shared_here, sg.wall).or_reject()?
        else {
            kept.push(sg);
            continue;
        };
        let key = canon(sg.end);
        if let Some(r) = rulings
            .iter_mut()
            .find(|r| r.cyl == cyl && canon(r.end) == key)
        {
            r.merged.extend(sg.merged.iter().copied());
            continue;
        }
        // No piece end for end: off the lateral, or a stretch the splits left uncut.
        let def = &cyls[cyl].def;
        let coord = |n| AxisCoord::of(jd, cyls, cyl, n);
        let (Some(a), Some(b)) = (coord(sg.end[0]), coord(sg.end[1])) else {
            return Err(undecided());
        };
        let (a, b) = match a.cmp(&b, jd, def).ok_or_else(undecided)? {
            core::cmp::Ordering::Greater => (b, a),
            _ => (a, b),
        };
        for r in rulings.iter().filter(|r| r.cyl == cyl && r.side == side) {
            let (Some(lo), Some(hi)) = (coord(r.end[0]), coord(r.end[1])) else {
                return Err(undecided());
            };
            use core::cmp::Ordering::Less;
            if a.cmp(&hi, jd, def).ok_or_else(undecided)? == Less
                && lo.cmp(&b, jd, def).ok_or_else(undecided)? == Less
            {
                return Err(reject(RejectReason::RulingBoundNotYet));
            }
        }
        kept.push(sg);
    }
    Ok(kept)
}

/// [`collect`]'s product: each segment's cut points, and each `(piece, node)` a crossing cuts a piece
/// of the kind at, in the order the walk found them.
type Collected = (Vec<Vec<NodeId>>, Vec<(usize, NodeId)>);

/// A crossing, by name, with the meet it was solved as where its kind reads it again.
type Crossing<N = nacre_exact::Rat> = (NodeId, Option<combinatorics::PiercePoint<N>>);

/// **Every crossing a segment holds, for one kind of curve** — the one walk the curve splits make over a
/// class's segments, whatever it cuts them against. The kind supplies only its own answers: the
/// cylinders it has curves of here (`here`), where a segment's line crosses one of them
/// (`crossings`, each crossing's name and the meet it was solved as where the kind reads it again),
/// and where a crossing lands among its pieces (`land`, a [`Landing`]). The cut points left on each
/// segment come back (`on_seg[si]`), with each `(piece, node)` a crossing cuts a piece of the kind at,
/// in the order the walk found them.
///
/// A segment whose two ends are one point cuts nothing — asked by **name**, which is the identity:
/// two spellings of one point are refused upstream, not tolerated here (measured unexercised). A
/// segment on a class the gate proved clear of a cylinder cannot reach its curves — the gate's
/// record, asked before anything the segment's class would have to describe.
///
/// **Whether a crossing is on the segment is asked here, in the one vocabulary that can answer it
/// for both kinds of end** ([`combinatorics::closed_contains`]). Two plane fences would need a
/// *plane* through each endpoint, and so could only be built where every end is three-plane named.
/// No segment is skipped for an end a cylinder pins: «such a segment shares only endpoints with a
/// curve» is an argument about one narrow population — the sort of claim that goes quietly false
/// when the population widens — so it is asked instead of assumed. The segment's two ends are
/// located on its own line when a crossing first asks, not for every segment: a segment no
/// crossing reaches is never asked, and its class may have no description to locate it by.
///
/// `land` is asked before the segment's question, so a crossing **shown off every piece** of the kind
/// on this class leaves first. Only a proof counts: a landing the pieces cannot judge waits for the
/// segment's answer and is refused only where the segment holds the crossing.
#[allow(clippy::too_many_arguments)]
fn collect<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    wc: usize,
    segs: &[MergedSeg],
    aliases: &mut Aliases,
    here: &[usize],
    crossings: impl Fn(usize, &MergedSeg, usize) -> Result<Vec<Crossing<N>>, BoolError>,
    land: impl Fn(&Aliases, usize, NodeId, Option<&combinatorics::PiercePoint<N>>) -> Landing,
) -> Result<Collected, BoolError> {
    // A class with no world statement (it sections the cylinder) refuses by the gate's name.
    let undecided = || reject(combinatorics::undecided_reason(cyls, &[wc]));
    let mut on_seg: Vec<Vec<NodeId>> = vec![Vec::new(); segs.len()];
    let mut cuts: Vec<(usize, NodeId)> = Vec::new();
    for (si, sg) in segs.iter().enumerate() {
        if sg.end[0] == sg.end[1] {
            continue;
        }
        let mut ends: Option<[combinatorics::OnLine<N>; 2]> = None;
        for &cyl in here {
            if cyls.get(cyl).is_some_and(|cy| cy.is_silent(sg.wall)) {
                continue;
            }
            for (n, meet) in crossings(si, sg, cyl)? {
                // **A proof of absence outranks an undecided question.** A crossing shown off every
                // piece of its kind cuts nothing, whatever the segment says; asked after, the
                // segment's undecided answer would refuse a point no edge of this class has.
                let landing = land(aliases, cyl, n, meet.as_ref());
                if matches!(landing, Landing::Off) {
                    continue;
                }
                // A crossing named as one of the segment's ends is that end — one point, which an
                // interval cannot order against itself (a sectioned class names its own ruling's
                // crossing, a point a shared line also names). Asked of the names before either is
                // located: a segment whose crossing is an end never needs its ends' places.
                let on_an_end = sg.end.iter().any(|&e| aliases.one_point(e, n));
                if !on_an_end {
                    let canon = |x| aliases.canon_point(x);
                    let at = combinatorics::locate(
                        jd,
                        cyls,
                        wc,
                        sg.wall,
                        combinatorics::PointOn::Pierce(n),
                    )
                    .ok_or_else(undecided)?;
                    if ends.is_none() {
                        let mut it = (0..2).map(|k| {
                            combinatorics::on_line(
                                jd,
                                cyls,
                                wc,
                                sg.wall,
                                Split::of(sg.end[k], sg.end_h[k]).on(wc, sg.wall),
                            )
                            .ok_or_else(undecided)
                        });
                        ends = Some([it.next().unwrap()?, it.next().unwrap()?]);
                    }
                    let located = ends.as_ref().expect("located just above");
                    if !combinatorics::closed_contains(jd, wc, sg.wall, &at, located, &canon)
                        .ok_or_else(undecided)?
                    {
                        continue;
                    }
                }
                match landing {
                    Landing::Off => {}
                    Landing::Fails(e) => return Err(e),
                    Landing::On { cut, node, ties } => {
                        for (x, y) in ties {
                            if !aliases.one_point(x, y) {
                                aliases.record_same_point(jd, cyls, x, y).or_reject()?;
                            }
                        }
                        on_seg[si].push(node);
                        cuts.extend(cut.map(|c| (c, node)));
                    }
                }
            }
        }
    }
    Ok((on_seg, cuts))
}

/// **Where a crossing lands among a kind's pieces**, judged once, before the segment is asked
/// ([`collect`]).
enum Landing {
    /// Shown off every piece of the kind on this class: it cuts nothing.
    Off,
    /// On a piece: `node` (the crossing under the table's name) cuts the segment, and the piece
    /// `cut` — an index into the kind's own list — where it lands strictly inside one. `ties` are
    /// the piece ends it lands on under another name: one point each, recorded once the segment is
    /// shown to hold the crossing.
    On {
        cut: Option<usize>,
        node: NodeId,
        ties: Vec<(NodeId, NodeId)>,
    },
    /// The pieces cannot place it — refused, but only once the segment is shown to hold it: a
    /// crossing off the segment is no point of this class, and refusing it would refuse nothing
    /// the class has.
    Fails(BoolError),
}

/// **The order of the points along one curve, each point once**, by `cmp` over their indices
/// `0..n`; `names[i]` is point `i`'s name and `ends` the curve's own two ends among them.
///
/// The arrangement keys vertices by name, so two names at one place would make two vertices where
/// there is one. An `Equal` between neighbours is an exact proof — an interval never orders two
/// names equal — so the two names are one point: recorded for the round's table
/// ([`Aliases::record_same_point`]) and kept once, under the end's name where one of them is an end
/// (the pieces are keyed by the ends' names). This runs inside the alias rounds, and the round whose
/// product is kept is the one whose table did not grow, so there every tie is one the table already
/// knew. The curve's **two ends** at one place are no tie of names but an edge of no length, refused
/// (`CoincidentNodes`). A pair that cannot be told apart is `undecided`'s, and so is a failure the
/// sort met: it may have asked the pair the other way round, and a failure is no answer.
#[allow(clippy::too_many_arguments)]
fn order_recording_ties<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    names: &[NodeId],
    ends: [usize; 2],
    cmp: impl Fn(usize, usize) -> Option<core::cmp::Ordering>,
    aliases: &mut Aliases,
    undecided: impl Fn() -> BoolError,
) -> Result<Vec<usize>, BoolError> {
    let mut order: Vec<usize> = (0..names.len()).collect();
    combinatorics::try_sort_by(&mut order, |&i, &j| cmp(i, j).ok_or(()))
        .map_err(|()| undecided())?;
    let mut kept: Vec<usize> = Vec::with_capacity(order.len());
    for i in order {
        let Some(&k) = kept.last() else {
            kept.push(i);
            continue;
        };
        if cmp(k, i).ok_or_else(&undecided)? != core::cmp::Ordering::Equal {
            kept.push(i);
            continue;
        }
        if ends.contains(&k) && ends.contains(&i) {
            return Err(reject(RejectReason::CoincidentNodes));
        }
        if !aliases.one_point(names[k], names[i]) {
            aliases
                .record_same_point(jd, cyls, names[k], names[i])
                .or_reject()?;
        }
        if ends.contains(&i) {
            *kept.last_mut().expect("a point was kept") = i;
        }
    }
    Ok(kept)
}
