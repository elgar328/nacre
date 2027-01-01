use super::*;
use crate::planes::WorldNum;
use nacre_exact::Num;
/// **The population gate** — decides, exactly, whether this operand pair stays inside the
/// population the cylinder arrangement serves — plane classes across the axis, along it, or
/// oblique to it in whole sections — and names the refusal otherwise. Signs over world-stated
/// descriptions are answered totally by `nacre-exact` (denominators cleared, `BigInt`); a class
/// with no world statement is sided by the judge's filter (`WorkingPlane::misses`), which proves
/// or abstains. The values the gate forms are checked in the boolean's number on world-stated descriptions, and a
/// refusal says which of two things stopped it: a
/// description that cannot be put in the world in one frame is geometry,
/// [`RejectReason::CylinderGateUndecided`]; one the world holds and `Rat` does not is width,
/// [`RejectReason::WitnessNotRational`].
///
/// Per (plane class, cylinder) pair, [`class_meet`] answers what the class receives
/// ([`ClassMeet`]), and every pair is answered before anything reads the answers. The gate is
/// then what can and cannot be drawn: it settles the sectioned candidates against the cylinder's
/// other records, refuses an oblique section the class cannot draw
/// ([`RejectReason::ObliqueCylinderCut`]), and hands the arrangement the records it reads — the
/// cuts, oblique sections, touchings and silences ([`WorkingCyl::records`]), the [`Tangency`] rows
/// and the lines two classes share on a lateral face ([`SharedRuling`]) — refusing a tangency row it
/// could not state.
///
/// Per cylinder pair, over the faces **of different solids** (two faces of one valid solid keep
/// apart by construction and are not asked): axes clear of each other (`dist > r₁+r₂`, whatever
/// their orientation) pass outright; for parallel axes one cylinder strictly inside the other
/// clears outright ([`nacre_exact::cylinders_nested`]); otherwise the pair passes when every
/// **face** of one class provably misses every face of the other ([`lateral_faces_clear`] — each
/// face pair apart along a direction, or one face inside the other cylinder, or for parallel axes
/// apart in the cross-section: [`pieces_clear`]). A pair these do not part is handed back, last of
/// the three answers: whether its faces share a point is asked of the curve the two cylinders share,
/// and what they share is recorded or refused there (`arrangement::pair_contact`). **Every caller
/// that goes on to arrange owes that question.**
#[allow(clippy::type_complexity)]
pub(crate) fn cylinder_gate<N: WorldNum>(
    model: &Model,
    cyl_surfs: &[Handle<Surface>],
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    n_a: usize,
    jd: &Judge<'_, WorkingPlane<N>>,
    paid: &PaidVertices,
) -> Result<(Vec<WorkingCyl<N>>, Vec<Tangency<N>>, Vec<(usize, usize)>), BoolError> {
    let geom = jd.planes;
    // Every question below is a **sign**, and the `nacre-exact` layer answers signs totally: local
    // checked-`Rat` closures would decline on overflow, putting a width limit inside
    // `CylinderGateUndecided` and making that name say less than it claims.
    use nacre_exact::Orient;
    let undecided = || reject(RejectReason::CylinderGateUndecided);

    // Which operands have faces in each cylinder class.
    let cyl_solids = class_presence(plane_ix, n_a, cyl_surfs.len(), |ci| match ci {
        ClassIx::Cyl(k) => Some(k),
        ClassIx::Plane(_) => None,
    });
    let mut tangencies: Vec<RowDraft<N>> = Vec::new();
    let mut cyls = Vec::with_capacity(cyl_surfs.len());
    for (k, &surf) in cyl_surfs.iter().enumerate() {
        // **The world statement or nothing.** A moved cylinder's def is written before its
        // motion, and every test below compares it against world planes. The chain's fold
        // carries it out exactly where it can (`WorldNum::world_cylinder` — the same door the
        // face rows take); one the boolean's number does not state has no world description and is
        // refused rather than measured across two frames, and an overflow carrying it is refused
        // for its width (the door names which).
        let def = world_cylinder(model, surf).map_err(|e| {
            reject(
                e.stated_reason()
                    .expect("a cylinder statement fails for its frame or its width"),
            )
        })?;
        let Some(cache) = model.surface_cache(surf).cylinder() else {
            unreachable!("push_cylinder_raw pairs them, so a cylinder truth has a cylinder cache")
        };
        // **Whose lateral faces the class carries.** A class is a surface, so two operands whose
        // laterals lie on one cylinder — under one handle or two — arrive as one class carrying
        // rows of both: the cylinder's twin of a coplanar class. Every question below that needs a
        // solid reads it off the face it asks about.
        let solids = cyl_solids[k];
        // A class is named by some face row; a table with none is the class table and the face
        // rows disagreeing.
        if solids == [false, false] {
            return Err(reject(RejectReason::CylinderStagesDisagree));
        }
        cyls.push(WorkingCyl {
            surf,
            def,
            realized: *cache,
            solids,
            shared: Vec::new(),
            grazed: Vec::new(),
            records: Vec::new(),
            boxes: Vec::new(),
            parting: Vec::new(),
            through: Vec::new(),
            crossings: Vec::new(),
        });
    }

    // **One row per `cyl_surfs` entry, in order** — the loop above either pushes or returns, so
    // this table is indexed by the very `ClassIx::Cyl` number that named the surface. Consumers
    // index it directly (`merge_circles`), which is only sound while that holds.
    debug_assert_eq!(
        cyls.len(),
        cyl_surfs.len(),
        "the cylinder class table is index-aligned with the class numbering"
    );
    // Every row reads in its class's statement ([`restate_in_classes`]) — what lets the questions
    // below pair a row's ranges with `cyls[k].def`.
    debug_assert!(
        faces.iter().zip(plane_ix).all(|(row, ix)| match (row, ix) {
            (FaceRow::Cylinder(cf), ClassIx::Cyl(k)) => cf
                .def
                .as_ref()
                .is_some_and(|d| d.same_numbers(&cyls[*k].def)),
            _ => true,
        }),
        "a lateral row is not stated in its class's statement"
    );

    // **A class with no world statement is asked first whether the whole cylinder stands on one
    // side of it** (`nameless_stance`) — the question every other arm of `class_meet` asks
    // needs the class's rational coefficients, and this one needs none. Then the cylinder has
    // nothing to say on that class, and the class nothing to say about the cylinder; the roads that
    // would ask read the record (`WorkingCyl::records`). The boxes are built only when such a
    // class is present — the common boolean pays nothing.
    let unstated = geom.iter().any(|wp| wp.world.is_err());
    let box_up = |cyls: &mut [WorkingCyl<N>]| -> Vec<Rims> {
        for (k, cyl) in cyls.iter_mut().enumerate() {
            let fps = lateral_footprints(faces, plane_ix, k);
            cyl.boxes = fps
                .iter()
                .map(|fp| lateral_box(&cyl.def, fp))
                .collect::<Option<Vec<_>>>()
                .unwrap_or_default();
        }
        (0..cyls.len())
            .map(|k| rims_of(model, faces, plane_ix, k))
            .collect()
    };
    let rims = match unstated {
        true => box_up(&mut cyls),
        false => vec![Rims::Broken; cyls.len()],
    };
    let mut cx = PairCx {
        model,
        paid,
        faces,
        plane_ix,
        n_a,
        jd,
        rims: &rims,
    };
    let mut meets: Vec<Vec<ClassMeet<N>>> = Vec::with_capacity(cyls.len());
    let mut throughs: Vec<Vec<LateralThrough<N>>> = Vec::with_capacity(cyls.len());
    for (ci, cyl) in cyls.iter().enumerate() {
        // The footprint's second axis, gathered **lazily and at most once** per cylinder: it does
        // not depend on the plane class the loop below walks, but almost no boolean ever asks for
        // it — the plane clears the axis by more than the radius first.
        let mut footprints: Option<Vec<Footprint<N>>> = None;
        let mut row = Vec::with_capacity(geom.len());
        let mut through = Vec::new();
        for c in 0..geom.len() {
            let (meet, rows) = class_meet(&cx, c, ci, cyl, &mut footprints, &mut through)?;
            tangencies.extend(rows);
            row.push(meet);
        }
        meets.push(row);
        throughs.push(through);
    }
    // **A section a named class cannot draw is not asked of it where its faces stand apart**: there
    // the filled reading answers as the true one, as it does for a class with no world statement.
    let undrawn: Vec<(usize, usize)> = (0..cyls.len())
        .flat_map(|ci| (0..geom.len()).map(move |c| (ci, c)))
        .filter(|&(ci, c)| matches!(meets[ci][c], ClassMeet::Undrawable))
        .collect();
    let late = match undrawn.is_empty() || unstated {
        true => Vec::new(),
        false => box_up(&mut cyls),
    };
    if !late.is_empty() {
        cx.rims = &late;
    }
    for &(ci, c) in &undrawn {
        if cx.fills(c, ci, &cyls[ci]) {
            meets[ci][c] = ClassMeet::Silent(Silence::Apart);
        }
    }
    let filled = |c: usize| undrawn.iter().any(|&(_, u)| u == c);
    for c in (0..geom.len()).filter(|&c| geom[c].world.is_err() || filled(c)) {
        fill_together(&cx, &cyls, &mut meets, c)?;
    }
    // The classes whose answer about cylinder `ci` is `want`, and the tangent ones, whether or not
    // their faces wrote rows.
    let meeting = |ci: usize, want: fn(&ClassMeet<N>) -> bool| {
        meets[ci]
            .iter()
            .enumerate()
            .filter(move |(_, meet)| want(meet))
            .map(|(c, _)| c)
    };
    let tangent_walls_of = |ci: usize| {
        meets[ci]
            .iter()
            .enumerate()
            .filter(|(_, meet)| matches!(meet, ClassMeet::Tangent { .. }))
            .map(|(c, _)| c)
    };

    // **A sectioned class shares a line of a lateral face with another record of that cylinder only
    // where the gate states it.** `shared_rulings` writes the pairs whose two planes have world
    // coefficients; this class has none, so a line it meets another recorded class in, lying on a
    // lateral face, would be a ruling no record states. Every such pair is shown off the faces
    // ([`line_off_lateral`]), or — for a cutting class — shown to be this class's hinge
    // ([`hinge_ruling`]) and recorded here, or refused. The hinge is the one world-rational line a
    // class with no world statement can be shown to hold exactly: a turn off the quarters fixes
    // only its own axis line, and an interval proves two points apart, never one.
    // Two walls whose corner line lies on a fillet's quarter are refused here although their faces
    // stand apart; past the gate the split refuses the same shape by the same name.
    //
    // An apart class's line with another record is not asked off the lateral: its arrangement
    // draws none of the cylinder's rulings ([`WorkingCyl::draws_rulings`]), and that includes a
    // sectioned class of the same cylinder. An apart plane that does not run along the axis meets
    // any other record's plane along the axis in a line across it, which is no ruling. One that
    // runs along the axis may hold a ruling another record draws, and the two names of it never
    // meet: the class puts no point and no line of the cylinder on its arrangement, its faces end
    // outside the lateral boxes, and the other class ends nothing at a class whose faces are not
    // there.
    let mut hinged: Vec<(usize, SharedRuling<N>)> = Vec::new();
    let mut grazed: Vec<(usize, GrazeLine<N>)> = Vec::new();
    for (ci, cyl) in cyls.iter().enumerate() {
        let mut pieces: Option<Vec<Footprint<N>>> = None;
        for c in meeting(ci, |m| matches!(m, ClassMeet::Silent(Silence::Sectioned))) {
            let fps: &[Footprint<N>] =
                pieces.get_or_insert_with(|| lateral_pieces(faces, plane_ix, ci));
            let others = meeting(ci, |meet| matches!(meet, ClassMeet::Cuts))
                .chain(tangencies.iter().filter(|t| t.cyl == ci).map(|t| t.wall))
                .chain(tangent_walls_of(ci))
                .chain(
                    meeting(ci, |m| matches!(m, ClassMeet::Silent(Silence::Sectioned)))
                        .filter(move |&x| x != c),
                );
            for x in others {
                if line_off_lateral(jd, c, x, &cyl.def, fps) {
                    continue;
                }
                // A cutting class states the line as a chart station; the sectioned class draws
                // it on its own arrangement only, so it is not one of `stated_by`.
                let at = matches!(meets[ci][x], ClassMeet::Cuts)
                    .then(|| hinge_ruling(model, jd, c, x, &cyl.def))
                    .flatten()
                    .filter(|at| ruling_on_a_face(&cyl.def, fps, at) == Some(true))
                    .ok_or_else(undecided)?;
                hinged.push((
                    ci,
                    SharedRuling {
                        line: (c.min(x), c.max(x)),
                        stated_by: vec![x],
                        at,
                        tangent_halves: None,
                    },
                ));
            }
        }
        // A grazing class answers the same way: its tangent line is a ruling of the cylinder, so
        // another record's line with it on a lateral face is shown off the faces, or — for a
        // sectioned class, which draws that ruling — shown to be it before their common turn
        // ([`graze_ruling`]) and recorded, or refused. A named plane can hold the tangent line too
        // (a turn of 45° puts its points on `x − y = c`), so every record is asked.
        // A named partner has no record to take: turned back by an angle off the quarters, a named
        // wall is not rational, so no proof before the turn stands, and the pair is refused. That
        // refusal is wider than the defect it guards — the defect is a wall face reaching the line,
        // which makes one point with two names at a ruling's end, while the question is whether the
        // line lies on a lateral face. Measured: an `x = y` prism across a half cylinder, with the
        // wall of a box turned 45° tangent at that ruling, puts no face on the line, and with the
        // refusal off it builds in both orders by derived volume. A shape whose face does run
        // through the line reaches this refusal too, and with it off the split refuses that shape
        // by the same name (`arrangement::split`) — measured on the same prism with the box's wall
        // face across the tangent point, both orders, all three operations.
        for g in meeting(ci, |m| matches!(m, ClassMeet::Silent(Silence::Grazes))) {
            let fps: &[Footprint<N>] =
                pieces.get_or_insert_with(|| lateral_pieces(faces, plane_ix, ci));
            let others = meeting(ci, |meet| matches!(meet, ClassMeet::Cuts))
                .chain(tangencies.iter().filter(|t| t.cyl == ci).map(|t| t.wall))
                .chain(tangent_walls_of(ci))
                .chain(meeting(ci, |m| {
                    matches!(m, ClassMeet::Silent(Silence::Sectioned))
                }))
                .chain(
                    meeting(ci, |m| matches!(m, ClassMeet::Silent(Silence::Grazes)))
                        .filter(move |&x| x != g),
                );
            for x in others {
                if line_off_lateral(jd, g, x, &cyl.def, fps) {
                    continue;
                }
                if !matches!(meets[ci][x], ClassMeet::Silent(Silence::Sectioned))
                    || !graze_ruling(model, jd, x, g, &cyl.def)
                {
                    return Err(undecided());
                }
                // The fold reads the faces' ends on the line: a face whose ends are not heights (a
                // slanted rim) leaves the line's extent unstated, which refuses rather than folding
                // the names past where the face stops.
                let spans = lateral_stretches(faces, plane_ix, ci).ok_or_else(undecided)?;
                grazed.push((
                    ci,
                    GrazeLine {
                        section: x,
                        graze: g,
                        spans,
                    },
                ));
            }
        }
    }
    for (cyl, through) in cyls.iter_mut().zip(throughs) {
        cyl.through = through;
    }
    for (cyl, row) in cyls.iter_mut().zip(&meets) {
        cyl.records = row
            .iter()
            .enumerate()
            .filter_map(|(c, meet)| match meet {
                ClassMeet::Silent(s) => Some((c, CylRecord::Silent(*s))),
                ClassMeet::Cuts => Some((c, CylRecord::Cuts)),
                ClassMeet::Sections => Some((c, CylRecord::Sections)),
                ClassMeet::Tangent { .. } => Some((c, CylRecord::Touches)),
                ClassMeet::Across | ClassMeet::Clear | ClassMeet::Undrawable => None,
            })
            .collect();
    }
    debug_assert!(
        cyls.iter().all(|cyl| (0..geom.len())
            .filter(|&c| geom[c].world.is_err())
            .all(|c| cyl.is_silent(c))),
        "every nameless class is silent about every cylinder, or the gate refused"
    );

    // An oblique section no road draws (`ClassMeet::Undrawable`).
    if meets
        .iter()
        .flatten()
        .any(|meet| matches!(meet, ClassMeet::Undrawable))
    {
        return Err(reject(RejectReason::ObliqueCylinderCut));
    }

    // **The footprints ask whether two classes' faces of different solids share a point, and
    // write what they cannot prove.** The proposition is "no face of one solid on the one class
    // shares a point with a face of the other solid on the other", decided in order of cost. Two
    // faces of one solid share none by construction — a valid solid's faces meet only along their
    // edges — so those pairs are not asked (the fillets of one plate, the two half cylinders of one
    // slot), and a pair of classes carrying one and the same solid's faces alone is skipped whole.
    // The axis distance exceeding the radius **sum** decides most inputs (a drill crossing a bore
    // with room to spare). It is not the whole rule — that would
    // make a fact about surfaces read as a fact about faces: a stud fused through a cube and then a
    // second stud across it would be refused because their *axes* cross, though the first stud's
    // remaining faces sit past `|z| = 0.5` and the second's whole surface within `|z| = 0.2`. So a
    // pair the distance cannot clear asks the faces themselves — the plane–cylinder arm's per-face
    // question (`face_clears_footprint`), spelled for a lateral face's reach against the other's
    // along every direction the pair can state (`separating_dirs`: for skew axes the common
    // perpendicular is where a fillet beside a crosswise drill is seen apart), or one face lying
    // inside the other's cylinder, which is where a pin nested crosswise in a larger cylinder is
    // seen apart (`pieces_clear`). For parallel axes the nested test (the arm below) comes first,
    // and the reach along a parallel axis has no radial term, so what is left is the axis spans,
    // the common cross-section and containment.
    let mut cyl_pairs: Vec<(usize, usize)> = Vec::new();
    for (i, a) in cyls.iter().enumerate() {
        for (j, b) in cyls.iter().enumerate().skip(i + 1) {
            debug_assert!(
                !a.def.same_surface(&b.def),
                "two classes on one cylinder: a class is a surface (`plane_classes`)"
            );
            if !across(a.solids, b.solids) {
                continue;
            }
            let clear = match nacre_exact::cylinders_clear(
                &a.def.origin(),
                &a.def.dir(),
                a.def.r2(),
                &b.def.origin(),
                &b.def.dir(),
                b.def.r2(),
            ) {
                Orient::Positive => true,
                // Parallel axes with one infinite cylinder strictly inside the other — a pin in a
                // bore, a boss under a smaller pin — never meet as surfaces either: the second
                // sufficient condition the distance rule has for parallel pairs.
                _ if nacre_exact::parallel(&a.def.dir(), &b.def.dir())
                    && nacre_exact::cylinders_nested(
                        &a.def.origin(),
                        &a.def.dir(),
                        a.def.r2(),
                        &b.def.origin(),
                        b.def.r2(),
                    ) == Orient::Negative =>
                {
                    true
                }
                _ => lateral_faces_clear(faces, plane_ix, n_a, (i, a), (j, b)),
            };
            if !clear {
                cyl_pairs.push((i, j));
            }
        }
    }
    // **A row that could not be read does not pass** — refused here, by the row's own name
    // ([`RowDraft`]), before the first reader of a row's reading: the records of the lines two
    // classes share, then the verdict, which is the only judge of a line no result face ends on.
    // The questions above read a row's classes alone.
    let tangencies = tangencies
        .into_iter()
        .map(RowDraft::stated)
        .collect::<Result<Vec<_>, _>>()?;
    for (ci, sr) in shared_rulings(faces, plane_ix, jd, &cyls, &meets, &tangencies)
        .ok_or_else(|| reject(RejectReason::WitnessNotRational))?
        .into_iter()
        .chain(hinged)
    {
        // Both classes of a shared line hold it as a station of their own arrangements — the
        // readers that fold a class's segments onto the ruling ask only whether the line is on
        // the class (`split_rulings`), so the record is where that is true.
        debug_assert!(
            cyls[ci].holds_ruling(sr.line.0) && cyls[ci].holds_ruling(sr.line.1),
            "a shared line pairs two classes that hold a ruling of the cylinder"
        );
        cyls[ci].shared.push(sr);
    }
    for (ci, gl) in grazed {
        cyls[ci].grazed.push(gl);
    }
    Ok((cyls, tangencies, cyl_pairs))
}

/// **What a plane class receives from a cylinder** — [`class_meet`]'s answer: the curve the
/// class's arrangement meets on the cylinder, or what proves it meets none. Read only by the gate:
/// its refusals (an ellipse, the sectioned settlement) and the records it hands on.
#[derive(Debug, PartialEq, Eq)]
enum ClassMeet<N: Num = nacre_exact::Rat> {
    /// The plane is perpendicular to the axis: it meets the lateral in circles, which the faces'
    /// rims carry.
    Across,
    /// No face of the class reaches a lateral face: the plane clears the radius or misses every
    /// lateral face, or the class's faces clear the strip with no stated footprint to prove a cut,
    /// or (oblique) every lateral face misses the plane.
    Clear,
    /// The plane runs within the radius and cuts a lateral face: two rulings, drawn on the class.
    Cuts,
    /// The plane stands exactly `r` from the axis: one grazing line. `at` is a point of that line
    /// ([`tangent_point`]), built once for the gate — [`shared_rulings`] and [`tangency_rows`] read
    /// it (`a_tangent_point_leaving_rat_is_refused_by_the_gate`). `holders` are the classes holding
    /// that line ([`classes_holding_the_line`]); with a cutting holder the line is half of
    /// [`SharedRuling`]'s population.
    Tangent { holders: Vec<usize>, at: [N; 3] },
    /// A class silent about the cylinder: one with no world statement, or — `Apart` alone — a named
    /// one whose section cannot be drawn. `Sectioned` is a candidate until [`cylinder_gate`] settles
    /// it.
    Silent(Silence),
    /// An oblique plane touching none of the circles the lateral faces' boundaries ride: the class
    /// draws the section — a whole ellipse or arcs of one — on its own arrangement
    /// ([`CylRecord::Sections`]).
    Sections,
    /// A section the class cannot draw: an oblique plane not shown to miss the lateral faces that
    /// touches one of their boundary sections at a point, or whose faces' boundaries cannot be
    /// read; or a plane across the axis touching a slanted boundary section at a point. Refused,
    /// unless the class may read the cylinder filled ([`PairCx::fills`]).
    Undrawable,
}

/// What [`class_meet`] reads besides the pair: the operands' face table and the judge, the
/// operands' vertex caches as paid for, and what loops each cylinder bounds.
#[derive(Clone, Copy)]
struct PairCx<'a, 'j, N: Num = nacre_exact::Rat> {
    model: &'a Model,
    paid: &'a PaidVertices,
    faces: &'a [FaceRow<N>],
    plane_ix: &'a [ClassIx],
    n_a: usize,
    jd: &'a Judge<'j, WorkingPlane<N>>,
    rims: &'a [Rims],
}

impl<N: WorldNum> PairCx<'_, '_, N> {
    /// Whether class `c` may read cylinder `ci` filled ([`Silence::Apart`]): every face on the class
    /// apart from every lateral face's box, and a cylinder whose mark on plane faces goes with it
    /// whole.
    fn fills(&self, c: usize, ci: usize, cyl: &WorkingCyl<N>) -> bool {
        matches!(self.rims[ci], Rims::Crossed | Rims::Whole)
            && faces_apart(
                self.paid,
                self.model,
                self.faces,
                self.plane_ix,
                c,
                &cyl.boxes,
            )
    }
}

/// **What plane class `c` receives from cylinder `cyl`** — the gate's one answer per pair.
///
/// With `n` the class's rational normal and `m`/`o`/`r` the cylinder's raw axis/origin/radius:
/// - a class with no world statement is silent about the cylinder or refused here
///   ([`Silence`], asked beside, grazing, sectioned, apart in that order; `Sectioned` is a
///   candidate [`cylinder_gate`] settles once every pair is asked); a `Wide` name is refused for
///   its width;
/// - `n × m = 0` — a perpendicular cut, [`ClassMeet::Across`], a cap seated flush on the other
///   body included;
/// - `n · m = 0` — a wall parallel to the axis. The infinite plane clearing the axis by more than
///   `r` (`(n·o + d)² > r²·|n|²`) settles it outright and decides most inputs; so does the plane
///   missing every lateral **face**, read on the faces' arcs ([`laterals_clear_plane`] — a plane
///   that cuts the infinite cylinder only off a fillet's quarter).
///
///   **One clearance call, three answers.** Past the lateral faces' question, `Positive` clears;
///   `Negative` — the wall's plane within the radius, through the axis or offset from it — cuts
///   (two rulings), wherever the class's own faces lie: the record is about the plane; `Zero` is
///   tangent (one grazing line) — not `Cuts`, for the reason given at the rows. There each face on
///   the class answers whether it provably misses the **rectangle** the cylinder occupies in that
///   plane, across the strip or along a lateral face's span ([`face_clears_footprint`]), and one
///   not shown to miss writes its [`Tangency`] rows. The faces of a plane within the radius are
///   asked too where no lateral face's span can be stated, since none is shown to be cut. A row that could not be read is refused by
///   the gate, by its own name, before anything reads it ([`RowDraft`]).
/// - anything else — an oblique plane, [`ClassMeet::Clear`] when every lateral face of the
///   cylinder provably misses the plane — the face's reach along `n` against the plane's station
///   ([`lateral_reach`], [`laterals_clear_plane`]) — then [`ClassMeet::Sections`] when the plane
///   touches none of the circles the lateral faces' boundaries ride ([`oblique_section_meet`]),
///   and otherwise [`ClassMeet::Undrawable`], which the gate refuses where the class's faces are not
///   shown to stand apart from the cylinder's ([`PairCx::fills`]) — questions about the lateral faces, their reach and
///   their circles, so a slanted plane is not refused for cutting the infinite cylinder alone
///   ([`RejectReason::ObliqueCylinderCut`] lists what passes).
///
/// The order of the questions is the order of the refusals they can raise, and so part of what
/// this function answers: a `Zero` pair asks the lateral faces before its line's point and the
/// classes holding it, and those before its faces.
fn class_meet<N: WorldNum>(
    cx: &PairCx<'_, '_, N>,
    c: usize,
    ci: usize,
    cyl: &WorkingCyl<N>,
    footprints: &mut Option<Vec<Footprint<N>>>,
    through: &mut Vec<LateralThrough<N>>,
) -> Result<(ClassMeet<N>, Vec<RowDraft<N>>), BoolError> {
    let PairCx {
        model,
        paid,
        faces,
        plane_ix,
        n_a,
        jd,
        rims,
    } = *cx;
    use nacre_exact::Orient;
    let undecided = || reject(RejectReason::CylinderGateUndecided);
    let (o, m, r2) = (cyl.def.origin(), cyl.def.dir(), cyl.def.r2());
    let wp = &jd.planes[c];
    // **A world description, or the proof that none is needed** — the question this function
    // asks is geometric (does this class's plane clear that cylinder), and both sides have to
    // speak about the world. `rotated` is not that question: a plane whose truth carries a
    // translation is *judged* through its chain and still has exact world coefficients, and that
    // is the population the rulings road serves.
    let Some(coeffs) = jd.world_rat(c) else {
        if wp.world.is_ok() {
            return Err(reject(RejectReason::WitnessNotRational));
        }
        let stance = nameless_stance(model, jd, c, cyl);
        if let Stance::Beside(side) = stance {
            return Ok((ClassMeet::Silent(Silence::Beside(side)), Vec::new()));
        }
        let apart = faces_apart(paid, model, faces, plane_ix, c, &cyl.boxes);
        // A tangent plane divides nothing, so the rims are not asked — before the filled reading,
        // which asks them.
        if stance == Stance::Grazes && apart {
            return Ok((ClassMeet::Silent(Silence::Grazes), Vec::new()));
        }
        // With every face of the class apart from the lateral boxes, a plane cutting the
        // lateral in rulings draws them on its own arrangement only ([`Silence::Sectioned`]),
        // and a disk of the cylinder on the class its chord — the section drawn truly, whatever
        // the rims, but for a cylinder the class would cut where no name states the point
        // ([`Rims::Crossed`]). Asked before the filled reading: a class that read one cylinder filled
        // and another, inside it, truly would meet itself across the two readings (`LabelConflict`);
        // where a crossed one is read filled, [`fill_together`] settles its neighbours.
        // A lateral another cylinder's curve bounds is read filled or not at all: the class would cut
        // the curve at points it cannot name. Both cylinders of the curve answer so.
        if stance == Stance::Rulings && apart && matches!(rims[ci], Rims::Broken | Rims::Whole) {
            return Ok((ClassMeet::Silent(Silence::Sectioned), Vec::new()));
        }
        if cx.fills(c, ci, cyl) {
            return Ok((ClassMeet::Silent(Silence::Apart), Vec::new()));
        }
        return Err(undecided());
    };
    let n = [coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()];
    // A perpendicular cut is the circle population, and it passes — **including a cap seated
    // flush on the other body's face**. Refusing that seating would be wider than anything the
    // refusal could name: what makes a seated circle hard is its boundary meeting the
    // counterpart's boundary, and a boundary is either an edge on a plane (that plane is parallel
    // to the axis → the wall rule below, or oblique → the oblique rule; both are conservative: a
    // wall plane that cuts a lateral face is recorded whatever its faces answer, and an oblique
    // plane touching a rim is refused unless its faces stand apart from the cylinder's —
    // `oblique_section_meet` asks the rim's whole circle) or another
    // cylinder's rim (two circles can only overlap when the axes stand closer than r₁+r₂ → the
    // pair rule below). So what a seated rule would turn away is exactly the population whose
    // circle lies wholly inside the counterpart's face — measured across the family (through hole,
    // blind hole, boss fuse, common, drilling a pocket floor): every one exact and validating
    // clean. Those rules **name** a tangency or a crossing before the arrangement sees it, so no
    // degenerate seating reaches the arrangement unnamed: a touch passes with a `Tangency` row,
    // refused here only where its verdict could not judge the row.
    // The one relation rule ([`nacre_exact::axis_relation`]) — the same one that decides an
    // edge's curve (`Model::derive_edge_curve`), so the gate and the edges cannot part.
    let relation = nacre_exact::axis_relation(&n, &m);
    if relation != nacre_exact::AxisRelation::Across {
        if relation == nacre_exact::AxisRelation::Oblique {
            // **The oblique arm asks the faces**: if every lateral face provably misses the
            // infinite plane (`laterals_clear_plane`), no face of that plane's class can meet the
            // lateral, and the caps are the plane–plane arrangement's business. A pair not shown to
            // miss meets the cylinder in an ellipse: the class's arrangement sections each solid
            // with a lateral face here by the whole plane, and that section runs along the ellipse
            // — whole between a band's rims, or arcs of it ending where a rim, a ruling or a
            // segment of the class crosses it — which the class draws on its own arrangement and
            // the lateral's chart reads as a line, wherever the plane touches none of the lateral's
            // circles ([`ClassMeet::Sections`], [`oblique_section_meet`]).
            let fps = footprints.get_or_insert_with(|| lateral_footprints(faces, plane_ix, ci));
            let wide = |(_, cf): (usize, &CylFaceInfo<N>)| {
                cf.face.is_some_and(|fh| {
                    pair_neighbours(model, model.face(fh))
                        .into_iter()
                        .any(|h| neighbour_band(model, h, &cyl.def).is_none())
                })
            };
            if fps.is_empty() && lateral_rows(faces, plane_ix, ci).any(wide) {
                return Err(reject(RejectReason::WitnessNotRational));
            }
            let meet = if laterals_clear_plane(&cyl.def, fps, &coeffs) {
                ClassMeet::Clear
            } else {
                oblique_section_meet(model, faces, plane_ix, ci, cyl, fps, &coeffs)
                    .unwrap_or(ClassMeet::Undrawable)
            };
            return Ok((meet, Vec::new()));
        }
        // A parallel wall: the two *sufficient* conditions (this function's doc) — its plane beyond
        // the radius, or clear of every lateral face — pass the pair with nothing recorded: the
        // class's arrangement gets nothing from this cylinder, whose rim arcs bound its faces and
        // so miss the plane too.
        let clearance = nacre_exact::point_plane_clearance(&coeffs, &o, r2);
        if clearance != Orient::Positive
            && laterals_clear_plane(
                &cyl.def,
                footprints.get_or_insert_with(|| lateral_footprints(faces, plane_ix, ci)),
                &coeffs,
            )
        {
            return Ok((ClassMeet::Clear, Vec::new()));
        }
        // **A plane within the radius cuts the lateral face, whatever its own faces do** — any
        // `0 ≤ d < r`, the through-axis plane included — so no face of the class is asked. The
        // tracer's ruling/chord arms fire only on recorded pairs and read the *faces* (a ruling
        // piece comes from a face's own cycles, a cap's chord is the true meet of that class's
        // plane with the disk), so a face of the class that misses the lateral contributes nothing
        // there. And the class needs the ruling where none of its faces comes near: every face of
        // *this* solid that crosses the class ends on it (a cap's section ends where its rim arc
        // meets the plane), and without the ruling that end dangles and the walk doubles back
        // (measured: a gusset beside a filleted plate, its side plane within the fillet's radius).
        // So the record is «the plane cuts the lateral face», not «the faces touch».
        //
        // **No offset is refused** (`0 < d < r`): bosses and bores, rational and irrational
        // rulings, axis inside or outside the plate, a split bore — every one assembles, validates
        // clean and answers the exact volume oracle. The arithmetic (`plane_plane_cylinder`'s
        // roots, `ruling_side`, the chart's circular order) assumes no diameter.
        //
        // Only a footprint that can be **stated** proves the cut: the plane did not clear the
        // lateral faces above, so a stated one is cut. An unstatable one (no world statement, no
        // span) proves nothing, and recording on it draws rulings no face has (measured, the
        // rigid-motion oracle) — its class's faces are asked below. But a face with an edge of two
        // cylinders has a boundary the footprint does not read, and its rulings are drawn: a disk of
        // it on the class whose rulings are missing is read inside out.
        if clearance == Orient::Negative
            && (!footprints
                .get_or_insert_with(|| lateral_footprints(faces, plane_ix, ci))
                .is_empty()
                || lateral_edges(model, faces, plane_ix, ci).any(|e| on_two_cylinders(model, e)))
        {
            return Ok((ClassMeet::Cuts, Vec::new()));
        }
        // **A tangent line's point and the classes holding it, built once for the pair** —
        // [`shared_rulings`] and [`tangency_rows`] read them. They are built here, before any wall
        // face is asked: the rows are written only for faces that fail to clear the footprint and
        // touch the line within a lateral's span, so a face standing on a cap, or one the line
        // passes through a hole of, writes none — yet its line is the same line.
        let mut rows = Vec::new();
        let tangent = if clearance == Orient::Zero {
            let Some(at) = tangent_point(&coeffs, &cyl.def) else {
                return Err(reject(RejectReason::WitnessNotRational));
            };
            Some((classes_holding_the_line(jd, c, &at, &m), at))
        } else {
            None
        };
        if clearance != Orient::Positive {
            // A face is asked whether it misses the **rectangle** this cylinder occupies in that
            // plane (`face_clears_footprint`). Its strip is the whole circle's, and that decides
            // no record wrongly here: a tangent plane that reaches a face's arc has that tangent
            // line for its strip, and a cylinder with no usable footprint has no arc to read.
            //
            // The face-level test reads each face's own vertices, which are realized
            // world coordinates — so it needs no frame guard of its own; `coeffs` above is
            // already the world description (a class without one never reaches here). A
            // frame guard here would refuse every moved class outright and keep a
            // translated body out of the cylinder roads.
            let spans: Vec<[N; 2]> = footprints
                .get_or_insert_with(|| lateral_footprints(faces, plane_ix, ci))
                .iter()
                .map(|f| f.span.clone().expect("a listed footprint has a span"))
                .collect();
            if !wall_faces_clear(paid, model, faces, plane_ix, c, &coeffs, &o, &m, r2, &spans)? {
                // **A tangency is a graze, not a crossing** — it divides nothing, so it passes,
                // and it is **not** a cut. A cut's proposition is "the plane runs *within* the
                // radius", which a tangent plane does not; the three roads gated on that record
                // assert it in a `debug_assert` (`arrangement`' circular-hole arm,
                // `chord_stations`, `rulings_on_class`), and all three stay true because this pair
                // never reaches them — a tangency is a double root where those roads spell two
                // distinct ones, so a cut's record would put the pair on the ruling road and
                // assemble nothing. Kept apart, the arrangement reads it as a contact: of 21
                // measured cells, the 15 outside the third-plane population (a third class's face
                // reaching the line) assemble, `validate` clean and
                // volumes exact. Its record is its own (`CylRecord::Touches`): the line divides
                // no cell of this plane, nor the chart where the wall's face runs through it — but
                // where the operation parts the material along it (`WorkingCyl::parting`, read off
                // the stretches the rows below make), where the wall's class draws it as a knife — and is the plane's
                // one station on the cylinder, or, where a secant wall's ruling holds the line, two
                // halves of that ruling's station. A face of the wall **ending** on the line
                // is an edge there, which the chart's station on a secant wall's ruling reads off the
                // pair's record (`SharedRuling::tangent_halves`).
                //
                // What the pair can still do is pinch the *result*, and that is a question about
                // the operation — so the geometry is stated in a row and
                // `assembly::tangency_reject` asks `keep` — beside `self_touch_reject`, where the
                // grouping can also say whether the pieces share a solid. A row that could not be
                // read is refused by the gate before anything reads it ([`RowDraft`]).
                if let Some((_, at)) = &tangent {
                    rows = tangency_rows(
                        paid, model, faces, plane_ix, n_a, c, ci, &coeffs, at, &cyl.def,
                        cyl.solids, jd, through,
                    );
                } else {
                    return Ok((ClassMeet::Cuts, Vec::new()));
                }
            }
        }
        return Ok(match tangent {
            Some((holders, at)) => (ClassMeet::Tangent { holders, at }, rows),
            None => (ClassMeet::Clear, Vec::new()),
        });
    }
    // A plane across the axis touching a slanted rim at a point is the touch the oblique arm
    // refuses: one point of the two sections, no crossing to name it by.
    if touches_a_boundary(model, faces, plane_ix, ci, cyl, &coeffs) {
        return Ok((ClassMeet::Undrawable, Vec::new()));
    }
    Ok((ClassMeet::Across, Vec::new()))
}

/// **Two plane classes along a cylinder's axis whose meet line lies on the cylinder** — a ruling
/// of one solid that is also the line of the other's edge (or of the same solid's flat through
/// its own axis). Recorded once, here, and read by every road that must say so: the alias seed
/// (one point, several names), the rulings split (one line, two vocabularies), the chart (one
/// station, its secant walls in chord order), the straight-angle cleaning (a ruling piece and a
/// plane segment, one line) and the self-touch verdict (an edge along the line inside the solid's
/// own lateral).
///
/// The population is the pairs [`class_meet`] already answered against the cylinder: a class that
/// cuts it ([`ClassMeet::Cuts`] — two rulings) with another that cuts it, or with a **tangent**
/// class ([`ClassMeet::Tangent`]) — whichever solids carry the faces. A wall face tangent to its
/// own solid's lateral is that solid's smooth edge, and a face of the same solid through the axis
/// holding that line makes it a line two classes hold all the same (a box fused to a rod along its
/// edge, the `tangent_junction` scoreboard). The halves the record carries are the [`Tangency`]
/// rows', which pair a wall face with a lateral face of the other solid only, so a solid whose wall
/// meets only its own lateral on the line has no entry. A station reading such a record finds no
/// spoke in it (540 readings in the suite, none in the census or the kit), and none is missing: a wall face ending on the
/// line over a station's stretch ends against the lateral crossing there — its own solid's, which
/// a valid solid forbids (a third face on the edge), or the other solid's, which writes a row. And
/// a class with no world statement that
/// sections the cylinder ([`Silence::Sectioned`]) with a cutting class, where the line is the
/// sectioned class's hinge ([`hinge_ruling`]) — written by the sectioned settlement in
/// [`cylinder_gate`], since [`shared_rulings`] reads world coefficients.
///
/// **And the line must lie on a lateral *face*, not only on the surface** — like the gate's
/// questions, this record speaks about faces. A fillet is a quarter of its cylinder: a slab
/// standing on the plate beside it, with a face through the fillet's axis and another tangent to
/// the cylinder at the quarter turn the fillet does not have, puts its corner line on the infinite
/// cylinder and nowhere near the lateral face
/// (`a_plane_through_the_fillet_axis_shares_the_tangent_ruling`: measured, without this condition
/// the pair would be recorded). The line is asked of each lateral face ([`line_apart`] — on the arc
/// or on an end is on the face: a line on a face's end ruling is the face's edge, the
/// half-cylinder family) — which a [`Tangency`] row asks too, where the face's own stretches of the
/// line cannot be read.
#[derive(Clone, Debug)]
pub(crate) struct SharedRuling<N: Num = nacre_exact::Rat> {
    /// The two plane classes, ascending.
    pub(crate) line: (usize, usize),
    /// Which of the two state the ruling as a station of the cylinder's chart — the ones that cut
    /// the cylinder, so one (a tangent or a sectioned partner) or both. Both classes of the pair fold
    /// their own segments on the line onto it (`split_rulings`); the chart gathers every secant
    /// wall through the line into one station (`cyl_chart::stations_of_lines`).
    pub(crate) stated_by: Vec<usize>,
    /// A point of the line, exact: the line is the ruling through it, so a reader needs neither
    /// class's coefficients to say where it is — a sectioned partner has none.
    pub(crate) at: [N; 3],
    /// **For a tangent partner, where its faces lie on the line's `+τ` and `−τ` sides, per solid**
    /// — the [`Tangency`] rows' halves of that class and cylinder, gathered for each wall solid
    /// that has rows (closed pieces in the axis parameter, joined), solid `A` first. One side alone
    /// is that solid's face ending on the line, which the line's station reads as a spoke; both
    /// sides is the face running through it, which has no edge there unless the wall's class draws
    /// the line as a knife — the station reads that off the knife, not off this record. Two solids
    /// are read apart: `A` ending on one side and `B` on the other are two spokes, which their
    /// union would read as one face running through. `None` for a pair of secant or sectioned
    /// partners.
    pub(crate) tangent_halves: Option<Vec<[Pieces<N>; 2]>>,
}

impl<N: WorldNum> SharedRuling<N> {
    /// The vector from the axis of `def` out to the line, square to the axis — the line's
    /// direction across the cylinder, read off [`SharedRuling::at`]. `None` is overflow.
    pub(crate) fn radial(&self, def: &nacre_exact::Cylinder<N>) -> Option<[N; 3]> {
        let w = nacre_exact::vec_sub(&self.at, &def.origin())?;
        nacre_exact::off_axis(&w, &def.dir())
    }

    /// **Whether a point on plane `wx` lies on the line** — the point `line + s·dir` against the
    /// plane through the line with normal `n_x × m`. A plane holding a ruling runs along the axis
    /// `m`, so that normal is not zero, and the two planes meet in the line alone: a point of `wx`
    /// is on it exactly when it is on this plane — and that is so of a point of `wx`'s other
    /// ruling, or of another cylinder, alike. `None` is overflow.
    pub(crate) fn holds(
        &self,
        wx: &[N; 4],
        m: &[N; 3],
        line: &nacre_exact::quad::MeetLine<N>,
        s: &nacre_exact::quad::QuadVal<N>,
    ) -> Option<bool> {
        let n = nacre_exact::cross3(&[wx[0].clone(), wx[1].clone(), wx[2].clone()], m)?;
        let across = nacre_exact::plane_coeffs_at(&n, &self.at)?;
        Some(nacre_exact::quad::plane_side(&across, line, s) == nacre_exact::Orient::Zero)
    }
}

/// **A sectioned class and a grazing class whose meet line is a ruling of the cylinder** — the
/// ruling the sectioned class draws is the line the grazing class touches along. Every class across
/// the axis meets that line in one point with two names — the three-plane one and a root of its
/// pair with the sectioned class — and intervals never prove two names one point; the gate proves
/// it before the two classes' common turn ([`graze_ruling`]) and records it here for the name table
/// (`Aliases::record_graze_line`). [`SharedRuling`] cannot carry it: its point of the line is world
/// rational, and a ruling turned off the quarters about the axis has none.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct GrazeLine<N: Num = nacre_exact::Rat> {
    /// The class that sections the cylinder ([`Silence::Sectioned`]).
    pub(crate) section: usize,
    /// The class touching the cylinder along the line ([`Silence::Grazes`]).
    pub(crate) graze: usize,
    /// The lateral faces' axis spans: a class across the axis meets the line on a face only where
    /// its station falls within one.
    pub(crate) spans: Vec<[N; 2]>,
}

/// **A point of the line a wall tangent to the cylinder `def` touches it along** — the foot of the
/// perpendicular from the axis origin to the wall, the plane's meet with the line along its normal
/// ([`nacre_exact::axis_plane_meet`]). The wall runs along the axis exactly `r` from it (the
/// tangent arm of [`class_meet`]); the point is **rational**, because nothing in
/// `o − ((n·o + d)/(n·n))·n` leaves the field, and the line is that point plus `t·m`. `None` is a
/// coordinate leaving `i128`.
pub(crate) fn tangent_point<N: WorldNum>(
    coeffs: &[N; 4],
    def: &nacre_exact::Cylinder<N>,
) -> Option<[N; 3]> {
    debug_assert!(
        nacre_exact::axis_relation(
            &[coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()],
            &def.dir()
        ) == nacre_exact::AxisRelation::Along
            && nacre_exact::point_plane_clearance(coeffs, &def.origin(), def.r2())
                == nacre_exact::Orient::Zero,
        "a tangent wall runs along the axis exactly r from it"
    );
    nacre_exact::axis_plane_meet(
        coeffs,
        &def.origin(),
        &[coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()],
    )
}

/// The named plane classes other than `wall` that hold `wall`'s tangent line — the line through
/// `at` ([`tangent_point`]) along `axis` — asked by [`plane_holds_ruling`]. The line is the one
/// ruling the wall's plane holds, so the radius is never read.
fn classes_holding_the_line<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    wall: usize,
    at: &[N; 3],
    axis: &[N; 3],
) -> Vec<usize> {
    (0..jd.planes.len())
        .filter(|&k| k != wall)
        .filter(|&k| {
            jd.world_rat(k)
                .is_some_and(|w| plane_holds_ruling(&w, at, axis))
        })
        .collect()
}

/// Build the [`SharedRuling`] record from the gate's own records — see its doc for the
/// population. `None` is arithmetic that could not answer.
fn shared_rulings<N: WorldNum>(
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[WorkingCyl<N>],
    meets: &[Vec<ClassMeet<N>>],
    tangencies: &[Tangency<N>],
) -> Option<Vec<(usize, SharedRuling<N>)>> {
    let mut out = Vec::new();
    for (ci, cyl) in cyls.iter().enumerate() {
        // In class order, so sorted.
        let secants: Vec<usize> = meets[ci]
            .iter()
            .enumerate()
            .filter(|(_, meet)| matches!(meet, ClassMeet::Cuts))
            .map(|(c, _)| c)
            .collect();
        let (o, m, r2) = (cyl.def.origin(), cyl.def.dir(), cyl.def.r2());
        let fps = lateral_pieces(faces, plane_ix, ci);
        let on_a_face = |p: &[N; 3]| ruling_on_a_face(&cyl.def, &fps, p);
        for (i, &s) in secants.iter().enumerate() {
            let ws = jd.world_rat(s)?;
            for &t in &secants[i + 1..] {
                let wt = jd.world_rat(t)?;
                if let nacre_exact::quad::CylinderMeet::OnRuling(line) =
                    nacre_exact::quad::plane_plane_cylinder(&ws, &wt, &o, &m, r2)?
                    && on_a_face(&line.base())?
                {
                    out.push((
                        ci,
                        SharedRuling {
                            line: (s, t),
                            stated_by: vec![s, t],
                            at: line.base(),
                            tangent_halves: None,
                        },
                    ));
                }
            }
        }
        for (t, meet) in meets[ci].iter().enumerate() {
            let ClassMeet::Tangent { holders, at } = meet else {
                continue;
            };
            // The line must lie on a lateral face — of either solid: a wall tangent to its own
            // solid's lateral ends there as that solid's smooth edge, and a plane through the
            // axis of the same solid holding the line makes it a line two classes hold all the same.
            if !ruling_on_a_face(&cyl.def, &fps, at)? {
                continue;
            }
            // A row reads its own wall face alone, so every row of this class on this cylinder —
            // one per wall face and lateral face that touch — is gathered, **per wall solid**:
            // whether a wall ends on the line is a fact about one solid's faces
            // (`cyl_chart::tangent_ends`). Gathered once, for the first line it records.
            let mut halves = None;
            for &s in holders {
                if secants.binary_search(&s).is_ok() {
                    if halves.is_none() {
                        let mut acc: [Option<[Pieces<N>; 2]>; 2] = [None, None];
                        for row in tangencies
                            .iter()
                            .filter(|row| row.wall == t && row.cyl == ci)
                        {
                            let to = acc[row.wall_solid.ix()]
                                .get_or_insert_with(|| [Vec::new(), Vec::new()]);
                            for (to, from) in to.iter_mut().zip(&row.reading.wall) {
                                to.extend(from.iter().cloned());
                            }
                        }
                        let mut per_solid = Vec::new();
                        for [plus, minus] in acc.into_iter().flatten() {
                            per_solid.push([joined(plus)?, joined(minus)?]);
                        }
                        halves = Some(per_solid);
                    }
                    out.push((
                        ci,
                        SharedRuling {
                            line: (s.min(t), s.max(t)),
                            stated_by: vec![s],
                            at: at.clone(),
                            tangent_halves: halves.clone(),
                        },
                    ));
                }
            }
        }
    }
    Some(out)
}

/// Whether the line through `p` along the axis of `def` lies on one of the lateral faces `fps`
/// ([`line_apart`]); `None` is arithmetic that could not say.
fn ruling_on_a_face<N: WorldNum>(
    def: &nacre_exact::Cylinder<N>,
    fps: &[Footprint<N>],
    p: &[N; 3],
) -> Option<bool> {
    let line = Footprint {
        span: None,
        theta: Theta::at_line(p, &def.origin(), &def.dir())?,
    };
    for fp in fps {
        if !line_apart(def, &line, fp)? {
            return Some(true);
        }
    }
    Some(false)
}

/// **Does the named plane `w` hold the line through `at` along `dir`?** — its normal square to the
/// line and the point on it, both exact. Asked by the hinge proof of a cutting class
/// ([`hinge_ruling`]), by the gate of the classes holding a tangent wall's line
/// ([`classes_holding_the_line`]), and by the alias table's seed of every class a recorded line lies
/// on (`Aliases::record_shared_ruling`).
pub(crate) fn plane_holds_ruling<N: WorldNum>(w: &[N; 4], at: &[N; 3], dir: &[N; 3]) -> bool {
    nacre_exact::dot_sign(&[w[0].clone(), w[1].clone(), w[2].clone()], dir)
        == nacre_exact::Orient::Zero
        && nacre_exact::point_side(w, at) == nacre_exact::Orient::Zero
}

/// **The ruling a sectioned class `c` shares with the cutting class `x`, as a proof** — `c`'s
/// plane holds the line its chain turns it about ([`Model::plane_hinge`]), and that line lies on
/// `x`'s plane and on the cylinder `def`: then `c ∩ x` is that ruling. `None` where any of it is
/// not shown.
fn hinge_ruling<N: WorldNum>(
    model: &Model,
    jd: &Judge<'_, WorkingPlane<N>>,
    c: usize,
    x: usize,
    def: &nacre_exact::Cylinder<N>,
) -> Option<[N; 3]> {
    use nacre_exact::Orient::Zero;
    let (p, d) = model.plane_hinge(jd.planes[c].surf)?;
    let (p, d) = (p.map(N::of_rat), d.map(N::of_rat));
    let w = jd.world_rat(x)?;
    let (o, m) = (def.origin(), def.dir());
    let along = nacre_exact::parallel(&d, &m);
    let on_x = plane_holds_ruling(&w, &p, &d);
    let on_cyl = nacre_exact::quad::cylinder_radial_side(&p, &o, &m, def.r2()) == Zero;
    (along && on_x && on_cyl).then_some(p)
}

/// **Does every face on plane class `c` provably miss this cylinder?** — the boundary question
/// [`cylinder_gate`]'s wall rule asks of a class whose plane touches the cylinder, and of one within
/// the radius of a cylinder no lateral face of which has a stated span. A plane that cuts a stated
/// lateral is not asked about.
///
/// `Err` is the honest "could not decide exactly"; `Ok(false)` means some face was not shown to
/// clear: against a tangent plane, rows ([`tangency_rows`]). A face that could not be read refuses the
/// class only where no other settles it, so the order of the operands does not say which: the rows read
/// the face again where it can meet the other solid, and carry its refusal.
///
/// **No table is built for this.** The scan runs only on such a class —
/// rare — so walking the face rows there costs nothing on the common path and allocates nothing.
/// A per-class face table computed for every boolean would be built for everyone and read by
/// almost no one. The `spans` this takes is held to the same rule: the caller builds it on first
/// use, not per cylinder — measured with it eager, an ordinary cut over a 16-bore plate builds it
/// 16 times and reads it **zero** times.
#[allow(clippy::too_many_arguments)]
fn wall_faces_clear<N: WorldNum>(
    paid: &PaidVertices,
    model: &Model,
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    c: usize,
    coeffs: &[N; 4],
    o: &[N; 3],
    m: &[N; 3],
    r2: &N::Square,
    spans: &[[N; 2]],
) -> Result<bool, BoolError> {
    let mut seen = 0usize;
    let mut unread = None;
    for (i, row) in faces.iter().enumerate() {
        let (ClassIx::Plane(k), FaceRow::Plane(fi)) = (plane_ix[i], row) else {
            continue;
        };
        if k != c {
            continue;
        }
        let fh = fi.face.expect("collect_planes yields real faces");
        seen += 1;
        match face_clears_footprint(paid, model, model.face(fh), coeffs, o, m, r2, spans) {
            Ok(true) => {}
            Ok(false) => return Ok(false),
            Err(e) => unread = unread.or(Some(e)),
        }
    }
    // A class exists because faces made it, so finding none is the class table and the face rows
    // disagreeing rather than an input — and "every one of no faces clears" is a pass this must
    // not hand out by default.
    if seen == 0 {
        return Err(reject(RejectReason::CylinderStagesDisagree));
    }
    unread.map_or(Ok(true), Err)
}

/// **A wall plane exactly `r` from a cylinder's axis, and everything a verdict needs about it.**
///
/// **A tangency is a graze, not a crossing**: it earns no cut ([`CylRecord::Cuts`]), for the
/// reason [`class_meet`] gives where it asks for the rows. [`WorkingCyl::draws_rulings`] also takes a
/// class that sections the cylinder, `Silence::Sectioned`, whose premise is the same «within the
/// radius» inequality — read exactly before the class's turn where it turns about the axis, on the
/// interval road otherwise. A class with no world statement that touches the cylinder is no cut
/// either: it grazes (`Silence::Grazes`).
///
/// What such a plane can still do is **pinch the result**: near the tangent line the material
/// splits into four regions — the lens inside the cylinder, a wedge between the parabola and the
/// plane on each side of the line, and the far half-space — and whether the kept ones hang together
/// is a question only [`crate::draft::keep`] can answer. So this is a *record*, not a verdict: the
/// gate states the geometry, the operation decides, and the gate refuses a row it could not read
/// ([`RowDraft`]) — the verdict and the chart receive only [`TangentReading`]s.
///
/// **A row is about a lateral *face*, not its surface.** A half cylinder's surface is tangent to
/// a wall on the side the face does not have, where nothing touches: a row there made the verdict
/// convict a result that does not touch itself (census `arcprofile slot fuse`, a slot fused with a
/// box tangent to its half-circle end's circle on the missing side). So a row is written only for
/// a lateral face that lies on the line, and only for a wall face that meets the line **within
/// that lateral face's own stretches of it** ([`line_runs_through_face`] over each stretch the face
/// covers on either side, `lateral_sides_on_ruling`; where the face cannot be read there, its
/// angular extent stands in ([`line_apart`], the question [`SharedRuling`] asks), the wider
/// answer). A wall face that reaches the line only through a notch or a hole of its own, or only
/// where a window in the lateral leaves the line bare, or only above or below this lateral,
/// touches nothing here and writes no row, as a face that clears the footprint writes none: the
/// line is still recorded, class by class, for the shared rulings. So on a surface with two
/// lateral faces — the lower holding a half turn, the upper the other half — a wall touching the
/// lower's height on the upper's side writes no row for the upper (no built shape has two such
/// faces yet).
#[derive(Clone, Debug)]
pub(crate) struct TangencyRow<R> {
    /// The plane class the wall face lies on.
    pub(crate) wall: usize,
    /// The cylinder class the lateral face lies on.
    pub(crate) cyl: usize,
    pub(crate) wall_solid: SolidSide,
    pub(crate) cyl_solid: SolidSide,
    /// `+1` material inside the cylinder (a boss), `-1` outside (a bore) — the lateral face's own
    /// [`CylFaceInfo::orient_sign`].
    pub(crate) cyl_orient: i8,
    /// What the row read on the line — a [`TangentReading`] on every row past the gate.
    pub(crate) reading: R,
}

/// A tangency row whose line was read, which is every row past the gate.
pub(crate) type Tangency<N = nacre_exact::Rat> = TangencyRow<TangentReading<N>>;

/// **A tangency row as [`tangency_rows`] writes it: read, or refused by the first cause that
/// stopped it** — a wall face the footprint reader could not read (the very refusal
/// [`wall_faces_clear`] raises for it), width ([`RejectReason::WitnessNotRational`]), a facing the
/// judge could not separate (its own name), or the sides of the line its faces lie on (placed at
/// the witness). The gate refuses the first such row before anything reads a row's reading
/// ([`RowDraft::stated`] in [`cylinder_gate`]): no default is safe — a face read on a side of the
/// line it does not lie on convicts a touch that is not there, and one left out passes a pinch
/// nothing else sees.
type RowDraft<N = nacre_exact::Rat> = TangencyRow<Result<TangentReading<N>, BoolError>>;

impl<N: WorldNum> RowDraft<N> {
    /// The row the verdict reads, or the refusal that says why it could not be read.
    fn stated(self) -> Result<Tangency<N>, BoolError> {
        let Self {
            wall,
            cyl,
            wall_solid,
            cyl_solid,
            cyl_orient,
            reading,
        } = self;
        Ok(TangencyRow {
            wall,
            cyl,
            wall_solid,
            cyl_solid,
            cyl_orient,
            reading: reading?,
        })
    }
}

/// **What a tangency row read on its line** — every field stated; a row with any of them unread
/// is a refused [`RowDraft`].
#[derive(Clone, Debug)]
pub(crate) struct TangentReading<N: Num = nacre_exact::Rat> {
    /// Is the cylinder's side of the wall plane the wall **face**'s material side? Read from that
    /// face's own facing against the class ([`face_facing`]), not from the class frame alone — one
    /// class can carry faces of both operands with opposite material sides.
    pub(crate) lens_in_wall_solid: bool,
    /// **Where this wall face lies on the line's `+τ` side and on its `−τ` side** — `τ = m × r` the
    /// lateral's `+θ` tangent at the line, `r` from the axis out to it; closed pieces in the axis
    /// parameter, over this row's lateral's stretches ([`line_runs_through_face`]).
    pub(crate) wall: [Pieces<N>; 2],
    /// **Where this lateral face lies on the line's `+τ` side and on its `−τ` side**
    /// ([`lateral_sides_on_ruling`]).
    pub(crate) lateral: [Pieces<N>; 2],
    /// The tangency point — `RejectWhere`'s doc asks for a witness that is actually there: the
    /// piece [`row_witness`] picks, at its middle, or at its stretch's middle where its ends are
    /// irrational.
    pub(crate) witness: Point3,
}

/// Closed pieces of the tangent line, in the axis parameter.
pub(crate) type Pieces<N = nacre_exact::Rat> = Vec<[nacre_exact::QuadVal<N>; 2]>;

/// **Why part of a tangency row could not be read** — a wall face the footprint reading could not
/// read, by that very refusal (the same value whichever row reaches it), or a cause this row's own
/// reading met, which the row places at its witness when it has one.
#[derive(Clone, Copy)]
enum RowFail {
    Unread(BoolError),
    At(RejectReason),
}

impl RowFail {
    fn raise(&self, at: Option<Point3>) -> BoolError {
        match (self, at) {
            (Self::Unread(e), _) => *e,
            (Self::At(reason), Some(p)) => crate::reject_at(*reason, crate::RejectWhere::Point(p)),
            (Self::At(reason), None) => reject(*reason),
        }
    }
}

/// One lateral face as [`tangency_rows`] reads it against the tangent line.
struct LateralOnLine<'a, N: Num = nacre_exact::Rat> {
    /// Its row in the face table.
    ix: usize,
    cf: &'a CylFaceInfo<N>,
    /// Where it lies on the line's two sides.
    sides: Result<[Pieces<N>; 2], RejectReason>,
    /// The stretches of the line it lies on: what the two sides cover, else the face's axial span.
    stretches: Result<Pieces<N>, RejectReason>,
}

/// **The rows a tangent `(class, cylinder)` pair writes** — one per (wall face, lateral face) pair
/// whose lateral face lies on the line ([`Tangency`]'s doc says how that is read) and whose wall
/// face did not clear the footprint. A face that *did* clear cannot reach the tangent line, so it
/// contributes nothing; that is why collecting here neither widens nor narrows the rule.
///
/// **This walk cannot fail.** [`wall_faces_clear`] stops at its first non-clearing face, and raises
/// a shape it cannot read only where no face settles the class; a raise propagated from the middle of this walk would
/// outrank the gate's other refusals by the order the faces happen to be in. Every failure here
/// becomes the row's refusal instead ([`RowDraft`]), by its cause's name (the module's rule: width,
/// a statement the world does not hold, a shape the road cannot spell, a judgement that did not
/// separate), and the gate raises the first such row's after its other questions, before the first
/// reader of a row's reading. A row reads its own wall face and its own lateral face, so a face that
/// could not be read refuses by its own row. Measured: of every row the suite, the census, the
/// ignored sweep and kit write, none carries a cause but an unread face. Each cause's name, its place and their order are locked on
/// edited tables (`a_tangency_row_refuses_by_its_first_cause`), the producers' names where they are
/// produced; the width of the joins and of the witness's point is not.
#[allow(clippy::too_many_arguments)]
fn tangency_rows<N: WorldNum>(
    paid: &PaidVertices,
    model: &Model,
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    n_a: usize,
    c: usize,
    ci: usize,
    coeffs: &[N; 4],
    at: &[N; 3],
    def: &nacre_exact::Cylinder<N>,
    cyl_solids: [bool; 2],
    jd: &Judge<'_, WorkingPlane<N>>,
    through: &mut Vec<LateralThrough<N>>,
) -> Vec<RowDraft<N>> {
    let (o, m, r2) = (def.origin(), def.dir(), def.r2());
    let side_of = |i: usize| SolidSide::of_row(i, n_a);
    // Which side of the wall plane the cylinder is on — the lens' side. A tangency puts the
    // whole cylinder on one side, and `0` would mean the axis lies *in* the plane, which needs
    // `r = 0`; `CylinderRat` refuses that at construction (`NonPositiveRadius`, "positive by
    // construction"). Filtered anyway rather than assumed: a `Some(0)` here would compare unequal
    // to every material side and hand the verdict a silent `false`, and this file's own rule is
    // that an answer it cannot state refuses the row, never a default. The sign is the
    // class's world name's own, the frame `mat_side` below is read in.
    let lens_side = jd.planes[c]
        .world
        .as_ref()
        .ok()
        .map(|w| N::name_side(&w.name, &o).signum())
        .filter(|&s| s != 0);
    // Built **once**, not once per face (the rule `wall_faces_clear`'s doc gives).
    let spans = lateral_spans(faces, plane_ix, ci);
    // The lateral faces of this cylinder (`LateralOnLine`), read once per pair: where each lies
    // on the tangent line depends on the line and the lateral, not on the wall face. A face whose
    // sides could not be read keeps its bounding rectangle, and its row refuses by that cause.
    let laterals: Vec<LateralOnLine<'_, N>> = lateral_rows(faces, plane_ix, ci)
        .map(|(i, cf)| {
            let sides = (|| {
                let unread = RejectReason::CylinderGateUndecided;
                let fh = cf.face.ok_or(unread)?;
                let own = cf.stated.as_ref().ok_or(unread)?;
                lateral_sides_on_ruling(model, model.face(fh), def, own, at)
            })();
            let stretches = match &sides {
                Ok([ccw, cw]) => cover_of(ccw, cw).ok_or(RejectReason::WitnessNotRational),
                Err(e) => cf
                    .stretch
                    .clone()
                    .map(|whole| vec![whole.map(nacre_exact::QuadVal::plain)])
                    .ok_or(*e),
            };
            LateralOnLine {
                ix: i,
                cf,
                sides,
                stretches,
            }
        })
        .collect();
    // **Every wall face's footprint reading, once** — read by the face's own rows (`unread` below).
    // Indexed by face row; `Some` exactly on the faces the row loop below walks — the class's wall
    // faces that can meet a lateral face of another solid here (`across`).
    let footprint: Vec<Option<Result<bool, BoolError>>> = faces
        .iter()
        .enumerate()
        .map(|(j, row)| {
            let (ClassIx::Plane(kj), FaceRow::Plane(fj)) = (plane_ix[j], row) else {
                return None;
            };
            // **Same-solid pairs write no row** (a valid solid's faces do not meet — the pair
            // loop's premise). A wall tangent to its own solid's cylinder is that solid's smooth
            // edge — a fillet — not a contact between operands, and where the solid's two halves
            // are half of a stretch the verdict reads, the other solid holds the other two, so the
            // rows across the solids say all four. So a wall face is read only where the cylinder
            // carries a lateral face of the other solid.
            if kj != c || !across(side_of(j).bit(), cyl_solids) {
                return None;
            }
            let fh = fj.face.expect("collect_planes yields real faces");
            let got =
                face_clears_footprint(paid, model, model.face(fh), coeffs, &o, &m, r2, &spans);
            #[cfg(feature = "tangency-trace")]
            if got.is_err() {
                let f = model.face(fh);
                let arcs = f
                    .outer
                    .half_edges
                    .iter()
                    .filter(|he| match &model.edge_curve(he.edge) {
                        nacre_geom::Curve::Line(_) => false,
                        nacre_geom::Curve::Ellipse(_) | nacre_geom::Curve::PairArc(_) => true,
                    })
                    .count();
                #[allow(clippy::print_stderr)]
                {
                    eprintln!(
                        "TFACE unread edges={} arcs={} holes={}",
                        f.outer.half_edges.len(),
                        arcs,
                        f.inner.len()
                    );
                }
            }
            Some(got)
        })
        .collect();
    let mut out = Vec::new();
    for (fi_ix, row) in faces.iter().enumerate() {
        let (Some(read), FaceRow::Plane(fi)) = (footprint[fi_ix], row) else {
            continue;
        };
        let fh = fi.face.expect("collect_planes yields real faces");
        // **A face this could not read is «unknown», not «innocent».** Folded to «did not clear»,
        // it would write a row whose pieces beside the line were **never computed**, and a row
        // without them leaves its stretch unasked. So the row carries the face's own refusal — the name
        // `wall_faces_clear` raises for such a face (this function's doc says why the order of
        // the class's faces does not change it).
        let (cleared, unread) = match read {
            Ok(cleared) => (cleared, None),
            Err(e) => (false, Some(e)),
        };
        if cleared {
            continue; // a face that clears the footprint cannot reach the tangent line
        }
        // **The wall face's material side**, w.r.t. the class's coefficients: material lies
        // opposite the outward, which runs `f` against the class root's outward
        // ([`face_facing`] — the tiers the class merge itself stands on), and
        // [`Judge::outward_fix`] carries the root's outward to the name's frame. One reading for
        // every face of the class, named or not; a facing the judge could not separate refuses
        // the row by that judgement's name ([`crate::abstention_reason`]) — carried on the
        // row rather than noted ([`face_facing_noted`]), since the row raises it itself. Read
        // once per face, and only for a face that writes a row.
        let mut mat_side: Option<Result<i8, RejectReason>> = None;
        let mut read_mat_side = || {
            *mat_side.get_or_insert_with(|| {
                // An outcome with no abstention name (`Sign(Zero)`, `Coincident` —
                // `normals_agree_judge` reports no gap that could give one) states no facing
                // either, and is the gate's own undecided.
                let f = face_facing(jd, faces, fi_ix, c).map_err(|outcome| {
                    crate::abstention_reason(&outcome)
                        .unwrap_or(RejectReason::CylinderGateUndecided)
                })?;
                let fix = jd
                    .outward_fix(c)
                    .ok_or(RejectReason::CylinderGateUndecided)?;
                Ok(-f * fix)
            })
        };
        for LateralOnLine {
            ix: cy_ix,
            cf,
            sides: lateral,
            stretches,
        } in &laterals
        {
            // A wall and a lateral of one solid that both run through the line are that operand's
            // own pinch, no valid input; that both end on it are its edge there, and the rows across
            // the solids read both halves (above).
            if !across(side_of(fi_ix).bit(), side_of(*cy_ix).bit()) {
                continue;
            }
            // The line must lie on this lateral **face** (`Tangency`'s doc): read off the
            // face's stretches of the line when it could be, else off its angular extent. `None`
            // (arithmetic) keeps the row, refused for its width.
            let on_face = match (lateral, stretches) {
                (Ok(_), Ok(c)) => Some(!c.is_empty()),
                _ => Theta::at_line(at, &o, &m).and_then(|theta| {
                    let line = Footprint { span: None, theta };
                    Some(!line_apart(def, &line, &cf.footprint)?)
                }),
            };
            if on_face == Some(false) {
                #[cfg(feature = "tangency-trace")]
                #[allow(clippy::print_stderr)]
                {
                    eprintln!("TSKIP off the lateral face");
                }
                continue;
            }
            // **Per lateral, over that lateral's own stretches of the line** (`Tangency`'s
            // doc). A face the clearance road could not read is not asked again: it keeps the row,
            // carrying its refusal, and reads as a contact through the interior — dropped here,
            // that refusal would vanish with it (`line_runs_through_face`); and so does a row any
            // stretch of which could not be read.
            let per_stretch = (|| -> Result<Vec<_>, RowFail> {
                if let Some(e) = &unread {
                    return Err(RowFail::Unread(*e));
                }
                let stretches = stretches.as_ref().map_err(|&e| RowFail::At(e))?;
                stretches
                    .iter()
                    .map(|sp| {
                        line_runs_through_face(
                            paid,
                            model,
                            model.face(fh),
                            coeffs,
                            at,
                            &m,
                            sp.clone(),
                        )
                        .map(|c| (sp.clone(), c))
                        .map_err(RowFail::At)
                    })
                    .collect()
            })();
            // The row's witness piece, or why the line's contact could not be read. A contact
            // that was read and holds no piece is a wall face that does not reach the line on
            // this lateral, and writes no row.
            let chosen = match per_stretch.as_deref() {
                Ok(v) => match row_witness(v) {
                    Some(piece) => Ok(piece),
                    None => {
                        #[cfg(feature = "tangency-trace")]
                        #[allow(clippy::print_stderr)]
                        {
                            eprintln!("TSKIP the wall face does not reach the line on the lateral");
                        }
                        continue;
                    }
                },
                Err(fail) => Err(*fail),
            };
            // The two faces' own pieces on each side of the line. A sibling face's pieces are its
            // own row's: what the faces make together is read off the rows
            // (`assembly::tangent_stretches`).
            let cyl_solid = side_of(*cy_ix);
            type Sides<N> = [Pieces<N>; 2];
            let sides = (|| -> Result<(Sides<N>, Sides<N>), RowFail> {
                let mut wall: Sides<N> = [Vec::new(), Vec::new()];
                for (_, c) in per_stretch.as_ref().map_err(|e| *e)? {
                    for (piece, on) in c.contact.iter().zip(&c.sides) {
                        for (to, &here) in wall.iter_mut().zip(on) {
                            if here {
                                to.push(piece.clone());
                            }
                        }
                    }
                }
                let lateral = lateral.as_ref().map_err(|&e| RowFail::At(e))?;
                Ok((wall, lateral.clone()))
            })();
            // The witness: its piece's middle, else its stretch's. With no piece the line's contact
            // was not read, and with no stretch either, that failure is why there is no witness.
            let witness = (|| -> Result<Point3, RowFail> {
                let width = || RowFail::At(RejectReason::WitnessNotRational);
                let span = match &chosen {
                    Ok((sp, _)) => sp.clone(),
                    Err(fail) => cf
                        .stretch
                        .clone()
                        .ok_or(*fail)?
                        .map(nacre_exact::QuadVal::plain),
                };
                let mid = match chosen.as_ref().ok().and_then(|(_, mid)| mid.clone()) {
                    Some(v) => v,
                    None => rational_inside(&span).ok_or_else(width)?,
                };
                let step = nacre_exact::vec_scale(&m, &mid).ok_or_else(width)?;
                let p = nacre_exact::vec_add(at, &step).ok_or_else(width)?;
                Ok(Point3::from_array(p.map(|x| x.to_f64())))
            })();
            let mat_side = read_mat_side();
            #[cfg(feature = "tangency-trace")]
            #[allow(clippy::print_stderr)]
            {
                eprintln!(
                    "TROW runs_through={} wall_pieces={:?}",
                    per_stretch
                        .as_ref()
                        .map_or(true, |v| v.iter().any(|(_, c)| c.runs_through())),
                    sides
                        .as_ref()
                        .ok()
                        .map(|(wall, _)| wall.each_ref().map(Vec::len)),
                );
            }
            // **The row's reading, or its refusal — the first thing that stopped it, by its own
            // name**, in this order: the face unread, the line on the lateral (width — with the line's
            // own direction the reach reads no span: `lateral_reach`), the lens' side, the material
            // side, the witness, and the sides of the line the two faces lie on — placed at the
            // witness, as every refusal of a stated row is.
            let reading = (|| -> Result<TangentReading<N>, BoolError> {
                if let Some(e) = unread {
                    return Err(e);
                }
                if on_face.is_none() {
                    return Err(reject(RejectReason::WitnessNotRational));
                }
                let lens = lens_side.ok_or_else(|| reject(RejectReason::CylinderGateUndecided))?;
                let mat = mat_side.or_reject()?;
                let witness = witness.map_err(|fail| fail.raise(None))?;
                let ([plus_w, minus_w], lateral) =
                    sides.map_err(|fail| fail.raise(Some(witness)))?;
                // `w = n × m` and `τ = m × r`; the line's foot is `o − q·n` with
                // `q = (n·o + d)/|n|²`, so `r = −q·n` and `τ = q·w`: `+w` is `+τ` exactly where the
                // axis lies on the plane's positive side — the lens' side.
                let wall = if lens > 0 {
                    [plus_w, minus_w]
                } else {
                    [minus_w, plus_w]
                };
                Ok(TangentReading {
                    lens_in_wall_solid: lens == mat,
                    wall,
                    lateral,
                    witness,
                })
            })();
            out.push(TangencyRow {
                wall: c,
                cyl: ci,
                wall_solid: side_of(fi_ix),
                cyl_solid,
                cyl_orient: cf.orient_sign,
                reading,
            });
        }
    }
    // **Where each lateral face runs through the line** — written where the pair writes a row, for
    // every lateral face on the cylinder (both operands): the operation may part the material
    // here, and the wall's class then draws the line as a knife over these stretches
    // ([`WorkingCyl::through`]).
    if !out.is_empty() {
        for l in &laterals {
            let read =
                l.sides.as_ref().map_err(|&e| e).and_then(|[ccw, cw]| {
                    meet_unions(ccw, cw).ok_or(RejectReason::WitnessNotRational)
                });
            through.push(LateralThrough {
                wall: c,
                face: l.ix,
                read,
            });
        }
    }
    out
}

/// **What of the line a lateral face lies on**, from the pieces it covers on each side: their union,
/// without a piece of no length, where the face comes to the line at one point.
fn cover_of<N: WorldNum>(ccw: &Pieces<N>, cw: &Pieces<N>) -> Option<Pieces<N>> {
    let all = joined(ccw.iter().chain(cw).cloned().collect())?;
    let mut out = Vec::with_capacity(all.len());
    for p in all {
        if p[0].cmp_value(&p[1])?.is_lt() {
            out.push(p);
        }
    }
    Some(out)
}

/// A rational strictly between a stretch's ends: its middle where they are rational.
fn rational_inside<N: WorldNum>([lo, hi]: &[nacre_exact::QuadVal<N>; 2]) -> Option<N> {
    match (N::quad_num(lo), N::quad_num(hi)) {
        (Some(a), Some(b)) => a
            .checked_add(&b)?
            .checked_mul(&N::of_rat(nacre_exact::Rat::new(1, 2)?)),
        _ => nacre_exact::NumDef::rational_between(&lo.into(), &hi.into()).map(N::of_rat),
    }
}

/// **What the tangent line meets of one wall face, over one lateral face's axis span** — the
/// answer [`line_runs_through_face`] gives when it could read the face.
#[derive(Clone, Debug)]
struct LineContact<N: Num = nacre_exact::Rat> {
    /// **Where** the closed face meets the open stretch in positive length — the closed pieces
    /// `[lo, hi]` of the line, in the axis parameter, through the interior or along the boundary
    /// alike.
    contact: Vec<[nacre_exact::QuadVal<N>; 2]>,
    /// Beside each piece of `contact`, whether the face lies on the line's `+w` side and on its
    /// `−w` side there (`w = n × m`, the direction across the line in the face's plane): both is
    /// the line running through the face's interior, one is the line along its boundary.
    sides: Vec<[bool; 2]>,
}

impl<N: WorldNum> LineContact<N> {
    /// The line runs through the face's **interior** over positive length.
    #[cfg(any(test, feature = "tangency-trace"))]
    fn runs_through(&self) -> bool {
        self.sides.iter().any(|s| s[0] && s[1])
    }
}

/// **The row's witness** — over the row's stretches in order, the first piece the line runs
/// through, else the first piece it meets: that piece's stretch, and its middle when its ends are
/// rational. `None` where no piece meets the line.
fn row_witness<N: WorldNum>(
    per_stretch: &[([nacre_exact::QuadVal<N>; 2], LineContact<N>)],
) -> Option<([nacre_exact::QuadVal<N>; 2], Option<N>)> {
    let pieces = || {
        per_stretch
            .iter()
            .flat_map(|(sp, c)| c.contact.iter().zip(&c.sides).map(move |(p, s)| (sp, p, s)))
    };
    let (sp, [lo, hi], _) = pieces()
        .find(|(_, _, s)| s[0] && s[1])
        .or_else(|| pieces().next())?;
    let mid = N::quad_num(lo).zip(N::quad_num(hi)).and_then(|(a, b)| {
        a.checked_add(&b)?
            .checked_mul(&N::of_rat(nacre_exact::Rat::new(1, 2)?))
    });
    Some((sp.clone(), mid))
}

/// **`(∪a) ∩ (∪b)`** for closed pieces of the line, as sorted disjoint pieces of positive length —
/// `None` where two ends could not be compared.
fn meet_unions<N: WorldNum>(
    a: &[[nacre_exact::QuadVal<N>; 2]],
    b: &[[nacre_exact::QuadVal<N>; 2]],
) -> Option<Vec<[nacre_exact::QuadVal<N>; 2]>> {
    use core::cmp::Ordering;
    let mut met: Vec<[nacre_exact::QuadVal<N>; 2]> = Vec::new();
    for x in a {
        for y in b {
            let lo = if x[0].cmp_value(&y[0])? == Ordering::Less {
                &y[0]
            } else {
                &x[0]
            };
            let hi = if x[1].cmp_value(&y[1])? == Ordering::Less {
                &x[1]
            } else {
                &y[1]
            };
            if lo.cmp_value(hi)? == Ordering::Less {
                met.push([lo.clone(), hi.clone()]);
            }
        }
    }
    joined(met)
}

/// **Closed pieces of the line, sorted by the lower end with overlapping and touching pieces
/// joined** — `None` where two ends could not be compared.
fn joined<N: WorldNum>(
    met: Vec<[nacre_exact::QuadVal<N>; 2]>,
) -> Option<Vec<[nacre_exact::QuadVal<N>; 2]>> {
    joined_by(met, nacre_exact::QuadVal::cmp_value)
}

/// **In ascending order**, equal ones as they came — `None` where two could not be compared.
pub(super) fn in_order<T>(
    items: Vec<T>,
    cmp: impl Fn(&T, &T) -> Option<core::cmp::Ordering>,
) -> Option<Vec<T>> {
    let mut sorted: Vec<T> = Vec::with_capacity(items.len());
    for p in items {
        let mut at = sorted.len();
        for (i, q) in sorted.iter().enumerate() {
            if cmp(&p, q)?.is_lt() {
                at = i;
                break;
            }
        }
        sorted.insert(at, p);
    }
    Some(sorted)
}

fn joined_by<T: Clone>(
    met: Vec<[T; 2]>,
    cmp: impl Fn(&T, &T) -> Option<core::cmp::Ordering>,
) -> Option<Vec<[T; 2]>> {
    use core::cmp::Ordering;
    let sorted = in_order(met, |p, q| cmp(&p[0], &q[0]))?;
    let mut out: Vec<[T; 2]> = Vec::with_capacity(sorted.len());
    for p in sorted {
        match out.last_mut() {
            Some(last) if cmp(&p[0], &last[1])? != Ordering::Greater => {
                if cmp(&last[1], &p[1])? == Ordering::Less {
                    last[1] = p[1].clone();
                }
            }
            _ => out.push(p),
        }
    }
    Some(out)
}

/// **Does the union of `union` cover every piece of `pieces`?** — closed pieces of one line, the
/// union [`joined`] and each piece inside one of its pieces. `None` where two ends cannot be
/// compared and the answer hangs on them.
pub(crate) fn pieces_cover<N: WorldNum>(
    union: Vec<[crate::planes::AxisParam<N>; 2]>,
    pieces: &[[nacre_exact::QuadVal<N>; 2]],
) -> Option<bool> {
    use crate::planes::AxisParam;
    use core::cmp::Ordering;
    let union = joined_by(union, AxisParam::cmp_value)?;
    let at_most = |a: &AxisParam<N>, b: &AxisParam<N>| a.cmp_value(b).map(Ordering::is_le);
    let mut open = false;
    for [lo, hi] in pieces {
        let (lo, hi) = (lo.clone().into(), hi.clone().into());
        let inside = |[a, b]: &[AxisParam<N>; 2]| match (at_most(a, &lo), at_most(&hi, b)) {
            (Some(true), Some(true)) => Some(true),
            (Some(false), _) | (_, Some(false)) => Some(false),
            _ => None,
        };
        let answers: Vec<Option<bool>> = union.iter().map(inside).collect();
        if answers.contains(&Some(true)) {
            continue;
        }
        if !answers.contains(&None) {
            return Some(false);
        }
        open = true;
    }
    (!open).then_some(true)
}

/// How one loop of the wall face meets the tangent line.
enum LoopOnLine<N: Num = nacre_exact::Rat> {
    /// The loop's pieces all lie strictly on one side: its region meets the line nowhere.
    Clear,
    /// Where its boundary changes sides of the line.
    Changes(Vec<SideChange<N>>),
}

/// **Where a loop's boundary changes sides of the tangent line** — once, exactly at a point, or an
/// odd or even number of times somewhere in a proven range.
#[derive(Clone, Copy, Debug)]
struct SideChange<N: Num = nacre_exact::Rat> {
    /// Per half-open reading — `[0]` counts a piece on the line as below it, `[1]` as above —
    /// whether the boundary changes sides an odd number of times here.
    odd: [bool; 2],
    /// The closed range of the line holding those changes, in the axis parameter: `[v, v]` for an
    /// exact one, `None` where nothing bounds them.
    at: Option<[nacre_exact::QuadVal<N>; 2]>,
    /// Why they are not placed exactly; `None` for an exact change.
    cause: Option<RejectReason>,
}

impl<N: WorldNum> SideChange<N> {
    fn exact(v: nacre_exact::QuadVal<N>, odd: [bool; 2]) -> Self {
        Self {
            odd,
            at: Some([v.clone(), v]),
            cause: None,
        }
    }
}

/// **Where does the tangent line run through a face whose plane holds it, over one stretch of the
/// line a lateral face covers, and on which side of it does the face lie?** — of the wall face, a
/// row's contact ([`TangentReading::wall`]).
///
/// The line is `foot + v·m` (`foot` is the perpendicular foot from the axis origin onto the wall,
/// so `v` is the axis parameter itself — the scale the span is in), and the question is about the
/// **open** stretch `span[0] < v < span[1]`: the lateral face is there, and a row reads each of the
/// face's stretches in turn. `coeffs` are the face's own plane's, and `foot` lies on it.
///
/// **The line is a strip of width zero.** A piece's side is asked as the strip test asks it
/// ([`Corner::strip_side`]), about `foot` at radius `0`: the strip a radius-`0`
/// cylinder on the line cuts from any plane holding the line is the line itself. The wall's own
/// strip about the axis is that line already — its plane is `r` from the axis, so the half-width is
/// `0` — so the wall reads as it does about the axis; a secant plane holding the line cuts a strip
/// of positive width about the axis, of which the line is one edge, and only the radius-`0` strip
/// reads it.
///
/// **It is point-in-region with the line itself as the ray.** Every loop — the outer and every
/// hole — is read through [`corner_of`] (each half-edge's piece) and [`start_corner`] (the point it
/// starts at), and the parity of the boundary's changes of side below a point says whether the
/// point is in that loop's region; the face's region is inside the outer and outside every hole.
/// **A point of the line counts once where the boundary is on different sides of the line just
/// before and just after it**, under the one half-open rule the ring walks read
/// ([`nacre_geom::intersect::ray_straddle`]): a piece *on* the line is «not above». Asked twice —
/// once as is, once with the sides swapped — it reads the face along the line pushed off to either
/// side, and a stretch is **interior** exactly when both readings put it inside: a face that ends
/// on the line along an edge, or meets it at one corner, is inside on one side only. The
/// arrangement's own sweep (`trace_transversal_face`) answers the same kind of question, but
/// `planes` sits below the engine and runs before it. A corner known only as a box
/// ([`Corner::Bounded`]) has a side only where its box is clear of the line: it is never «on» it.
///
/// **Each piece places its own changes of side.** A straight step changes at most once, where its
/// carrier meets the line — placed from one end and the step's direction (the edge's two ends when
/// both are rational, else its carrier pair, `Edge::surfaces`: a plane neighbour's meet with the
/// wall, a cylinder neighbour's ruling), linear in the end's coordinates, so a pierce corner's
/// value keeps its own one radical. An arc changes at its circle's roots on the line that lie on
/// it — `v ± h` in the circle's own radical, a whole circle being an arc with no ends — except
/// where the circle only touches the line, and at an end on the line exactly when the arc beside
/// that end is above. Roots of different circles are only compared, never combined, and
/// [`nacre_exact::quad::QuadVal::cmp_value`] compares across radicals.
///
/// **A piece it cannot place still has a parity, and a range.** Under the half-open rule a piece
/// changes sides an odd number of times exactly when its two ends' states — above, or not — differ:
/// so a step whose crossing has no exact value (a neighbour with no world statement, a box at an
/// end) and an arc the round reader cannot spell (irrational ends) count by their ends' states,
/// somewhere in a range proven to hold the change — the crossing bounded through the two ends'
/// boxes, the arc's circle's disk. Where an end's own side is not proven (a box across the line),
/// the pieces up to the next proven end count together, by those two ends. A stretch is decided
/// where no such range reaches into it, by the changes wholly below it; a loop is clear of the line
/// only where every piece is, an arc unspelled standing as its disk. The face is read in three
/// values — inside the outer, outside every hole, a loop proven to leave the stretch out deciding
/// it whatever another leaves open — and a stretch left open in either reading is not read.
///
/// `Err` is «could not read the face», by its cause, as the gate names everything it forms: a
/// stretch of the span left open refuses by the cause of the piece whose range reaches into it — a
/// piece [`corner_of`] cannot read by [`CornerFail::reason_on`] (the very name
/// [`face_clears_footprint`] gives it), a boxed corner by [`Corner::refusal`], a neighbour whose
/// statement it cannot read by [`world_narrow`]'s or [`world_cylinder`]'s, a value `Rat` does not
/// hold by width ([`RejectReason::WitnessNotRational`]), any other shape by [`unreadable_reason`];
/// two places that cannot be ordered are width at once. A piece off the class's plane, an edge
/// its face's surface does not carry, or a step that runs along the line yet crosses it is two
/// descriptions of the face disagreeing — the misfit `face_clears_footprint` refuses on,
/// [`RejectReason::CylinderGateUndecided`] — and refuses the face whatever the stretch. So does a
/// stored pierce name its own meet does not offer ([`CornerFail::Inconsistent`]): the model
/// disagreeing with itself, not a piece this road cannot spell, refusing by its own name; where
/// both stand, the one met first names it. The caller never reads it as a silent acquittal.
#[allow(clippy::too_many_arguments)]
fn line_runs_through_face<N: WorldNum>(
    paid: &PaidVertices,
    model: &Model,
    face: &Face,
    coeffs: &[N; 4],
    foot: &[N; 3],
    m: &[N; 3],
    span: [nacre_exact::QuadVal<N>; 2],
) -> Result<LineContact<N>, RejectReason> {
    use super::corners::Corner;
    use core::cmp::Ordering;
    use nacre_exact::{QuadVal, StripSide, cross3, dot};
    debug_assert!(
        nacre_exact::point_on_plane_exact(coeffs, &N::point_at(foot.clone())),
        "the line lies on the face's plane"
    );
    let line_r2 = N::int(0).wide();
    let zero = N::int(0);
    let width = RejectReason::WitnessNotRational;
    let misfit = RejectReason::CylinderGateUndecided;
    let unreadable = || unreadable_reason(model, face);
    let n = [0, 1, 2].map(|k| coeffs[k].clone());
    // `w` is the direction across the line in the wall's plane; `StripSide::Plus` is its side.
    let w = cross3(&n, m).ok_or(width)?;
    let mm = dot(m, m).ok_or(width)?;
    let inv_mm = mm.recip().ok_or(width)?;
    // A point's `(u, v)`: its offset across the line along `w`, and its axis parameter.
    let uv = |base: &[N; 3],
              dir: &[N; 3],
              s: QuadVal<N>|
     -> Result<(QuadVal<N>, QuadVal<N>), RejectReason> {
        let rel = nacre_exact::vec_sub(base, foot).ok_or(width)?;
        let along = |e: &[N; 3], scale: N| -> Option<QuadVal<N>> {
            QuadVal::plain(dot(&rel, e)?.checked_mul(&scale)?)
                .checked_add(&s.scaled(&dot(dir, e)?.checked_mul(&scale)?)?)
        };
        Ok((
            along(&w, N::int(1)).ok_or(width)?,
            along(m, inv_mm.clone()).ok_or(width)?,
        ))
    };
    let point_uv = |c: &Corner<N>| -> Result<(QuadVal<N>, QuadVal<N>), RejectReason> {
        match c {
            Corner::Rational(p) => uv(
                &N::point_nums(p).ok_or(width)?,
                &N::noughts(),
                QuadVal::plain(zero.clone()),
            ),
            Corner::Pierce(line, s) => uv(&line.base(), &line.dir(), s.clone()),
            Corner::Round { .. } | Corner::Bounded { .. } => Err(c.refusal(model, face)),
        }
    };
    // Why a piece was not placed exactly: the face's two descriptions disagree, and then the loop
    // is not read at all; or the reader cannot spell the piece, and it stands as its bound.
    #[derive(Clone, Copy)]
    enum Fail {
        Misfit,
        Unread(RejectReason),
    }
    // The direction of the straight edge `he`, `a → b` being its two ends' pieces.
    let step_dir =
        |he: &nacre_topo::HalfEdge, a: &Corner<N>, b: &Corner<N>| -> Result<[N; 3], Fail> {
            if let (Corner::Rational(pa), Corner::Rational(pb)) = (a, b)
                && let (Some(pa), Some(pb)) = (N::point_nums(pa), N::point_nums(pb))
            {
                return nacre_exact::vec_sub(&pb, &pa).ok_or(Fail::Unread(width));
            }
            let [s0, s1] = model.edge(he.edge).surfaces;
            let other = match (s0 == face.surface, s1 == face.surface) {
                (true, false) => s1,
                (false, true) => s0,
                _ => return Err(Fail::Misfit),
            };
            let stated = |f: CornerFail| Fail::Unread(f.reason_on(model, face));
            match model.surface(other) {
                nacre_topo::Surface::Plane { .. } => {
                    let q: [N; 4] = world_narrow(model, other).map_err(stated)?;
                    cross3(&n, &[0, 1, 2].map(|k| q[k].clone())).ok_or(Fail::Unread(width))
                }
                nacre_topo::Surface::Cylinder { .. } => {
                    Ok(world_cylinder(model, other).map_err(stated)?.dir())
                }
            }
        };
    // Where the straight edge `he` from `a` to `b` meets `u = 0`: from an end `(u, v)` along its
    // direction `d`, `v − u·(d·m)/((d·w)(m·m))`.
    let crossing =
        |he: &nacre_topo::HalfEdge, a: &Corner<N>, b: &Corner<N>| -> Result<QuadVal<N>, Fail> {
            let d = step_dir(he, a, b)?;
            let dw = dot(&d, &w).ok_or(Fail::Unread(width))?;
            if dw.is_nought() {
                return Err(Fail::Misfit);
            }
            let kk = dot(&d, m)
                .and_then(|dm| dm.checked_mul(&dw.recip()?))
                .and_then(|x| x.checked_mul(&inv_mm))
                .ok_or(Fail::Unread(width))?;
            let (u, v) = point_uv(a).or_else(|_| point_uv(b)).map_err(Fail::Unread)?;
            u.scaled(&kk)
                .and_then(|uk| v.checked_sub(&uk))
                .ok_or(Fail::Unread(width))
        };
    // **Bounds, for a piece the reader cannot place exactly.** `1/|m|` and `|w|` from above turn a
    // point's reach in space into its reach along the line (`v` is `rel·m/(m·m)`) and across it
    // (`u` is `rel·w`); a box's `rho` is at least its Euclidean radius.
    let reach_v = inv_mm.root_above();
    let reach_u = dot(&w, &w).and_then(|ww| ww.root_above());
    // A range's ends moved outward onto the `f64` grid: the range is only compared afterwards.
    let outward =
        |[lo, hi]: [N; 2]| -> Option<[N; 2]> { Some([lo.outward(false)?, hi.outward(true)?]) };
    // A corner's `[u, v]` as closed rational ranges — a rational corner's a point, a box's its
    // reach; `None` for a pierce corner (its value is quadratic) or where `Rat` overflows.
    let rat_box = |c: &Corner<N>| -> Option<[[N; 2]; 2]> {
        let (centre, rho) = match c {
            Corner::Rational(p) => (N::point_nums(p)?, zero.clone()),
            Corner::Bounded { centre, rho, .. } => (centre.clone(), rho.clone()),
            _ => return None,
        };
        let (u, v) = uv(&centre, &N::noughts(), QuadVal::plain(zero.clone())).ok()?;
        let (u, v) = (N::quad_num(&u)?, N::quad_num(&v)?);
        let (du, dv) = if rho.is_nought() {
            (zero.clone(), zero.clone())
        } else {
            (
                rho.checked_mul(reach_u.as_ref()?)?,
                rho.checked_mul(reach_v.as_ref()?)?,
            )
        };
        Some([
            [u.checked_sub(&du)?, u.checked_add(&du)?],
            [v.checked_sub(&dv)?, v.checked_add(&dv)?],
        ])
    };
    // A corner's range along the line, a pierce corner's exact value included.
    let v_range = |c: &Corner<N>| -> Option<[QuadVal<N>; 2]> {
        if let Some([_, v]) = rat_box(c) {
            let v = if v[0].same(&v[1]) { v } else { outward(v)? };
            return Some(v.map(QuadVal::plain));
        }
        match c {
            Corner::Pierce(..) => point_uv(c).ok().map(|(_, v)| [v.clone(), v]),
            _ => None,
        }
    };
    // A disk's range along the line: its centre's `v`, give or take its radius from above.
    let disk_range = |c: &Corner<N>| -> Option<[QuadVal<N>; 2]> {
        let Corner::Round { centre, rho2, .. } = c else {
            return None;
        };
        let (_, v) = uv(centre, &N::noughts(), QuadVal::plain(zero.clone())).ok()?;
        let v = N::quad_num(&v)?;
        let dv = N::square_num(rho2)?
            .root_above()?
            .checked_mul(reach_v.as_ref()?)?;
        Some(outward([v.checked_sub(&dv)?, v.checked_add(&dv)?])?.map(QuadVal::plain))
    };
    // The smallest closed range holding both; `None` absorbs.
    let hull =
        |a: Option<[QuadVal<N>; 2]>, b: Option<[QuadVal<N>; 2]>| -> Option<[QuadVal<N>; 2]> {
            let ([a0, a1], [b0, b1]) = (a?, b?);
            let lo = if a0.cmp_value(&b0)? == Ordering::Greater {
                b0
            } else {
                a0
            };
            let hi = if a1.cmp_value(&b1)? == Ordering::Less {
                b1
            } else {
                a1
            };
            Some([lo, hi])
        };
    // **Where a straight step crosses, bounded through its ends' boxes**, for ends strictly on
    // opposite sides. With `p = |u_a|`, `q = |u_b|` the crossing is `v_a + t·(v_b − v_a)`,
    // `t = p/(p + q)`, which grows with `p` and shrinks with `q`; the crossing `(1 − t)·v_a + t·v_b`
    // increases with `v_a` and `v_b` and is linear in `t` — so over the boxes its least stands at
    // the low ends of `v` and its greatest at the high, each at an end of `t`'s range. Much
    // narrower than the ends' hull on a long step; `None` where an end is no rational box or `Rat`
    // overflows.
    let crossing_range = |a: &Corner<N>, b: &Corner<N>| -> Option<[QuadVal<N>; 2]> {
        let ([ua, va], [ub, vb]) = (rat_box(a)?, rat_box(b)?);
        let size = |r: [N; 2]| -> Option<[N; 2]> {
            if r[0].orient() == nacre_exact::Orient::Positive {
                Some(r)
            } else if r[1].orient() == nacre_exact::Orient::Negative {
                Some([zero.checked_sub(&r[1])?, zero.checked_sub(&r[0])?])
            } else {
                None
            }
        };
        let (p, q) = (size(ua)?, size(ub)?);
        let share = |p: N, q: N| -> Option<N> {
            let s = p.checked_add(&q)?;
            p.checked_mul(&s.recip()?)
        };
        let at = |t: &N, x: &N, y: &N| x.checked_add(&t.checked_mul(&y.checked_sub(x)?)?);
        let mut range: Option<[N; 2]> = None;
        let ([p0, p1], [q0, q1]) = (p, q);
        for t in [share(p0, q1)?, share(p1, q0)?] {
            let (lo, hi) = (at(&t, &va[0], &vb[0])?, at(&t, &va[1], &vb[1])?);
            range = Some(match range {
                Some([l, h]) => [l.lesser(lo), h.greater(hi)],
                None => [lo, hi],
            });
        }
        Some(outward(range?)?.map(QuadVal::plain))
    };
    // Both proven ranges hold the crossing, so their meet does.
    let narrowest =
        |a: Option<[QuadVal<N>; 2]>, b: Option<[QuadVal<N>; 2]>| -> Option<[QuadVal<N>; 2]> {
            match (a, b) {
                (Some([a0, a1]), Some([b0, b1])) => {
                    let (Some(low), Some(high)) = (a0.cmp_value(&b0), a1.cmp_value(&b1)) else {
                        return Some([a0, a1]);
                    };
                    Some([
                        if low.is_lt() { b0 } else { a0 },
                        if high.is_gt() { b1 } else { a1 },
                    ])
                }
                (a, None) => a,
                (None, b) => b,
            }
        };
    let side_of = |c: &Corner<N>| c.strip_side(coeffs, foot, m, &line_r2);
    // A point's state under each reading — above the line or not, `+w` being above in reading `0`
    // and `−w` in reading `1`; an exact point on the line is above in neither. `None` where its
    // side is not proven.
    let state = |c: &Corner<N>| -> Option<[bool; 2]> {
        match side_of(c)? {
            StripSide::Plus => Some([true, false]),
            StripSide::Minus => Some([false, true]),
            StripSide::Inside => Some([false, false]),
            StripSide::Crosses => None,
        }
    };
    // **One arc read exactly** — its changes of side, or why it could not be read. `start` and
    // `end` are its two ends' corners, `None` for a whole circle. The rule for an arc is the one
    // `nacre_geom::mixed` reads on rational 2-D rings; it is not shared, because a tilted wall has
    // no rational orthonormal frame to put its loops in 2-D, and the answer here is stretches of the
    // line rather than one point's side.
    let read_arc = |he: &nacre_topo::HalfEdge,
                    round: &Corner<N>,
                    start: Option<&Corner<N>>,
                    end: Option<&Corner<N>>|
     -> Result<Vec<SideChange<N>>, RejectReason> {
        let Corner::Round {
            centre,
            rho2,
            axis,
            theta,
        } = round
        else {
            return Err(unreadable());
        };
        let mut out: Vec<SideChange<N>> = Vec::new();
        // The circle's roots on the line: its centre's `(u, v)`, and the half-chord `h` in the axis
        // scale, `h² = (ρ² − d²)/(m·m)` with `d² = u²/(w·w)`. A tangent circle has one root.
        let (u, v) = uv(centre, &N::noughts(), QuadVal::plain(zero.clone()))?;
        let (u, v) = (
            N::quad_num(&u).ok_or_else(unreadable)?,
            N::quad_num(&v).ok_or_else(unreadable)?,
        );
        let roots = (|| {
            let ww = dot(&w, &w)?;
            let d2 = u.checked_mul(&u)?.checked_mul(&ww.recip()?)?;
            let h2 = N::square_num(rho2)?
                .checked_sub(&d2)?
                .checked_mul(&inv_mm)?;
            Some(match h2.orient() {
                nacre_exact::Orient::Negative => Vec::new(),
                nacre_exact::Orient::Zero => vec![(QuadVal::plain(v.clone()), true)],
                nacre_exact::Orient::Positive => vec![
                    (QuadVal::new(v.clone(), N::int(-1), h2.clone())?, false),
                    (QuadVal::new(v.clone(), N::int(1), h2)?, false),
                ],
            })
        })()
        .ok_or(width)?;
        // **An end on the line** counts where the arc lies above it beside that end — the straight
        // step's half-open rule, read on a curve: the end is «not above», so the boundary changes
        // sides there exactly when the arc's side next to it is «above». The neighbouring step
        // reads the same end by its state, so each change is counted once.
        let mut ends_on_line: Vec<QuadVal<N>> = Vec::new();
        if let Theta::Arc(rim) = theta {
            // `rim` runs counter-clockwise about `axis` in the edge's stored order; the half-edge
            // travels it that way when it is forward.
            let ccw = he.forward;
            let (r_start, r_end) = if ccw {
                (&rim.from, &rim.to)
            } else {
                (&rim.to, &rim.from)
            };
            let start = start.ok_or_else(unreadable)?;
            let end = end.ok_or_else(unreadable)?;
            for (corner, radial, leaving) in [(start, r_start, true), (end, r_end, false)] {
                match side_of(corner) {
                    Some(StripSide::Plus | StripSide::Minus) => continue,
                    Some(StripSide::Inside | StripSide::Crosses) => {}
                    None => return Err(corner.refusal(model, face)),
                }
                // The arc beside the end: along its tangent there, the way it leaves the start or
                // comes into the end — or, where that tangent runs along the line (the end is the
                // circle's extreme point across it), towards the centre, the way the circle bends.
                let beside = match nacre_exact::turn_sign(axis, radial, &w) {
                    nacre_exact::Orient::Positive => ccw == leaving,
                    nacre_exact::Orient::Negative => ccw != leaving,
                    nacre_exact::Orient::Zero => {
                        nacre_exact::dot_sign(radial, &w) == nacre_exact::Orient::Negative
                    }
                };
                let (_, v) = point_uv(corner)?;
                // `beside` is the `+w` side, «above» in reading `0`; reading `1` swaps.
                out.push(SideChange::exact(v.clone(), [beside, !beside]));
                ends_on_line.push(v);
            }
        }
        // **A root inside the arc** crosses the line — both readings change sides there — unless
        // the circle only touches it, where the arc stays on one side. A root at an end on the line
        // is that end, read above; an end off the line is another point, whatever its `v`.
        for (v, tangent) in roots {
            let mut at_end = false;
            for e in &ends_on_line {
                at_end |= v.cmp_value(e).ok_or(width)? == Ordering::Equal;
            }
            if at_end || tangent {
                continue;
            }
            let on_arc = match theta {
                Theta::Whole => true,
                Theta::Arc(rim) => {
                    let off = nacre_exact::vec_sub(foot, centre).ok_or(width)?;
                    let mut x = N::noughts().map(QuadVal::plain);
                    for c in 0..3 {
                        x[c] = QuadVal::plain(off[c].clone())
                            .checked_add(&v.scaled(&m[c]).ok_or(width)?)
                            .ok_or(width)?;
                    }
                    arc_contains(rim, &x, axis).ok_or(width)?
                }
                Theta::At(_) => return Err(unreadable()),
            };
            if on_arc {
                out.push(SideChange::exact(v, [true, true]));
            }
        }
        Ok(out)
    };
    // **Each loop's changes of side, one entry per change placed exactly and one per run of pieces
    // that could not be**; `Err` only where the face's descriptions disagree (`misfit`, or a stored
    // pierce name its meet does not offer).
    let read_loop = |lp: &nacre_topo::Loop| -> Result<LoopOnLine<N>, RejectReason> {
        let k = lp.half_edges.len();
        // Per half-edge, the point it starts at (none for a whole circle) and, for a curved edge,
        // its round piece — each read on its own, so an arc the round reader cannot spell still
        // has the end the step before it needs. A piece that could not be read keeps its cause;
        // a stored name its meet does not offer refuses the face.
        let read = |r: Result<Corner<N>, CornerFail>| match r {
            Err(f @ CornerFail::Inconsistent) => Err(f.reason_on(model, face)),
            r => Ok(r.map_err(|f| f.reason_on(model, face))),
        };
        let mut starts: Vec<Option<Result<Corner<N>, RejectReason>>> = Vec::with_capacity(k);
        let mut rounds: Vec<Option<Result<Corner<N>, RejectReason>>> = Vec::with_capacity(k);
        for he in &lp.half_edges {
            match &model.edge_curve(he.edge) {
                nacre_geom::Curve::Line(_) => {
                    starts.push(Some(read(corner_of(paid, model, face, lp, he))?));
                    rounds.push(None);
                }
                // `corner_of` refuses the last by name.
                nacre_geom::Curve::Ellipse(_) | nacre_geom::Curve::PairArc(_) => {
                    starts.push(
                        (k > 1)
                            .then(|| read(start_corner(paid, model, he)))
                            .transpose()?,
                    );
                    rounds.push(Some(read(corner_of(paid, model, face, lp, he))?));
                }
            }
        }
        // A round piece the reader could not spell, bounded by its circle's whole disk.
        let disks: Vec<Option<Corner<N>>> = lp
            .half_edges
            .iter()
            .zip(&rounds)
            .map(|(he, r)| match r {
                Some(Err(_)) => disk_of(model, face, he).ok(),
                _ => None,
            })
            .collect();
        // The strip test's precondition: a piece off the class's plane is judged against a
        // distance that is not its own — the two-descriptions hazard `face_clears_footprint`
        // refuses on. Unread, not guessed.
        let read_pieces = || {
            starts
                .iter()
                .chain(rounds.iter())
                .flatten()
                .filter_map(|r| r.as_ref().ok())
                .chain(disks.iter().flatten())
        };
        if !read_pieces().all(|c| c.on_plane(coeffs)) {
            return Err(misfit);
        }
        // **Clear**: every piece strictly on one side — a round piece not spelled standing as its
        // disk, and a piece with neither on no side, so it never clears.
        let piece_sides = || {
            let starts = starts
                .iter()
                .flatten()
                .map(|r| r.as_ref().ok().and_then(side_of));
            let rounds = rounds.iter().zip(&disks).filter_map(|(r, d)| match r {
                None => None,
                Some(Ok(c)) => Some(side_of(c)),
                Some(Err(_)) => Some(d.as_ref().and_then(side_of)),
            });
            starts.chain(rounds)
        };
        if piece_sides().all(|s| s == Some(StripSide::Plus))
            || piece_sides().all(|s| s == Some(StripSide::Minus))
        {
            return Ok(LoopOnLine::Clear);
        }
        // Each vertex's state, where its side is proven.
        let states: Vec<Option<[bool; 2]>> = starts
            .iter()
            .map(|s| s.as_ref()?.as_ref().ok().and_then(state))
            .collect();
        let corner_at = |i: usize| starts[i % k].as_ref().and_then(|r| r.as_ref().ok());
        let cause_at = |i: usize| -> RejectReason {
            match starts[i % k].as_ref() {
                Some(Ok(c)) => c.refusal(model, face),
                Some(Err(e)) => *e,
                None => unreadable(),
            }
        };
        // **Each piece's changes**: `Placed` where both its ends' states are proven — its changes
        // placed exactly or within a proven range, their parity known either way — or `Unplaced`
        // with the range bounding it, for a run to join.
        enum Piece<N: Num = nacre_exact::Rat> {
            Placed(Vec<SideChange<N>>),
            Unplaced(Box<(Option<[QuadVal<N>; 2]>, RejectReason)>),
        }
        let mut pieces: Vec<Piece<N>> = Vec::with_capacity(k);
        for (i, he) in lp.half_edges.iter().enumerate() {
            let ends = (states[i], states[(i + 1) % k]);
            let piece = match &rounds[i] {
                None => {
                    let (a, b) = (corner_at(i), corner_at(i + 1));
                    let bound = || hull(a.and_then(&v_range), b.and_then(&v_range));
                    match (a, b, ends) {
                        (Some(a), Some(b), (Some(sa), Some(sb))) => {
                            let odd = [sa[0] != sb[0], sa[1] != sb[1]];
                            if !odd[0] && !odd[1] {
                                Piece::Placed(Vec::new())
                            } else {
                                match crossing(he, a, b) {
                                    Ok(v) => Piece::Placed(vec![SideChange::exact(v, odd)]),
                                    Err(Fail::Misfit) => return Err(misfit),
                                    Err(Fail::Unread(cause)) => Piece::Placed(vec![SideChange {
                                        odd,
                                        at: narrowest(bound(), crossing_range(a, b)),
                                        cause: Some(cause),
                                    }]),
                                }
                            }
                        }
                        _ => {
                            let cause = if states[i].is_none() {
                                cause_at(i)
                            } else {
                                cause_at(i + 1)
                            };
                            Piece::Unplaced(Box::new((bound(), cause)))
                        }
                    }
                }
                Some(round) => {
                    let exact = match round {
                        Ok(r) => read_arc(he, r, corner_at(i), corner_at(i + 1)),
                        Err(e) => Err(*e),
                    };
                    match exact {
                        Ok(changes) => {
                            // A round piece read means `arc_of` already read both ends' exact
                            // points, so both ends are exact corners, and an exact corner's side is
                            // proven (never `Crosses`; with no side `read_arc` refuses). The run walk
                            // leans on this: an exact arc at an unproven end would start a run there,
                            // or sit inside an open run that counts its changes a second time.
                            debug_assert!(
                                {
                                    let mut odd = [false; 2];
                                    for c in &changes {
                                        odd[0] ^= c.odd[0];
                                        odd[1] ^= c.odd[1];
                                    }
                                    match (k, ends) {
                                        (1, _) => odd == [false; 2],
                                        (_, (Some(sa), Some(sb))) => {
                                            odd == [sa[0] != sb[0], sa[1] != sb[1]]
                                        }
                                        _ => false,
                                    }
                                },
                                "an arc read exactly has both ends' states proven, and changes \
                                 sides as often as they differ"
                            );
                            Piece::Placed(changes)
                        }
                        Err(cause) => {
                            // Bounded by its circle's disk: the spelled piece read whole, else the
                            // disk the round reader's failure left.
                            let whole;
                            let disk = match round {
                                Ok(Corner::Round {
                                    centre, rho2, axis, ..
                                }) => {
                                    whole = Corner::Round {
                                        centre: centre.clone(),
                                        rho2: rho2.clone(),
                                        axis: axis.clone(),
                                        theta: Theta::Whole,
                                    };
                                    Some(&whole)
                                }
                                _ => disks[i].as_ref(),
                            };
                            let clear = disk
                                .and_then(side_of)
                                .is_some_and(|s| matches!(s, StripSide::Plus | StripSide::Minus));
                            let at = disk.and_then(disk_range);
                            match (k, ends) {
                                // A single piece is its whole loop, and a disk clear of the line
                                // has already read that loop as `Clear`.
                                (1, _) => Piece::Placed(vec![SideChange {
                                    odd: [false; 2],
                                    at,
                                    cause: Some(cause),
                                }]),
                                (_, (Some(sa), Some(sb))) => {
                                    let odd = [sa[0] != sb[0], sa[1] != sb[1]];
                                    debug_assert!(
                                        !clear || odd == [false; 2],
                                        "an arc clear of the line has its ends on one side"
                                    );
                                    if clear {
                                        Piece::Placed(Vec::new())
                                    } else {
                                        Piece::Placed(vec![SideChange {
                                            odd,
                                            at,
                                            cause: Some(cause),
                                        }])
                                    }
                                }
                                _ => Piece::Unplaced(Box::new((at, cause))),
                            }
                        }
                    }
                }
            };
            pieces.push(piece);
        }
        // **Runs**: from a vertex whose state is proven, the unplaced pieces up to the next such
        // vertex change sides as often as those two states differ, somewhere in their ranges' hull.
        // With no proven vertex the whole loop is one run, from a state back to itself.
        let mut changes: Vec<SideChange<N>> = Vec::new();
        let Some(first) = (0..k).find(|&i| states[i].is_some()) else {
            let mut at = Some(N::noughts().map(QuadVal::plain));
            let mut cause = None;
            let mut seeded = false;
            for p in pieces {
                let (range, why) = match p {
                    Piece::Placed(cs) => {
                        changes.extend(cs);
                        continue;
                    }
                    Piece::Unplaced(run) => *run,
                };
                at = if seeded { hull(at, range) } else { range };
                seeded = true;
                cause.get_or_insert(why);
            }
            if let Some(cause) = cause {
                changes.push(SideChange {
                    odd: [false; 2],
                    at,
                    cause: Some(cause),
                });
            }
            return Ok(LoopOnLine::Changes(changes));
        };
        let mut pieces: Vec<Option<Piece<N>>> = pieces.into_iter().map(Some).collect();
        type Range<N> = Option<[QuadVal<N>; 2]>;
        let mut run: Option<([bool; 2], Range<N>, RejectReason)> = None;
        for j in first..first + k {
            match pieces[j % k].take().expect("each piece is walked once") {
                Piece::Placed(cs) => changes.extend(cs),
                Piece::Unplaced(piece) => {
                    let (range, why) = *piece;
                    run = Some(match run {
                        None => (
                            states[j % k].expect("a run starts where a state is proven"),
                            range,
                            why,
                        ),
                        Some((from, at, cause)) => (from, hull(at, range), cause),
                    });
                }
            }
            if let Some(to) = states[(j + 1) % k]
                && let Some((from, at, cause)) = run.take()
            {
                changes.push(SideChange {
                    odd: [from[0] != to[0], from[1] != to[1]],
                    at,
                    cause: Some(cause),
                });
            }
        }
        debug_assert!(run.is_none(), "every run ends at a proven vertex");
        Ok(LoopOnLine::Changes(changes))
    };
    let outer = read_loop(&face.outer)?;
    if matches!(outer, LoopOnLine::Clear) {
        return Ok(LineContact {
            contact: Vec::new(),
            sides: Vec::new(),
        });
    }
    let holes: Vec<LoopOnLine<N>> = face.inner.iter().map(read_loop).collect::<Result<_, _>>()?;
    // The breakpoints along the line, in order: every change's place and range, and the span's ends.
    let mut points: Vec<QuadVal<N>> = span.to_vec();
    for l in core::iter::once(&outer).chain(holes.iter()) {
        if let LoopOnLine::Changes(cs) = l {
            points.extend(cs.iter().filter_map(|c| c.at.clone()).flatten());
        }
    }
    let mut sorted: Vec<QuadVal<N>> = Vec::with_capacity(points.len());
    for p in points {
        let mut at = sorted.len();
        for (i, q) in sorted.iter().enumerate() {
            match p.cmp_value(q).ok_or(width)? {
                Ordering::Equal => {
                    at = usize::MAX;
                    break;
                }
                Ordering::Less => {
                    at = i;
                    break;
                }
                Ordering::Greater => {}
            }
        }
        if at != usize::MAX {
            sorted.insert(at, p);
        }
    }
    // Is the gap `(lo, hi)` inside the loop's region under reading `r`? The parity of the changes
    // wholly below it; `Err` with the cause of a change whose range reaches into it.
    let inside = |l: &LoopOnLine<N>,
                  lo: &QuadVal<N>,
                  hi: &QuadVal<N>,
                  r: usize|
     -> Result<Result<bool, RejectReason>, RejectReason> {
        let LoopOnLine::Changes(cs) = l else {
            return Ok(Ok(false));
        };
        let mut odd = false;
        for c in cs {
            let reaches = match &c.at {
                Some([a, b]) => {
                    if b.cmp_value(lo).ok_or(width)? != Ordering::Greater {
                        odd ^= c.odd[r];
                        continue;
                    }
                    a.cmp_value(hi).ok_or(width)? == Ordering::Less
                }
                None => true,
            };
            if reaches {
                return Ok(Err(c.cause.unwrap_or_else(unreadable)));
            }
        }
        Ok(Ok(odd))
    };
    let [s0, s1] = span;
    let mut out = LineContact {
        contact: Vec::new(),
        sides: Vec::new(),
    };
    for pair in sorted.windows(2) {
        let (lo, hi) = (&pair[0], &pair[1]);
        if lo.cmp_value(&s0).ok_or(width)? == Ordering::Less
            || hi.cmp_value(&s1).ok_or(width)? == Ordering::Greater
        {
            continue;
        }
        // The face is inside the outer loop and outside every hole: a gap one loop proves outside
        // is outside whatever the others leave open.
        let mut reading = [false; 2];
        for (r, slot) in reading.iter_mut().enumerate() {
            let mut known = inside(&outer, lo, hi, r)?;
            for h in &holes {
                known = match (known, inside(h, lo, hi, r)?) {
                    (Ok(false), _) | (_, Ok(true)) => Ok(false),
                    (Err(e), _) | (_, Err(e)) => Err(e),
                    (Ok(true), Ok(false)) => Ok(true),
                };
            }
            *slot = known?;
        }
        if reading[0] || reading[1] {
            out.contact.push([lo.clone(), hi.clone()]);
            out.sides.push(reading);
        }
    }
    Ok(out)
}

/// The axis-parameter spans this cylinder's lateral faces occupy — one per face, in the scale
/// `axis_param_of_plane` produces.
///
/// **Empty means "unusable", never "nothing in the way".** A span this returns is a rectangle
/// the wall rule must miss, and "every one of no rectangles is missed" is a pass no caller should
/// hand out by default — so a face whose span could not be stated, and a cylinder with no lateral
/// face in the table at all, both come back empty and leave the axis unused. The second could be
/// argued safe (no lateral face, no band, nothing to protect), but that argument rests on the face
/// table being complete here, which is a separate premise from the one this function is about.
fn lateral_spans<N: WorldNum>(faces: &[FaceRow<N>], plane_ix: &[ClassIx], k: usize) -> Vec<[N; 2]> {
    lateral_footprints(faces, plane_ix, k)
        .into_iter()
        .map(|f| f.span.expect("a listed footprint has a span"))
        .collect()
}

/// **The ranges of a cylinder class's lateral faces** ([`CylFaceInfo::stretch`]), one per face —
/// `None` if any face's range is not a pair of heights.
fn lateral_stretches<N: WorldNum>(
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    k: usize,
) -> Option<Vec<[N; 2]>> {
    lateral_rows(faces, plane_ix, k)
        .map(|(_, cf)| cf.stretch.clone())
        .collect()
}

/// **The footprints of a cylinder class's lateral faces** — [`lateral_spans`]' rule with the
/// angular extent alongside: empty if any face's span could not be stated, else one
/// footprint per face.
fn lateral_footprints<N: WorldNum>(
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    k: usize,
) -> Vec<Footprint<N>> {
    footprints_of(lateral_rows(faces, plane_ix, k).map(|(_, cf)| cf))
}

/// **A cylinder class's lateral faces** — the face table's rows of class `k`, each with its row
/// index. The class table says which rows those are (`plane_ix`): a class is a surface, and its
/// rows may lie on more than one handle ([`plane_classes`]).
fn lateral_rows<'a, N: WorldNum>(
    faces: &'a [FaceRow<N>],
    plane_ix: &'a [ClassIx],
    k: usize,
) -> impl Iterator<Item = (usize, &'a CylFaceInfo<N>)> {
    faces
        .iter()
        .zip(plane_ix)
        .enumerate()
        .filter_map(move |(i, (row, ix))| match (row, ix) {
            (FaceRow::Cylinder(cf), ClassIx::Cyl(c)) if *c == k => Some((i, cf)),
            _ => None,
        })
}

/// **Every edge of a cylinder class's lateral faces.**
fn lateral_edges<'a, N: WorldNum>(
    model: &'a Model,
    faces: &'a [FaceRow<N>],
    plane_ix: &'a [ClassIx],
    k: usize,
) -> impl Iterator<Item = Handle<nacre_topo::Edge>> + 'a {
    lateral_rows(faces, plane_ix, k)
        .filter_map(|(_, cf)| cf.face)
        .flat_map(|fh| {
            let f = model.face(fh);
            std::iter::once(&f.outer).chain(&f.inner)
        })
        .flat_map(|l| l.half_edges.iter().map(|h| h.edge))
}

/// [`lateral_rows`] of the operands `solids` marks (`[A, B]`, [`class_presence`]'s order).
fn lateral_rows_of<'a, N: WorldNum>(
    faces: &'a [FaceRow<N>],
    plane_ix: &'a [ClassIx],
    n_a: usize,
    k: usize,
    solids: [bool; 2],
) -> impl Iterator<Item = &'a CylFaceInfo<N>> {
    lateral_rows(faces, plane_ix, k)
        .filter(move |&(i, _)| solids[SolidSide::of_row(i, n_a).ix()])
        .map(|(_, cf)| cf)
}

/// **Some lateral faces as the pieces a clearance asks about** — `None` where there are none, else
/// [`pieces_of`] their footprints: a face with no stated span leaves one unbounded piece, so «none
/// here» and «not listable» stay two answers.
fn pieces_of_rows<'a, N: WorldNum>(
    cfs: impl Iterator<Item = &'a CylFaceInfo<N>>,
) -> Option<Vec<Footprint<N>>> {
    let mut cfs = cfs.peekable();
    cfs.peek()?;
    Some(pieces_of(footprints_of(cfs)))
}

/// [`lateral_footprints`]' rule over the lateral faces given.
fn footprints_of<'a, N: WorldNum>(
    cfs: impl Iterator<Item = &'a CylFaceInfo<N>>,
) -> Vec<Footprint<N>> {
    let mut out: Vec<Footprint<N>> = Vec::new();
    for cf in cfs {
        let Some(span) = &cf.footprint.span else {
            return Vec::new();
        };
        // The reader below asks "every vertex at or below `span[0]`, or every one at or above
        // `span[1]`", which is only the interval's outside while the pair is ordered — reversed,
        // that same phrasing reads "outside the *union* of two half-lines" and would clear a face
        // sitting squarely in the band. `lateral_axial_reach` orders it; this is where that is
        // relied on, so this is where it is said.
        debug_assert!(
            span[0].order(&span[1]).is_le(),
            "a span is stated low end first"
        );
        out.push(cf.footprint.clone());
    }
    out
}

fn lateral_reach<N: WorldNum>(
    def: &nacre_exact::Cylinder<N>,
    fp: &Footprint<N>,
    d: &[N; 3],
) -> Option<Reach<N>> {
    let (o, m, r2) = (def.origin(), def.dir(), def.r2());
    let dm = nacre_exact::dot(d, &m)?;
    let base = nacre_exact::dot(d, &o)?;
    let (lo, hi) = if dm.is_nought() {
        (base.clone(), base)
    } else {
        let [s0, s1] = fp.span.clone()?;
        let (a, b) = (s0.checked_mul(&dm)?, s1.checked_mul(&dm)?);
        (
            base.checked_add(&a.clone().lesser(b.clone()))?,
            base.checked_add(&a.greater(b))?,
        )
    };
    let (lo_off, rho2_lo, hi_off, rho2_hi) = arc_extent(&fp.theta, r2, &m, d)?;
    Some(Reach {
        lo: lo.checked_add(&lo_off)?,
        hi: hi.checked_add(&hi_off)?,
        rho2_lo,
        rho2_hi,
    })
}

/// **Can a class read this cylinder filled** — as if its bore were filled or its boss removed? Where
/// nothing it leaves on a plane face is left half there: every loop of a plane face that has an edge
/// of its lateral faces lies on cylinders alone, and where that loop is the face's outer one, so does
/// every other loop of the face. Then the loop goes with the cylinder — a hole's is closed, a disk's
/// face is not there — and every boundary the class traces still closes. A polygon with one arc of the
/// cylinder in it would be left open, and so would the holes of a disk that is gone.
fn rims_of<N: WorldNum>(
    model: &Model,
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    k: usize,
) -> Rims {
    if lateral_rows(faces, plane_ix, k).any(|(_, cf)| cf.face.is_none()) {
        return Rims::Broken;
    }
    let edges: std::collections::HashSet<_> = lateral_edges(model, faces, plane_ix, k).collect();
    let mine = |lp: &nacre_topo::Loop| lp.half_edges.iter().any(|h| edges.contains(&h.edge));
    let goes = faces.iter().all(|row| {
        let FaceRow::Plane(fi) = row else { return true };
        let Some(fh) = fi.face else { return true };
        let f = model.face(fh);
        let outer = mine(&f.outer);
        loops_of(f).all(|lp| !(outer || mine(lp)) || on_cylinders(model, lp))
    });
    let whole = lateral_rows(faces, plane_ix, k)
        .filter_map(|(_, cf)| cf.face)
        .all(|fh| loops_of(model.face(fh)).all(|lp| whole_rim(model, lp)));
    match (goes, whole) {
        (false, _) if edges.iter().any(|&e| on_two_cylinders(model, e)) => Rims::Torn,
        (false, _) => Rims::Broken,
        (true, false) => Rims::Crossed,
        (true, true) => Rims::Whole,
    }
}

/// What a cylinder leaves on the faces beside it ([`rims_of`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Rims {
    /// A loop that lies on a cylinder in part: the cylinder cannot be read filled.
    Broken,
    /// Such a loop, and an edge along another cylinder: the cylinder can be read neither way.
    Torn,
    /// Whole circles, and no other loop bounds its lateral faces.
    Whole,
    /// It can be read filled, and not every loop of its lateral faces is a whole circle: one runs
    /// along another cylinder, or is of several arcs. Such a cylinder is read filled or not at all: a
    /// class with no world statement that cut it truly would end at points of the two cylinders'
    /// curve no name states.
    Crossed,
}

fn loops_of(f: &nacre_topo::Face) -> impl Iterator<Item = &nacre_topo::Loop> {
    std::iter::once(&f.outer).chain(&f.inner)
}

/// Whether every edge of the loop lies on a cylinder.
fn on_cylinders(model: &Model, lp: &nacre_topo::Loop) -> bool {
    lp.half_edges.iter().all(|h| {
        (model.edge(h.edge).surfaces.iter())
            .any(|&s| matches!(model.surface(s), Surface::Cylinder { .. }))
    })
}

/// **Class `c`, which reads a cylinder filled, reads the cylinders of a solid one way where they reach
/// each other — and the filled reading is the true one on its faces**, or the class is refused: as
/// undecided where it has no world statement, for the section it cannot draw where it has one. A named
/// class's record of another cylinder is given up for the filled reading where its faces stand apart
/// from that one too ([`PairCx::fills`]); a plane across its axis is not, since the rims are its own.
///
/// Filled ([`Silence::Apart`]) a lateral has nothing drawn, so what ends on it is read filled too: one
/// with a loop in a plane face whose outer loop goes with the filled one, however far its box — the bore
/// of a post with hollow sides, or of a leaning disk — and a cylinder of the same solid whose box meets
/// the box of a [`Rims::Crossed`] one: a bore down the middle of a cross-drilled post, whose rulings would
/// end nowhere where the cross bore is gone. A partner that stands beside the class, or that it only
/// touches, draws nothing there either way.
///
/// **Why the class's faces answer the same.** On the class's plane let `D` be where the two readings of
/// the solid differ. Its boundary runs along the filled lateral faces, and across the loops that go with
/// them ([`rims_of`]), nowhere else. The outer boundary of a piece of `D` is one curve, so it lies
/// among boxes that meet one another — of the lateral faces, and of the loops of several arcs — and the
/// piece inside the box round all of those. So a face of the class apart from each such box
/// ([`clusters`]) is outside `D`. Apart from each lateral's box is not enough: four rods of radius 10
/// cut from a block leave a post with hollow sides, whose middle is in no rod's box and in `D`. Where
/// every filled cylinder has whole circles alone its own box holds its piece of `D`, and the class's
/// faces are apart from it already.
///
/// The argument is made on the plane, not in space: with a partner beside the class the difference of
/// the two solids need not close there.
fn fill_together<N: WorldNum>(
    cx: &PairCx<'_, '_, N>,
    cyls: &[WorkingCyl<N>],
    meets: &mut [Vec<ClassMeet<N>>],
    c: usize,
) -> Result<(), BoolError> {
    let undecided = || {
        reject(match cx.jd.planes[c].world {
            Err(_) => RejectReason::CylinderGateUndecided,
            Ok(_) => RejectReason::ObliqueCylinderCut,
        })
    };
    let filled = |meet: &ClassMeet<N>| matches!(meet, ClassMeet::Silent(Silence::Apart));
    let cuts = |meet: &ClassMeet<N>| {
        matches!(
            meet,
            ClassMeet::Silent(Silence::Sectioned)
                | ClassMeet::Across
                | ClassMeet::Cuts
                | ClassMeet::Tangent { .. }
                | ClassMeet::Sections
                | ClassMeet::Undrawable
        )
    };
    let mut spread: Vec<usize> = (0..cyls.len()).filter(|&i| filled(&meets[i][c])).collect();
    while let Some(i) = spread.pop() {
        if !meets.iter().any(|m| cuts(&m[c])) {
            break;
        }
        let within = loops_within(cx, i);
        for k in 0..cyls.len() {
            let one_solid = (0..2).any(|s| cyls[i].solids[s] && cyls[k].solids[s]);
            let meet = |a: &LateralBox| cyls[k].boxes.iter().any(|b| !a.off(b));
            if one_solid
                && cuts(&meets[k][c])
                && (cx.rims[i] == Rims::Crossed && cyls[i].boxes.iter().any(meet)
                    || lateral_edges(cx.model, cx.faces, cx.plane_ix, k)
                        .any(|e| within.contains(&e)))
            {
                if matches!(meets[k][c], ClassMeet::Across) || !cx.fills(c, k, &cyls[k]) {
                    return Err(undecided());
                }
                meets[k][c] = ClassMeet::Silent(Silence::Apart);
                spread.push(k);
            }
        }
    }
    for side in [SolidSide::A, SolidSide::B] {
        let on: Vec<usize> = (0..cyls.len())
            .filter(|&k| cyls[k].solids[side.ix()] && filled(&meets[k][c]))
            .collect();
        if on.iter().all(|&k| cx.rims[k] != Rims::Crossed) {
            continue;
        }
        let hulls = clusters(filled_boxes(cx, cyls, side, &on));
        let apart = |lo: &_, hi: &_| hulls.iter().all(|b| b.apart_from(lo, hi));
        if !every_face_reach(cx.paid, cx.model, cx.faces, cx.plane_ix, c, apart) {
            return Err(undecided());
        }
    }
    Ok(())
}

/// The edges of the inner loops of every plane face cylinder class `i` bounds from outside.
fn loops_within<N: WorldNum>(
    cx: &PairCx<'_, '_, N>,
    i: usize,
) -> std::collections::HashSet<Handle<nacre_topo::Edge>> {
    let mine: std::collections::HashSet<_> =
        lateral_edges(cx.model, cx.faces, cx.plane_ix, i).collect();
    let has = |lp: &nacre_topo::Loop| lp.half_edges.iter().any(|h| mine.contains(&h.edge));
    let bounded = cx.faces.iter().filter_map(|row| match row {
        FaceRow::Plane(fi) => fi.face.map(|fh| cx.model.face(fh)),
        _ => None,
    });
    bounded
        .filter(|f| has(&f.outer))
        .flat_map(|f| f.inner.iter().flat_map(|lp| &lp.half_edges))
        .map(|h| h.edge)
        .collect()
}

/// The boxes of the lateral faces of the classes `filled`, and one round those that bound each loop of
/// several arcs on a plane face of the operand `side` — the pieces of the boundary [`fill_together`]
/// speaks of.
fn filled_boxes<N: WorldNum>(
    cx: &PairCx<'_, '_, N>,
    cyls: &[WorkingCyl<N>],
    side: SolidSide,
    filled: &[usize],
) -> Vec<LateralBox> {
    let mut on: HashMap<_, Vec<usize>> = HashMap::new();
    for &k in filled {
        for e in lateral_edges(cx.model, cx.faces, cx.plane_ix, k) {
            on.entry(e).or_default().push(k);
        }
    }
    let mut out: Vec<LateralBox> = (filled.iter())
        .flat_map(|&k| cyls[k].boxes.iter().cloned())
        .collect();
    for (i, row) in cx.faces.iter().enumerate() {
        let FaceRow::Plane(fi) = row else { continue };
        let Some(fh) = fi.face.filter(|_| SolidSide::of_row(i, cx.n_a) == side) else {
            continue;
        };
        for lp in loops_of(cx.model.face(fh)) {
            if lp.half_edges.len() == 1 || !on_cylinders(cx.model, lp) {
                continue;
            }
            let bounding = (lp.half_edges.iter())
                .filter_map(|h| on.get(&h.edge))
                .flatten()
                .flat_map(|&k| &cyls[k].boxes);
            let mut hull: Option<LateralBox> = None;
            for b in bounding {
                hull.get_or_insert_with(|| b.clone()).widen(b);
            }
            out.extend(hull);
        }
    }
    out
}

/// Boxes that meet joined into the box round them, until those left stand apart.
fn clusters(mut boxes: Vec<LateralBox>) -> Vec<LateralBox> {
    let mut out: Vec<LateralBox> = Vec::new();
    while let Some(mut b) = boxes.pop() {
        match out.iter().position(|o| !o.off(&b)) {
            Some(i) => {
                b.widen(&out.swap_remove(i));
                boxes.push(b);
            }
            None => out.push(b),
        }
    }
    out
}

/// **Where a plane with no world statement stands against a cylinder** — what the gate's nameless
/// arm reads before anything else.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stance {
    /// The whole cylinder lies strictly on this side of the plane, in
    /// [`crate::combinatorics::side_of`]'s convention.
    Beside(i8),
    /// The plane runs along the axis within the radius: it cuts the lateral in two rulings.
    Rulings,
    /// The plane touches the cylinder along one ruling, proved exactly before its turn.
    Grazes,
    /// Neither is proved.
    Unknown,
}

/// **Whether the whole cylinder stands on one side of a nameless class's plane, and if not, whether
/// the plane cuts it in rulings or touches it along one** ([`Stance`]). `Beside` is one question
/// with two witnesses, asked in this order, and both sides are minted where every side is
/// ([`WorkingPlane::misses`], the judge's filter, which needs only the class's witness triangle):
/// * every corner of the lateral faces' boxes ([`lateral_box`], stated exactly) strictly on one side
///   ([`WorkingCyl::clear_of`]) — every rim, ruling, chord, pierce point and arc of the cylinder is
///   then on that side;
/// * a plane along the axis — exact through the two motions (`Model::plane_cylinder_relation`; a
///   turn about the axis leaves the axis alone) — whose distance from the axis is beyond the radius
///   ([`Judge::plane_cuts`]): the whole infinite cylinder is on the side of any point of its axis.
///   This is what a box cannot say when the plane passes through the box beside the arc — a
///   bore's box at its corner, a slot end concave from the material.
///
/// Within the radius such a plane cuts the lateral in two rulings, the one shape the ruling road
/// draws. Asked before the class's faces are: a cylinder beside the class has nothing on it,
/// whatever else that cylinder records.
///
/// **A plane whose turn is about the cylinder's own axis is asked exactly, before the turn**
/// ([`Model::cylinder_before_chain`]): the turn leaves the cylinder in place, so the plane's name
/// stands to the cylinder carried back as the plane stands to it in the world, and one clearance
/// call answers three ways — beyond the radius (`Beside`, the second witness above with no interval
/// to straddle), within it (`Rulings`), and exactly on it (`Grazes` — the answer an interval never
/// gives, since it proves two quantities apart and never equal). Any other plane along the axis is
/// asked on the interval road.
fn nameless_stance<N: WorldNum>(
    model: &Model,
    jd: &Judge<'_, WorkingPlane<N>>,
    c: usize,
    cyl: &WorkingCyl<N>,
) -> Stance {
    let wp = &jd.planes[c];
    if let Some(side) = cyl.clear_of(wp) {
        return Stance::Beside(side);
    }
    if model.plane_cylinder_relation(wp.surf, cyl.surf) != Some(nacre_exact::AxisRelation::Along) {
        return Stance::Unknown;
    }
    let beside_the_axis = || {
        let Some(def) = cyl.def.rational() else {
            return Stance::Unknown;
        };
        let axis_point = nacre_judge::WitnessPoint::at(def.origin());
        wp.misses(std::slice::from_ref(&axis_point))
            .map_or(Stance::Unknown, Stance::Beside)
    };
    if let Some(before) =
        (cyl.def.rational()).and_then(|def| model.cylinder_before_chain(wp.surf, &def))
        && let Some(name) = model
            .surface_name(wp.surf)
            .and_then(|n| n.narrow().copied())
    {
        return match nacre_exact::point_plane_clearance(&name, &before.origin(), before.r2()) {
            nacre_exact::Orient::Positive => beside_the_axis(),
            nacre_exact::Orient::Negative => Stance::Rulings,
            nacre_exact::Orient::Zero => Stance::Grazes,
        };
    }
    match jd.plane_cuts(c, &cyl.def) {
        Some(false) => beside_the_axis(),
        Some(true) => Stance::Rulings,
        None => Stance::Unknown,
    }
}

/// **Is the line `p ∩ x` off every lateral face of `def`?** — `p` a class with no world statement
/// along the axis that sections or grazes the cylinder, `x` another class recorded on the same
/// cylinder, `pieces` the cylinder's lateral faces ([`lateral_pieces`]). A named `x` not along the
/// axis meets `p` in a line that crosses the axis direction, which no ruling does. Otherwise both
/// run along the axis — a named `x` by its coefficients, a nameless one because it sections or
/// grazes the cylinder too — and the line is off when there is none, the two planes parallel
/// ([`Judge::planes_parallel`]: two classes of one table are proved not coplanar, so parallel ones
/// share no line), or when [`line_off_faces`] shows it off the faces from the two planes alone —
/// off the surface, or at a direction no face's arc holds. `false` where neither is shown, and for
/// a `Wide` name, which nothing here reads.
fn line_off_lateral<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: usize,
    x: usize,
    def: &nacre_exact::Cylinder<N>,
    pieces: &[Footprint<N>],
) -> bool {
    if jd.planes[x].world.is_ok() {
        let Some(w) = jd.world_rat(x) else {
            return false;
        };
        if nacre_exact::dot_sign(&[w[0].clone(), w[1].clone(), w[2].clone()], &def.dir())
            != nacre_exact::Orient::Zero
        {
            return true;
        }
    }
    let meet = nacre_judge::cylinder::AxisLine::Meet(p, x);
    jd.planes_parallel(p, x) == Some(true)
        || line_off_faces(jd, def, None, Some(meet), pieces) == Some(true)
}

/// **Is the line of sectioned class `s` and grazing class `g` a ruling of cylinder `def`?** — asked
/// where both are rational: the two planes on one chain ([`Model::surface_motion`]), the cylinder
/// carried back before it ([`Model::cylinder_before_chain`]), their two names meeting on it
/// ([`nacre_exact::quad::CylinderMeet::OnRuling`]). The chain turns both planes and leaves the
/// cylinder in place, so the line it carries out is a ruling still. `false` where any step is not
/// shown.
fn graze_ruling<N: WorldNum>(
    model: &Model,
    jd: &Judge<'_, WorkingPlane<N>>,
    s: usize,
    g: usize,
    def: &nacre_exact::Cylinder<N>,
) -> bool {
    let (ss, sg) = (jd.planes[s].surf, jd.planes[g].surf);
    if model.surface_motion(ss) != model.surface_motion(sg) {
        return false;
    }
    let Some(before) = (def.rational()).and_then(|def| model.cylinder_before_chain(ss, &def))
    else {
        return false;
    };
    let name = |p| model.surface_name(p).and_then(|n| n.narrow().copied());
    let (Some(ns), Some(ng)) = (name(ss), name(sg)) else {
        return false;
    };
    matches!(
        nacre_exact::quad::plane_plane_cylinder(
            &ns,
            &ng,
            &before.origin(),
            &before.dir(),
            before.r2()
        ),
        Some(nacre_exact::quad::CylinderMeet::OnRuling(_))
    )
}

/// **Do the faces on class `c` stand apart from every lateral box?** — the box of each
/// ([`every_face_reach`]) lies strictly beyond each box on some axis. `false` when there are no
/// lateral boxes.
fn faces_apart<N: WorldNum>(
    paid: &PaidVertices,
    model: &Model,
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    c: usize,
    boxes: &[LateralBox],
) -> bool {
    !boxes.is_empty()
        && every_face_reach(paid, model, faces, plane_ix, c, |lo, hi| {
            boxes.iter().all(|b| b.apart_from(lo, hi))
        })
}

/// **Does the box of every face on class `c` pass `test`?** — a face whose edges are straight (a
/// curved edge bulges past its corners) lies in the hull of its own corners, so in the box of their
/// proven reaches, in rationals ([`vertex_reach_rat`]). `false` for a face with a curved edge, or a
/// corner with no rational box. A loop's corners are its half-edges' starts, so each is read once.
fn every_face_reach<N: WorldNum>(
    paid: &PaidVertices,
    model: &Model,
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    c: usize,
    test: impl Fn(&[N; 3], &[N; 3]) -> bool,
) -> bool {
    faces.iter().zip(plane_ix).all(|(row, ix)| {
        let (FaceRow::Plane(fi), ClassIx::Plane(k)) = (row, ix) else {
            return true;
        };
        if *k != c {
            return true;
        }
        let Some(fh) = fi.face else { return false };
        let f = model.face(fh);
        let mut reach: Option<([N; 3], [N; 3])> = None;
        for lp in loops_of(f) {
            for he in &lp.half_edges {
                let e = model.edge(he.edge);
                let straight = e
                    .surfaces
                    .iter()
                    .all(|&s| matches!(model.surface(s), Surface::Plane { .. }));
                if !straight {
                    return false;
                }
                let Some((rl, rh)) = vertex_reach_rat(paid, model, model.he_start(*he)) else {
                    return false;
                };
                let (rl, rh) = (rl.map(N::of_rat), rh.map(N::of_rat));
                let (lo, hi) = reach.get_or_insert((rl.clone(), rh.clone()));
                for k in 0..3 {
                    lo[k] = lo[k].clone().lesser(rl[k].clone());
                    hi[k] = hi[k].clone().greater(rh[k].clone());
                }
            }
        }
        reach.is_some_and(|(lo, hi)| test(&lo, &hi))
    })
}

/// **A box a lateral face lies in** — a low and a high end on each world axis, each **stated**:
/// `lo − √ρ²` and `hi + √ρ²` as they are ([`nacre_exact::NumDef`]), not a rational rounded past
/// them. A rational end has no room for the root beside a long decimal base — the root's
/// denominator and the base's do not share a width — so a box of rationals refuses where the face
/// is plain. Each reader takes from the statement what it reads: an exact order
/// ([`faces_apart`]), an exact side of another cylinder ([`piece_inside`]), or an `f64` at or
/// beyond the end ([`LateralBox::reach_f64`]).
#[derive(Clone, Debug)]
pub(crate) struct LateralBox {
    pub(crate) lo: [nacre_exact::NumDef; 3],
    pub(crate) hi: [nacre_exact::NumDef; 3],
}

impl LateralBox {
    /// The corner `bits` names: on axis `k` the high end where bit `k` is set, else the low.
    pub(crate) fn corner(&self, bits: usize) -> [nacre_exact::NumDef; 3] {
        std::array::from_fn(|k| {
            if bits >> k & 1 == 0 {
                self.lo[k].clone()
            } else {
                self.hi[k].clone()
            }
        })
    }

    /// Grow to hold `o` too.
    fn widen(&mut self, o: &LateralBox) {
        for i in 0..3 {
            if o.lo[i].cmp_value(&self.lo[i]).is_lt() {
                self.lo[i] = o.lo[i].clone();
            }
            if o.hi[i].cmp_value(&self.hi[i]).is_gt() {
                self.hi[i] = o.hi[i].clone();
            }
        }
    }

    /// Whether the two boxes stand strictly apart, on some axis.
    fn off(&self, o: &LateralBox) -> bool {
        use std::cmp::Ordering::Greater;
        (0..3).any(|k| {
            self.lo[k].cmp_value(&o.hi[k]) == Greater || o.lo[k].cmp_value(&self.hi[k]) == Greater
        })
    }

    /// **Is the rational box `[lo, hi]` strictly beyond this one on some axis?** — exactly: an
    /// end with a root in it is compared as the number it is.
    pub(crate) fn apart_from<N: WorldNum>(&self, lo: &[N; 3], hi: &[N; 3]) -> bool {
        use std::cmp::Ordering;
        (0..3).any(|k| {
            hi[k].stated().cmp_value(&self.lo[k]) == Ordering::Less
                || lo[k].stated().cmp_value(&self.hi[k]) == Ordering::Greater
        })
    }

    /// **A rational box that holds this one** — the `f64` box ([`LateralBox::reach_f64`]) with
    /// each end carried as a rational at or beyond it ([`outward_rat`]). `None` where an end has
    /// no such rational.
    pub(crate) fn outward_rat(&self) -> Option<[[nacre_exact::Rat; 3]; 2]> {
        let (lo, hi) = self.reach_f64();
        let mut ends = [[nacre_exact::Rat::from_int(0); 3]; 2];
        for k in 0..3 {
            ends[0][k] = outward_rat(lo[k], false)?;
            ends[1][k] = outward_rat(hi[k], true)?;
        }
        Some(ends)
    }

    /// **An `f64` box that holds this one** — each low end at or below its value, each high end at
    /// or above.
    pub(crate) fn reach_f64(&self) -> CacheReach {
        (
            std::array::from_fn(|k| self.lo[k].lower_f64()),
            std::array::from_fn(|k| self.hi[k].upper_f64()),
        )
    }
}

/// **The box a lateral face lies in** ([`LateralBox`]).
///
/// The face's reach along each axis is [`lateral_reach`]'s, which knows the face's **arc**, not
/// only its circle: a fillet is a quarter of its cylinder, and the circle's box around it is twice
/// as wide on each axis — wide enough that a plane passing the quarter at a distance cuts the box
/// (a 37° rib beside the fillet plate's corner, worked by hand: the circle's box reached 1.4 past
/// the rib's wall plane where the quarter's box cleared it by 1.6). A reach end carries one radical,
/// `lo − √ρ²` or `hi + √ρ²`, and the box's end is that expression. `None` is a face with no span,
/// or an overflow forming its reach.
pub(crate) fn lateral_box<N: WorldNum>(
    def: &nacre_exact::Cylinder<N>,
    fp: &Footprint<N>,
) -> Option<LateralBox> {
    use nacre_exact::NumDef;
    let end = |k: usize| -> Option<(NumDef, NumDef)> {
        let mut d = N::noughts();
        d[k] = N::int(1);
        let reach = lateral_reach(def, fp, &d)?;
        Some((
            reach.lo.stated().sub(&reach.rho2_lo.stated().sqrt()?),
            reach.hi.stated().add(&reach.rho2_hi.stated().sqrt()?),
        ))
    };
    let [(l0, h0), (l1, h1), (l2, h2)] = [end(0)?, end(1)?, end(2)?];
    Some(LateralBox {
        lo: [l0, l1, l2],
        hi: [h0, h1, h2],
    })
}

impl<N: WorldNum> WorkingCyl<N> {
    /// **The side of `wp`'s plane every lateral face of this cylinder lies on**, strictly —
    /// [`WorkingPlane::misses`] over the corners of all the faces' boxes at once (one cylinder can
    /// hold two faces apart along its axis, and a plane between them has no one side). `None`
    /// when there are no boxes, a corner is not proved off the plane, or the corners straddle it.
    /// The gate's first witness for [`Silence::Beside`] ([`nameless_stance`]); a road past the gate
    /// reads the record ([`WorkingCyl::beside`]) instead.
    ///
    /// `misses` reads a point's `f64` interval and nothing finer, so each box is read as a
    /// rational box that holds it ([`LateralBox::outward_rat`]): a wider box can only straddle
    /// where the stated one clears. A box with no such reading leaves the whole cylinder
    /// unanswered.
    fn clear_of(&self, wp: &WorkingPlane<N>) -> Option<i8> {
        if self.boxes.is_empty() {
            return None;
        }
        let mut corners = Vec::with_capacity(8 * self.boxes.len());
        for b in &self.boxes {
            let ends = b.outward_rat()?;
            corners.extend((0..8usize).map(|bits| {
                nacre_judge::WitnessPoint::at(std::array::from_fn(|k| ends[bits >> k & 1][k]))
            }));
        }
        wp.misses(&corners)
    }
}

/// **Do two reaches provably miss each other?** — one lies wholly beyond the other, at either end.
///
/// Each end is a rational base and a radical, so a gap has to clear **two** roots:
/// `b.lo − √b.rho2_lo > a.hi + √a.rho2_hi` is `g > √p + √q`, which
/// [`nacre_exact::exceeds_root_sum`] answers exactly. `None` is `Rat` overflow forming a gap.
///
/// **Closed against closed**: equality is one face's rim touching the other at a point, which is
/// not clear. The footprint's *span* is read **open** instead, so the disk arm in
/// [`Corner::reaches`] spells its own comparison rather than borrowing this one — the same algebra
/// with the boundary the other way, and folding them together would move one convention silently.
fn reaches_apart<N: WorldNum>(a: &Reach<N>, b: &Reach<N>) -> Option<bool> {
    Some(
        nacre_exact::exceeds_root_sum(
            b.lo.checked_sub(&a.hi)?,
            a.rho2_hi.clone(),
            b.rho2_lo.clone(),
        )? || nacre_exact::exceeds_root_sum(
            a.lo.checked_sub(&b.hi)?,
            b.rho2_hi.clone(),
            a.rho2_lo.clone(),
        )?,
    )
}

/// Is the closed interval `[lo, hi]` (in the reach's own `d·p` units) disjoint from the reach? —
/// [`reaches_apart`] against the reach a rational interval **is**: no radical at either end. The
/// station a plane offers is such an interval of one point.
fn reach_clears<N: WorldNum>(reach: &Reach<N>, lo: N, hi: N) -> Option<bool> {
    let zero = N::int(0);
    reaches_apart(
        &Reach {
            lo,
            hi,
            rho2_lo: zero.clone(),
            rho2_hi: zero,
        },
        reach,
    )
}

/// **Does every lateral face of this cylinder provably miss the plane `n·p + d = 0`?** — whatever
/// the plane's tilt: the oblique arm's whole face question, and the parallel arm's second. The
/// plane's station in `n·p` units is `−d`; a face clears when its reach along `n`
/// ([`lateral_reach`], which reads the face's arc) is disjoint from that one point. An empty span
/// list is "unusable" ([`lateral_spans`]'s doc), never clear; so is overflow.
fn laterals_clear_plane<N: WorldNum>(
    def: &nacre_exact::Cylinder<N>,
    footprints: &[Footprint<N>],
    coeffs: &[N; 4],
) -> bool {
    if footprints.is_empty() {
        return false;
    }
    let n = [coeffs[0].clone(), coeffs[1].clone(), coeffs[2].clone()];
    let Some(station) = N::int(0).checked_sub(&coeffs[3]) else {
        return false;
    };
    footprints.iter().all(|fp| {
        lateral_reach(def, fp, &n)
            .and_then(|reach| reach_clears(&reach, station.clone(), station.clone()))
            == Some(true)
    })
}

/// **How a plane's section stands to a lateral face's boundary** — [`boundary_stand`]'s answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum BoundaryStand {
    /// Every boundary section lies apart from the plane's section, all on one side of it: the
    /// section misses the face's band.
    Clear,
    /// The section crosses a boundary section, is one, or lies between two: it reaches the face's
    /// band.
    Sections,
    /// The section touches a boundary section at one point — a point the two share with no
    /// crossing to name it by.
    Touch,
}

/// **Where the plane `coeffs` stands against a lateral face's boundary sections `boundary`**
/// ([`crate::planes::lateral_boundary_sections`]) — each pair asked the one question
/// ([`nacre_exact::quad::section_meet`]; for two apart, which is higher,
/// [`nacre_exact::quad::section_height_order`] — two circles compare as their heights). The face
/// lies between its boundary sections, so a section apart from all of them and on one side of all
/// misses it; one crossing, coinciding with or between them reaches it; a touch anywhere is
/// [`BoundaryStand::Touch`], which takes precedence. The gate's ([`oblique_section_meet`], and the
/// touch it refuses across the axis too) and the tracer's (`arrangement::trace_on_face`), so the
/// two cannot part. `None` is a plane along the axis among them.
pub(crate) fn boundary_stand<N: WorldNum>(
    def: &nacre_exact::Cylinder<N>,
    boundary: &[[N; 4]],
    coeffs: &[N; 4],
) -> Option<BoundaryStand> {
    use nacre_exact::quad::{
        SectionMeet, SectionOrder, Toward, section_height_order, section_meet,
    };
    let mut side: Option<core::cmp::Ordering> = None;
    let mut reaches = false;
    for w in boundary {
        match section_meet(coeffs, w, def)? {
            SectionMeet::Touch => return Some(BoundaryStand::Touch),
            SectionMeet::Same | SectionMeet::Cross => reaches = true,
            SectionMeet::Apart => {
                // Apart, so ordered with no generator.
                let SectionOrder::Ordered(o) =
                    section_height_order(coeffs, w, def, None, Toward::At)?
                else {
                    return None;
                };
                reaches |= side.is_some_and(|s| s != o);
                side = Some(o);
            }
        }
    }
    Some(if reaches {
        BoundaryStand::Sections
    } else {
        BoundaryStand::Clear
    })
}

/// **Is this loop a whole circle** — one edge that closes on itself, the spelling a rim is read by
/// ([`lateral_spans`]), and not on two cylinders: a closed piece of their curve is no circle?
fn whole_rim(model: &Model, lp: &nacre_topo::Loop) -> bool {
    lp.half_edges.len() == 1 && {
        let e = lp.half_edges[0].edge;
        let [a, b] = model.edge(e).vertices;
        a == b && !on_two_cylinders(model, e)
    }
}

/// Whether the edge lies on two cylinders.
fn on_two_cylinders(model: &Model, e: Handle<nacre_topo::Edge>) -> bool {
    (model.edge(e).surfaces.iter()).all(|&s| matches!(model.surface(s), Surface::Cylinder { .. }))
}

/// **Does oblique class `c` section this cylinder on its own arrangement?** —
/// [`ClassMeet::Sections`]' proof: the plane touches no section a lateral face's boundary rides — a
/// rim's or an arc's, a circle's or an ellipse's ([`boundary_stand`] over
/// [`crate::planes::lateral_boundary_sections`] — a touch is a point the section and that boundary's
/// plane share with no crossing to name it by). Then the class draws the section — a whole ellipse,
/// or arcs of it cut by rims, rulings and the class's other segments — and the tracer reads which
/// from the faces' boundaries. Where the class's faces reach the lateral the section is a line the
/// lateral's chart cuts its cells at like any other; a result face bounded along it carries an
/// elliptical edge. A class whose plane is a boundary section of the face — an operand's own slanted
/// cap — reaches it too.
/// The touch test asks each boundary section whole, also where the face holds only an arc of it (a
/// fillet's quarter): wider than the faces, never narrower. `Some(Clear)` when every face's boundary
/// is missed, `Some(Sections)` when one is reached, `None` when the proof fails — a cylinder with no
/// lateral face row, a face with no readable boundary, a touch.
fn oblique_section_meet<N: WorldNum>(
    model: &Model,
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    ci: usize,
    cyl: &WorkingCyl<N>,
    fps: &[Footprint<N>],
    coeffs: &[N; 4],
) -> Option<ClassMeet<N>> {
    // No lateral face to read is not a clear one (`lateral_spans`' «unusable»).
    if fps.is_empty() {
        return None;
    }
    let mut sectioned = false;
    for (_, cf) in lateral_rows(faces, plane_ix, ci) {
        let boundary = lateral_boundary_sections(model, model.face(cf.face?), &cyl.def)?;
        match boundary_stand(&cyl.def, &boundary, coeffs)? {
            BoundaryStand::Touch => return None,
            BoundaryStand::Sections => sectioned = true,
            BoundaryStand::Clear => {}
        }
        // Where the plane stands to a curve of two cylinders the boundary's sections do not say; it may
        // cut the face there, and a class recorded so that misses it draws nothing on it.
        sectioned |= !pair_neighbours(model, model.face(cf.face?)).is_empty();
    }
    Some(if sectioned {
        ClassMeet::Sections
    } else {
        ClassMeet::Clear
    })
}

/// **Does a plane across the axis touch a boundary section of cylinder `cyl`'s lateral faces at a
/// point?** — the across arm's half of the touch [`oblique_section_meet`] refuses: a slanted rim's
/// highest or lowest point on the plane. Two planes across the axis never touch (their sections are
/// one or apart), so a face bounded by circles alone answers `false`; a face whose boundary cannot
/// be read is left to the tracer, which reads the same boundary and declines by its own name.
fn touches_a_boundary<N: WorldNum>(
    model: &Model,
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    ci: usize,
    cyl: &WorkingCyl<N>,
    coeffs: &[N; 4],
) -> bool {
    lateral_rows(faces, plane_ix, ci).any(|(_, cf)| {
        cf.face.is_some_and(|f| {
            lateral_boundary_sections(model, model.face(f), &cyl.def)
                .and_then(|b| boundary_stand(&cyl.def, &b, coeffs))
                == Some(BoundaryStand::Touch)
        })
    })
}

/// **The face-level clearance for a cylinder pair**: every lateral face of `a` against every
/// lateral face of `b` **of the other solid**, each pair asked by [`pieces_clear`]; the classes
/// clear when **every** such pair does. Then no point of one solid's faces on `b` lies on the other
/// solid's faces on `a`, so the two classes share no face across the operands — the proposition the
/// arrangement needs, which the surface distance ([`nacre_exact::cylinders_clear`]) is only one
/// sufficient condition for. Two faces of one solid are not asked: a valid solid's faces meet only
/// along their edges.
fn lateral_faces_clear<N: WorldNum>(
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    n_a: usize,
    (i, a): (usize, &WorkingCyl<N>),
    (j, b): (usize, &WorkingCyl<N>),
) -> bool {
    // One solid's lateral faces on a class, as the pieces a clearance asks about — none where the
    // solid has no face there.
    let of = |k: usize, side: SolidSide| {
        pieces_of_rows(lateral_rows_of(faces, plane_ix, n_a, k, side.bit())).unwrap_or_default()
    };
    [(SolidSide::A, SolidSide::B), (SolidSide::B, SolidSide::A)]
        .into_iter()
        .all(|(sa, sb)| {
            let (fa, fb) = (of(i, sa), of(j, sb));
            fa.iter()
                .all(|x| fb.iter().all(|y| pieces_clear(&a.def, x, &b.def, y)))
        })
}

/// **A cylinder class's lateral faces as the pieces a clearance asks about** — one footprint per
/// face, or, where [`lateral_footprints`] is empty («unusable», [`lateral_spans`]' doc), one
/// footprint of no span and the whole circle: the class still has faces, and that piece reads as
/// unbounded along anything not perpendicular to the axis. So «every piece is apart» is never an
/// empty truth. The door is for the readers that ask «apart» of the class's faces; the readers that
/// decline on an unusable list (the oblique arm, `faces_apart`, the cut record) read
/// [`lateral_footprints`] and keep that. Built where it is asked, not with the class — the gate's
/// own footprints are lazy for the reason [`wall_faces_clear`] gives.
pub(crate) fn lateral_pieces<N: WorldNum>(
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    k: usize,
) -> Vec<Footprint<N>> {
    pieces_of_rows(lateral_rows(faces, plane_ix, k).map(|(_, cf)| cf))
        .unwrap_or_else(|| pieces_of(Vec::new()))
}

/// [`lateral_pieces`]' rule over footprints [`footprints_of`] read off some lateral faces.
fn pieces_of<N: WorldNum>(v: Vec<Footprint<N>>) -> Vec<Footprint<N>> {
    if v.is_empty() {
        vec![Footprint {
            span: None,
            theta: Theta::Whole,
        }]
    } else {
        v
    }
}

/// **Does a line along cylinder `def`'s axis miss every lateral face of it?** — one predicate,
/// asked by the split of a segment's line that lies on the surface or that the intervals cannot
/// tell from one there, and by the gate of the line two recorded classes meet in
/// ([`line_off_lateral`]): such a line crosses no ruling (they are parallel) and no circle (its
/// class is ∥ the axis), so it touches the lateral only where a face holds its angle.
///
/// **The faces are asked, not the surface**, and only the line's angle: a face's rulings and arcs
/// stand at angles its arc holds, and two lines along the axis on one cylinder at different angles
/// never meet. The span is not read — the angle alone is what the population needs.
///
/// Two bodies. Holding the exact line, the half-space along its own direction ([`Theta::at_line`]
/// as a piece `span: None` × its angle, against each face — [`pieces_clear`]): `Some(true)` off
/// every face, `Some(false)` on one, `None` where the angle has no rational spelling. Holding only a
/// point of the line, or the two planes it is the meet of ([`AxisLine`]), its direction off the
/// axis against each face's arc ([`Judge::axis_line_off_arcs`] — a direction is the same along the
/// whole line, so any point of it will do; the meet of two planes is off as well when it is off the
/// surface): `Some(true)` where that proves the line off, `None` otherwise. A whole lateral
/// (`Theta::Whole`) is the whole turn, so a line of two planes is off it only off the surface, and a
/// face at one direction (`Theta::At`) is not shown clear. Where both bodies can answer, a
/// debug build checks the interval one never proves clear what the exact one does not.
///
/// [`AxisLine`]: nacre_judge::cylinder::AxisLine
pub(crate) fn line_off_faces<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    line: Option<&nacre_exact::quad::MeetLine<N>>,
    interval_line: Option<nacre_judge::cylinder::AxisLine<'_, N>>,
    pieces: &[Footprint<N>],
) -> Option<bool> {
    let interval = || -> bool {
        let Some(at) = interval_line else {
            return false;
        };
        let arcs: Option<Vec<[[N; 3]; 2]>> = pieces
            .iter()
            .map(|fp| match fp.theta.clone() {
                Theta::Arc(a) => Some([a.from, a.to]),
                // A whole lateral holds every direction: two ends pointing one way are the whole
                // turn whichever way that is, so `x` need not be radial, and its dot product with
                // itself does not overflow.
                Theta::Whole => {
                    let x = [N::int(1), N::int(0), N::int(0)];
                    Some([x.clone(), x])
                }
                Theta::At(_) => None,
            })
            .collect();
        arcs.is_some_and(|arcs| jd.axis_line_off_arcs(def, at, &arcs))
    };
    let Some(line) = line else {
        return interval().then_some(true);
    };
    let theta = Theta::at_line(&line.base(), &def.origin(), &def.dir())?;
    let seg = Footprint { span: None, theta };
    let clear = pieces.iter().all(|fp| pieces_clear(def, &seg, def, fp));
    debug_assert!(
        clear || !interval(),
        "the interval body proves a line off the faces the exact one puts it on"
    );
    Some(clear)
}

/// **Do piece `x` of cylinder `a`'s lateral and piece `y` of cylinder `b`'s share no point?** — the
/// one question asked of two pieces of cylinder laterals: a face, an edge (an arc is `[t, t]` × its
/// arc, a ruling its axis span × the whole circle), a line on a cylinder (`span: None` × its
/// angle). Who asks is design 「인구 게이트」's to list. A piece is a [`Footprint`]: its own extent, or —
/// where the extent cannot be stated — `span: None` (unbounded along the axis) or [`Theta::Whole`]
/// (the whole circle), which are the carrier's own extent on that axis and prove only what the
/// carrier would. No caller can hand it a carrier in place of a piece it has.
///
/// `true` is a proof, by a set `S` with `x ⊂ S` and `y ∩ S = ∅`; three kinds of `S` answer, and
/// any one suffices:
/// 1. **A half-space** — the two reaches part along one of [`separating_dirs`] ([`separated`]). The
///    two axes are one question, not two: [`separated`] at `d = m_a` and `d = m_b` asks one
///    piece's **span** against the other's **reach**, both ways round — along its own axis a
///    piece's reach *is* that span (`d ∥ m` leaves no radial term), as [`lateral_reach`] returns.
/// 2. **The other cylinder's open solid** — every corner of one piece's box ([`lateral_box`])
///    strictly inside the other's infinite cylinder. The box is convex and so is the open solid,
///    so the whole box — and the piece in it — is off the other's surface, and so off every piece
///    of it. This is what a piece lying across the inside of another needs: a pin nested crosswise
///    in a larger cylinder lies inside the larger lateral's convex hull, so no plane at all
///    separates the two. The face-level twin of [`nacre_exact::cylinders_nested`], the parallel
///    surfaces' containment. Strictly: a corner on the surface may be a piece point on it
///    — a rim touching the other's lateral from inside.
/// 3. **For parallel axes, the common cross-section** — the arcs miss ([`cross_sections_clear`]).
///
/// Sound for any piece inside the footprint: every reach and box is an enclosure of the footprint,
/// wider than the piece, never narrower. `None` along a direction, a box that cannot be stated, a
/// corner on the surface — each is "not shown", never clear.
pub(crate) fn pieces_clear<N: WorldNum>(
    a: &nacre_exact::Cylinder<N>,
    x: &Footprint<N>,
    b: &nacre_exact::Cylinder<N>,
    y: &Footprint<N>,
) -> bool {
    separating_dirs(a, x, b, y)
        .iter()
        .any(|d| separated(a, x, b, y, d) == Some(true))
        || piece_inside(a, x, b)
        || piece_inside(b, y, a)
        || (nacre_exact::parallel(&a.dir(), &b.dir())
            && cross_sections_clear(a, x, b, y) == Some(true))
}

/// **Is a line on cylinder `def` apart from a face of it?** — the half-space along the line's own
/// direction (its [`Theta::At`], [`separating_dirs`]' candidate), read three ways: `Some(true)` the
/// line is off the face's arc, `Some(false)` on it or on an end, `None` arithmetic. Against a face of
/// its own statement this witness is the whole of [`pieces_clear`]'s answer — the axis directions
/// read a span the line has not, and no face's box lies inside its own cylinder — so the readers
/// that must tell «on the face» from «could not say» (the [`SharedRuling`] record, the tangency
/// rows) ask it here, where [`pieces_clear`] keeps only its `Some(true)`. `None` too for a line
/// with no single direction.
fn line_apart<N: WorldNum>(
    def: &nacre_exact::Cylinder<N>,
    line: &Footprint<N>,
    face: &Footprint<N>,
) -> Option<bool> {
    let Theta::At(v) = &line.theta else {
        return None;
    };
    separated(def, line, def, face, v)
}

/// **Is piece `fp` of cylinder `p`'s lateral strictly inside cylinder `q`'s open solid?** —
/// [`pieces_clear`]'s second witness: every corner of the piece's box ([`lateral_box`]) strictly
/// within `q`'s radius. `false` when the box cannot be stated.
fn piece_inside<N: WorldNum>(
    p: &nacre_exact::Cylinder<N>,
    fp: &Footprint<N>,
    q: &nacre_exact::Cylinder<N>,
) -> bool {
    lateral_box(p, fp).is_some_and(|b| {
        (0..8usize).all(|bits| {
            nacre_exact::cylinder_radial_side_stated(&b.corner(bits), &q.origin(), &q.dir(), q.r2())
                == nacre_exact::Orient::Negative
        })
    })
}

/// **The separating directions a cylinder pair can state rationally** — and why, for two pieces of
/// faces, these are all of them.
///
/// What a footprint describes is a box in `(axis parameter × angle)`, and the boundary of such a
/// face is made of **cap planes** (normal = the axis), **rulings** (direction = the axis) and
/// **arcs**. A separating axis is a face normal or an edge×edge, so the rational candidates are
/// each axis and — for skew axes — the two rulings' cross product, the common perpendicular. What
/// is left out is the arcs' radial continuum, which no rational direction names; the tool for that
/// is [`cross_sections_clear`], and it needs the common cross-section chart that only **parallel**
/// axes have. A piece inside the other's convex hull has no separating plane at all, rational or
/// not; that is [`piece_inside`]'s, the other witness of [`pieces_clear`]. So a pair none of these
/// clears is refused as "not shown to clear", which is true, and completing the test further means
/// the same test on a richer candidate set.
///
/// **The third direction is the face-level twin of a rung above it.** With a whole circle and no
/// span, `d ⊥ m_a` and `d ⊥ m_b` make both reaches `d·o ± r|d|`, so "apart" reads
/// `|d·(o_b − o_a)| > (r_a + r_b)|d|` — [`nacre_exact::cylinders_clear`]'s skew branch, letter for
/// letter.
///
/// Parallel axes have no third direction (the cross product is zero, and the surface rung is the
/// distance rule with its own parallel branch); overflow forming it simply leaves the list short.
///
/// **A piece of one direction names one more: its own radial vector `v`** ([`Theta::At`], a line
/// along the axis on the cylinder). Along `d = v` — perpendicular to the axis, so no span is read —
/// the line reaches the single value `d·o + |v|²`, and a face of the same cylinder whose arc does
/// not hold `v` reaches only `d·o + max(v·from, v·to)` there, which is less: the arc's peak along
/// `v` is at an end, and both ends are other directions of the same radius. So the half-space
/// shows a line off a face's arc apart from the face, and a line on an end ruling (`v = from`)
/// touching it — each reach read about its own statement's axis, whichever way that runs.
fn separating_dirs<N: WorldNum>(
    a: &nacre_exact::Cylinder<N>,
    x: &Footprint<N>,
    b: &nacre_exact::Cylinder<N>,
    y: &Footprint<N>,
) -> Vec<[N; 3]> {
    let (ma, mb) = (a.dir(), b.dir());
    let mut out = vec![ma.clone(), mb.clone()];
    if !nacre_exact::parallel(&ma, &mb)
        && let Some(perp) = nacre_exact::cross3(&ma, &mb)
    {
        out.push(perp);
    }
    for fp in [x, y] {
        if let Theta::At(v) = fp.theta.clone() {
            out.push(v);
        }
    }
    out
}

/// **Do face `x` of `a` and face `y` of `b` provably miss each other along `d`?** — each face's
/// reach along the one direction ([`lateral_reach`]), asked whether they are disjoint. Sound for
/// any `d`: a reach is a bounding interval of the face's projection, and two sets whose
/// projections miss cannot share a point. `None` is "not proved" — an unstatable span, or
/// overflow.
fn separated<N: WorldNum>(
    a: &nacre_exact::Cylinder<N>,
    x: &Footprint<N>,
    b: &nacre_exact::Cylinder<N>,
    y: &Footprint<N>,
    d: &[N; 3],
) -> Option<bool> {
    reaches_apart(&lateral_reach(a, x, d)?, &lateral_reach(b, y, d)?)
}

/// **Two lateral faces on parallel axes: do their rims' arcs miss each other in the common
/// cross-section?**. The chart is `a`'s: `û₁` the reference direction's unit part ⊥
/// the axis, `û₂ = m̂ × û₁` — rational exactly when both norms are (`inv_sqrt_rat`; every prism
/// on a world frame), else `None`. Each face's arc is its angular extent, or the whole circle
/// when none is stated; the question is [`nacre_geom::mixed::arcs_share_a_point`]'s, and a
/// touch is not clear. Sound for any face of the class because the extent is the footprint's
/// bounding arc: wider than a notched face, never narrower. `b`'s arc runs about `b`'s axis, which
/// may be written the other way along the common direction ([`RimArc::about`]).
fn cross_sections_clear<N: WorldNum>(
    a: &nacre_exact::Cylinder<N>,
    x: &Footprint<N>,
    b: &nacre_exact::Cylinder<N>,
    y: &Footprint<N>,
) -> Option<bool> {
    use nacre_geom::mixed::ArcSpec;
    let (o, m, e) = (a.origin(), a.dir(), a.ref_dir());
    let mm = nacre_exact::dot(&m, &m)?;
    let e1 = nacre_exact::off_axis_scaled(&e, &m)?;
    let inv_e1 = nacre_exact::dot(&e1, &e1)?.root_recip()?;
    let inv_m = mm.root_recip()?;
    let u1 = nacre_exact::vec_scale(&e1, &inv_e1)?;
    let u2 = nacre_exact::vec_scale(&nacre_exact::cross3(&m, &e1)?, &inv_m.checked_mul(&inv_e1)?)?;
    let chart = |p: &[N; 3]| -> Option<[N; 2]> {
        let v = nacre_exact::vec_sub(p, &o)?;
        Some([nacre_exact::dot(&v, &u1)?, nacre_exact::dot(&v, &u2)?])
    };
    let spec = |c: &nacre_exact::Cylinder<N>, fp: &Footprint<N>| -> Option<ArcSpec> {
        let centre = chart(&c.origin())?;
        // The 2-D arc court works in `Rat`; a wide square is not judged here (`None`).
        let r2 = N::square_num(c.r2())?;
        let (start, end) = match &fp.theta {
            // One direction is no arc of this court ([`ArcSpec`]'s `start == end` is the whole
            // circle); it names its own separating direction ([`separating_dirs`]).
            Theta::At(_) => return None,
            // The chart turns about `a`'s axis; an arc of `b` is stated about `b`'s.
            Theta::Arc(arc) => {
                let arc = arc.clone().about(&c.dir(), &m);
                (
                    nacre_exact::vec_add(
                        &centre,
                        &[
                            nacre_exact::dot(&arc.from, &u1)?,
                            nacre_exact::dot(&arc.from, &u2)?,
                        ],
                    )?,
                    nacre_exact::vec_add(
                        &centre,
                        &[
                            nacre_exact::dot(&arc.to, &u1)?,
                            nacre_exact::dot(&arc.to, &u2)?,
                        ],
                    )?,
                )
            }
            Theta::Whole => {
                // A whole circle's seam, `centre + (r, 0)`, is a rational point only for a
                // rational radius; without one this pair is not judged here (`None`, the
                // caller's honest road).
                let p = nacre_exact::vec_add(&centre, &[N::square_root(c.r2())?, N::int(0)])?;
                (p.clone(), p)
            }
        };
        let flat = |[x, y]: [N; 2]| Some([x.rat()?, y.rat()?]);
        Some(ArcSpec {
            centre: flat(centre)?,
            r2: r2.rat()?,
            start: flat(start)?,
            end: flat(end)?,
        })
    };
    nacre_geom::mixed::arcs_share_a_point(&spec(a, x)?, &spec(b, y)?).map(|meet| !meet)
}

#[cfg(test)]
#[path = "../tests/cyl_gate/mod.rs"]
mod tests;
