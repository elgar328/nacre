//! **Is this cell of a plane class inside that one?** — the one engine, and the one place a
//! witness for it is named.
//!
//! **Why a module of its own.** The question is answered from two roads — the arrangement's nesting
//! (`arrangement::nest_cells`, `innermost_host`) and the coplanar merge's ownership
//! (`assembly::unify_coplanar_faces`) — and copies per road drift: they held five spellings of
//! «what point may I use as a witness», four of «what does that point say about the target», three
//! of «try them until one decides, and name the failure honestly», and two of the four-arm dispatch
//! itself. An arm that asks a **ring** against a **disk** with a supply one witness kind wide would
//! find nothing for a ring with no three-plane corner and refuse. A plate with every corner
//! filleted has such a cap ring (eight tangencies), and with such an arm could not enter any
//! boolean.
//!
//! Nothing here is new geometry. There is **one** of each predicate, behind a module wall, so
//! another copy cannot be written outside it.

use super::*;
use crate::combinatorics::{self, NodeId, Said, WitnessTally, name_planes};
use crate::planes::WorldNum;
use crate::planes::*;
use crate::tolerant::Judge;
use nacre_exact::{Exact as _, Num};
use nacre_geom::intersect::RingSide;

/// **The circle a ring *is***, when every one of its edges is an arc of one cylinder and they
/// chain the whole way round — `None` otherwise.
///
/// **A cut circle's cell is still a disk, and must be asked a disk's question.** The dispatch
/// calls a cell a `Disk` only where its half-edge is literally a `Circle`; a circle a wall has
/// **split into arcs** arrives as a ring instead, whose corners are pierce points — so the
/// three-plane names come out **empty** and the road refuses with a name about rays it never cast.
/// The shape is the same circle either way, and this is what says so.
///
/// **Why the chain is the whole circle.** Arcs that chain head-to-tail on one cylinder all ride the
/// same circle, and running one way round (`ccw` all equal — a mixed pair would retrace one arc)
/// closes it exactly once. A ring with arcs of two cylinders is a lens or a crescent between them,
/// cut where their traces meet, and no one circle.
///
/// The clauses about the way round and the chain are guards: each states a proposition proved
/// elsewhere — an arrangement keeps no arc twice, and a ring is a chain (measured over 153,798
/// rings) — and a guard that stops holding is how a producer change is meant to surface here rather
/// than two layers down. Over 27,000 engine questions, a ring that *is* a whole circle is **never**
/// the source of one in this corpus (`nesting_probe`).
///
/// A ring with no three-plane corner and no rational one is such a chain, whose own centre answers for
/// it, or a ring only its pierce corners or its points of two cylinders' curve can ask for (the last
/// supplies of [`witnesses`]): a wall panel with no circle at all, a lens.
fn ring_own_circle<'a, N: WorldNum>(
    ring: &'a [combinatorics::RingEdge<N>],
) -> Option<&'a nacre_exact::Cylinder<N>> {
    let n = ring.len();
    if n < 2 {
        return None;
    }
    let arc = |e: &'a combinatorics::RingEdge<N>| match &e.carrier {
        combinatorics::Carrier::Arc(ac) => Some(&**ac),
        _ => None,
    };
    let first = arc(&ring[0])?;
    for (i, e) in ring.iter().enumerate() {
        let a = arc(e)?;
        if a.cyl != first.cyl || a.ccw != first.ccw || e.to != ring[(i + 1) % n].node {
            return None;
        }
    }
    Some(&first.def)
}

/// **Whether the disk cylinder `a` cuts on class `wc` lies inside the disk `b` cuts there.** A
/// section lies inside another iff its rim does, and two whole rims never meet (where two traces of
/// two cylinders meet, both are cut at the point, and neither is whole). So one point of `a`'s rim
/// answers ([`rim_point`]): it is inside cylinder `b` or outside it.
///
/// For parallel axes the two cylinders answer with no point formed: one section is inside the other
/// exactly where one cylinder is strictly inside the other — `r_a < r_b` and the distance between the
/// axes below `r_b − r_a` — whether the class is perpendicular to them (two circles) or oblique (two
/// ellipses), concentric or not.
///
/// **Asked from the arrangement's nesting** ([`cell_in_cell`], a pin's trace under a boss's cap)
/// **and the coplanar merge** (a region whose outer bound is a circle asking which circle holes it
/// owns).
pub(crate) fn disk_in_disk<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    wc: usize,
    a: &nacre_exact::Cylinder<N>,
    b: &nacre_exact::Cylinder<N>,
) -> Result<bool, BoolError> {
    let centre = |def: &nacre_exact::Cylinder<N>| {
        combinatorics::circle_centre_rat(jd, wc, def).map_err(|f| reject(f.reason()))
    };
    let (pa, pb) = (centre(a)?, centre(b)?);
    // Asked after the two centres, so the class is known to meet both axes.
    if !nacre_exact::parallel(&a.dir(), &b.dir()) {
        let at = rim_point(jd, wc, a).ok_or_else(|| reject(RejectReason::WitnessNotRational))?;
        return match combinatorics::stated_point_in_disk(&at, b) {
            RingSide::Inside => Ok(true),
            RingSide::Outside => Ok(false),
            // The two rims share a point, and a rim is cut at every point it shares.
            RingSide::OnBoundary => Err(reject(RejectReason::CylinderStagesDisagree)),
        };
    }
    let (ra2, rb2) = (a.r2(), b.r2());
    if ra2.order(rb2).is_ge() {
        return Ok(false);
    }
    // `dist < r_b − r_a` with the radii as squares: the difference is never formed — the scalar
    // door reads `√rb² > √dist² + √ra²` through the root-sum identity, in integers. `pb` lies on
    // `b`'s axis, so its distance from `a`'s axis is the distance between the parallel axes.
    Ok(
        nacre_exact::cylinders_nested(&pa, &a.dir(), ra2, &pb, rb2)
            == nacre_exact::Orient::Negative,
    )
}

/// A point of the section class `wc` cuts of cylinder `def`: one of the two on the plane through the
/// axis and the cylinder's angular origin. `None` where its arithmetic leaves `Rat`, or the class has
/// no world statement.
fn rim_point<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    wc: usize,
    def: &nacre_exact::Cylinder<N>,
) -> Option<[nacre_exact::NumDef; 3]> {
    use nacre_exact::quad::{CylinderMeet, plane_plane_cylinder};
    let (origin, dir) = (def.origin(), def.dir());
    let through = nacre_exact::cross3(&dir, &def.ref_dir())?;
    let through = nacre_exact::plane_through(&through, &origin)?;
    match plane_plane_cylinder(&jd.world_rat(wc)?, &through, &origin, &dir, def.r2())? {
        CylinderMeet::Pair { line, s } => Some(line.stated_at(&s[1])),
        _ => None,
    }
}

/// **Which cell a question is about** — a loop of the class's arrangement, or a whole disk.
///
/// The two roads that ask this question hold their cells differently (the arrangement by index
/// into its walk's rings and circles, the coplanar merge by `Bound`), so the engine takes neither:
/// it takes the shape itself.
#[derive(Clone, Copy)]
pub(crate) enum Cell<'a, N: Num = nacre_exact::Rat> {
    Ring(&'a [combinatorics::RingEdge<N>]),
    Disk(&'a nacre_exact::Cylinder<N>),
}

/// **Where a witness is, and in what vocabulary** — the 2D sibling of [`combinatorics::Probe`],
/// which does the same job one dimension up (a component's witness carries a ray direction too,
/// which is why the two are not one type).
///
/// A `Named` witness needs no coordinates: a **rotated** class has no rational description, so its
/// points have no rational coordinates at all — the ray road is the only road there, and it runs
/// on names. A name is either kind — three planes, or a pierce
/// point placed by its cylinder on the face plane's meet with each plane of its pair
/// ([`combinatorics::every_ray`]).
#[derive(Clone, Debug)]
enum Where<N: Num = nacre_exact::Rat> {
    Named(NodeId),
    Coord([N; 3]),
    /// A point of two cylinders' curve, or of a section whose rational points are not at hand.
    Stated(Box<[nacre_exact::NumDef; 3]>),
}

/// **A point that can decide a nesting question — and how much it decides.**
///
/// The two loops do not cross, so a point of `a`'s **boundary** settles the question outright:
/// `∂a` is connected and misses `∂b`, so all of `∂a` is on the side that point is on. A point of
/// `a`'s **interior** settles something weaker — «this point is in `b`» — which is *not* the same
/// claim, because `b` may sit inside `a` and then `a`'s interior points are in `b` while `a` is
/// not. Carried as a hand-written second clause on one arm («and the ring is not inside the
/// circle»), that is one copy of the arm away from being left out; as a type, every witness says
/// which kind it is.
enum Witness<N: Num = nacre_exact::Rat> {
    On(Where<N>),
    In(Where<N>),
    /// A witness this cell *has* but whose value could not be formed exactly — checked-`Rat`
    /// overflow, a class with no rational description — and what that says
    /// ([`combinatorics::CentreFail::said`]: [`Said::Silent`] or [`Said::Unformed`], never an
    /// answer). Not the same as having none.
    Unformed(Said),
    /// A witness this cell cannot have, because two stages disagree about the cell — a circle on a
    /// class its cylinder's axis runs along ([`combinatorics::CentreFail::Along`]). Raised, not
    /// noted: the next witness would answer about a cell the class does not carry. **Only where it
    /// is reached**: a ring's supply runs names, then coordinates, then its circle's centre, then
    /// pierce names ([`witnesses`]), so a witness before the centre that answers leaves the fault
    /// unseen.
    Fault(RejectReason),
}

impl<N: WorldNum> Witness<N> {
    /// A centre, or the witness its failure is.
    fn centre(c: Result<[N; 3], combinatorics::CentreFail>) -> Witness<N> {
        match c {
            Ok(c) => Witness::In(Where::Coord(c)),
            Err(f) => match f.said() {
                Ok(said) => Witness::Unformed(said),
                Err(defect) => Witness::Fault(defect),
            },
        }
    }
}

impl Said {
    /// **What the ray road's refusal means for this witness** — [`combinatorics::ray_refusal`]'s
    /// reading, which `named_point_in_face` shares: a witness on the ring and a witness whose rays
    /// could not be cast or walked say nothing, one whose ray needed a value that could not be
    /// formed is [`Said::Unformed`], and the next witness is the remedy for each; a ring's own
    /// fault is raised.
    fn of_ray_error(e: BoolError) -> Result<Said, BoolError> {
        combinatorics::ray_refusal(e).map(|r| r.read().said())
    }
}

/// **A circle's own witnesses: four points on its rim, then its centre.**
///
/// The rim points are `centre ± r·û₁` and `centre ± r·û₂` over the cylinder's rational unit
/// cross-section frame ([`nacre_exact::cyl_unit_frame`]). They are **boundary** witnesses: one
/// that lands strictly inside settles the question at once, where the centre — an interior point —
/// has to ask the converse, and a disk **cannot answer** a converse (`inside`'s `may_ask_interior`
/// skips its one witness, so the reverse descent ends in
/// [`crate::RejectReason::RingHasNoWitness`]).
///
/// **It is the point the kernel already mints.** For a whole circle `crate::construct` states
/// `ref_dir` as `(vertex − centre)/radius`, so `centre + radius·ref_dir` **is** that ring's one
/// vertex, exactly, by construction — the point a seam vertex (`Vertex::OnSeam`) names. What the
/// arrangement drops is the *node*: an uncut circle carries no `NodeId`, which is why the corner
/// supply finds nothing and why this rebuilds the point from the statement instead of reading it.
///
/// **Four, and no pair is droppable.** The walk's parity ray runs along the class chart's `e₁` (a
/// polygon of rational corners abstains nowhere off its boundary, so only the walk can graze), and
/// a rim point shares the centre's ray line exactly when `û ∥ e₁`. `û₁ ⊥ û₂` span the plane ⊥ the
/// axis, so **at most one** of the two pairs can lie on that line — which also means at least one
/// pair always leaves it. Dropping either pair would leave a class with no fresh ray. (The next
/// rung, if four ever graze, is a Pythagorean direction — `((a²−b²)û₁ + 2ab·û₂)/(a²+b²)` is exact
/// and unit with no new square root — and it buys a **new ray line**, which is the thing that is
/// scarce, not a new radical.)
///
/// **Soundness rests on `û·û = 1` exactly**, not on the frame being cheap:
/// `cylinder_radial_side` reduces to `‖m‖²·r²·(û·û − 1)` for any `‖m‖`, so an inexact unit vector
/// would make a rim point a `Witness::On` that is not on the boundary — and `inside` returns from
/// a boundary `In` **without** the converse: a silent wrong answer rather than a refusal. Hence
/// the exact `inv_sqrt_rat` road and the post-conditions below, asserted where the point is made
/// rather than where it is used ([`combinatorics::conjugate_midpoint`]'s rule).
///
/// **The premise that makes these boundary points is guarded, not assumed.** A rim point lies on
/// the *cell* — not merely on the cylinder — because the class plane is ⊥ the axis:
/// `circle_centre_rat` answers for a tilted axis too (it refuses only a class along the axis, a
/// class with no world statement, and width), and `û ⊥ m` does not give `û ⊥ n` unless `m ∥ n`.
/// So the rim is offered only to a class that carries the circle ([`class_carries_circle`]). On an
/// oblique class `ask`'s radial arm is **right** (it reads the solid cylinder, and an elliptical
/// section is exactly the plane's points within `r` of the axis), and so is `disk_in_disk`, which
/// measures the distance between parallel axes, or asks the other cylinder about [`rim_point`].
///
/// A centre that cannot be formed keeps its own cause ([`Witness::centre`]: a class along the
/// axis is a [`Witness::Fault`], geometry and width are [`Witness::Unformed`] saying which); a
/// frame that cannot be formed suppresses the **rim only**, because "this class has no rational
/// description" and "this cylinder's frame has an irrational norm" are different sentences and
/// only the first is the centre's.
fn rim_and_centre<'a, N: WorldNum>(
    jd: &Judge<'a, WorkingPlane<N>>,
    wc: usize,
    def: &nacre_exact::Cylinder<N>,
) -> Vec<Witness<N>> {
    let centre = match combinatorics::circle_centre_rat(jd, wc, def) {
        Ok(c) => c,
        failed => return vec![Witness::centre(failed)],
    };
    let mut out = Vec::with_capacity(5);
    // The rim's guard (`class_carries_circle`) is total and fires on a class sectioning the
    // cylinder obliquely (`CylRecord::Sections`), whose ellipse has none of these four (the centre is
    // the ellipse's either way).
    // The centre formed, so the class has a narrow world statement and `is_some_and` reads it.
    let carries = jd.world_rat(wc).is_some_and(|c| {
        class_carries_circle(&[c[0].clone(), c[1].clone(), c[2].clone()], &def.dir())
    });
    // Rim witnesses at `centre + r·u` need the radius itself; a cell whose squared radius has no
    // rational root is not offered them, as when a witness's arithmetic leaves `i128` below.
    if carries
        && let Some((u1, u2)) = nacre_exact::cyl_unit_frame(&def.dir(), &def.ref_dir())
        && let Some(r) = N::square_root(def.r2())
    {
        let neg = nacre_exact::vec_neg::<N, 3>;
        let at = |u: &[N; 3]| nacre_exact::vec_add(&centre, &nacre_exact::vec_scale(u, &r)?);
        for d in [Some(u1.clone()), neg(&u1), Some(u2.clone()), neg(&u2)] {
            // A point whose arithmetic left `i128` is simply not offered: the cell still has its
            // centre, and calling it `Unformed` would rename the refusal.
            let Some(p) = d.and_then(|d| at(&d)) else {
                continue;
            };
            debug_assert_eq!(
                nacre_exact::quad::cylinder_radial_side(&p, &def.origin(), &def.dir(), def.r2()),
                nacre_exact::Orient::Zero,
                "a rim witness is on its own rim"
            );
            // The guard above makes this unreachable **for its own cause** — a class that
            // is not ⊥ never gets here. It stays because it also catches a broken frame or a
            // centre that is not the axis' meet, which no guard above asks about.
            debug_assert!(
                jd.world_rat(wc).is_none_or(|c| {
                    nacre_exact::point_side(&c, &p) == nacre_exact::Orient::Zero
                }),
                "a rim witness is on the class it is a witness of"
            );
            out.push(Witness::On(Where::Coord(p)));
        }
    }
    // A boundary point answers by itself, where the centre may need the other cell's.
    if out.is_empty()
        && let Some(p) = rim_point(jd, wc, def)
    {
        out.push(Witness::On(Where::Stated(Box::new(p))));
    }
    out.push(Witness::In(Where::Coord(centre)));
    out
}

/// **How many rational boundary witnesses a disk offers** — the count alone, so a test can read it
/// without [`Witness`] and [`Where`] leaving this module. `circle_centre_rat` lives in `combinatorics`
/// rather than here for exactly that reason (*"opening that module's witness atoms … the shape
/// those atoms were made private to prevent"*), and a test's lock is not worth undoing it.
#[cfg(test)]
pub(crate) fn rim_witness_count<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    wc: usize,
    def: &nacre_exact::Cylinder<N>,
) -> usize {
    rim_and_centre(jd, wc, def)
        .iter()
        .filter(|w| matches!(w, Witness::On(Where::Coord(_))))
        .count()
}

/// **Every witness `cell` can offer, in one order, once.**
///
/// Boundary witnesses first and in this order: the corners' three-plane **names** (the ray road,
/// and the only road a class with no world statement has), then the corners' rational coordinates, then the
/// rational **pierce** corners (a fillet tangency), then a whole chord's **midpoint**, then a
/// rational point **inside** an edge whose ends are two solves' roots. Then an interior witness,
/// where there is one: a disk's centre, and a ring that *is* a circle. Then the corners' **pierce
/// names** — boundary points the ray road casts from along the class's meet with each plane of
/// their pair, and the only supply a ring whose every corner is a pierce point on a class with no
/// world statement has (a cylinder's section between two rulings). Last, every corner that can be
/// **stated**, by its coordinates: a point of two cylinders' curve has no other witness, and a pierce
/// name says nothing to a disk: the section, along their axes, of what two rods share has nothing else
/// where its rational points are too wide to form. They come after everything else, so a question
/// another witness answers is answered by that one.
///
/// **A circle has no corner, yet it has boundary points that can be named.** Every supply above
/// reads the *arrangement* — names, nodes, chords, edge interiors — and an uncut circle carries
/// none of those: it arrives here as a `CylinderRat` and nothing else, and the contributions
/// merged onto it upstream state no `NodeId`. Its boundary points are **geometric**: four exactly
/// rational ones where the class is across the axis and the radius is rational, else one that need not
/// be ([`rim_and_centre`], [`rim_point`]).
///
/// **Lazy on purpose.** The corpus asks this question 33,781 times in one census pass, and every
/// kind after the first is a `pierce_meet` solve. The name that decides is almost always the first
/// one offered (measured: 23,581 of 24,449 ring questions), so nothing after it should be built.
fn witnesses<'a, N: WorldNum>(
    jd: &'a Judge<'a, WorkingPlane<N>>,
    cyls: &'a [crate::planes::WorkingCyl<N>],
    wc: usize,
    cell: Cell<'a, N>,
) -> Box<dyn Iterator<Item = Witness<N>> + 'a> {
    // The interior witness of a ring that turned out to be a whole circle: its centre. (A
    // `Cell::Disk` goes through `rim_and_centre`.)
    let centre_of = |def: &nacre_exact::Cylinder<N>| {
        Witness::centre(combinatorics::circle_centre_rat(jd, wc, def))
    };
    match cell {
        // A circle's rim points are exact, so a disk's supply is not the centre alone. The
        // wrapper does **not** buy laziness: `inside`'s `for` always polls once, so the closure
        // always runs. It is the shape the ring arm needs when the two supplies fold into one,
        // kept the same on both sides so that fold is a move and not a rewrite. The cost — five
        // points where the centre alone is one — has not been measured.
        Cell::Disk(def) => {
            Box::new(std::iter::once_with(move || rim_and_centre(jd, wc, def)).flatten())
        }
        Cell::Ring(r) => {
            let named = r.iter().filter_map(|e| {
                combinatorics::three_plane_name(e.node).map(|_| Witness::On(Where::Named(e.node)))
            });
            let coords = r.iter().flat_map(move |e| {
                combinatorics::edge_witness_points(jd, cyls, e)
                    .map(|p| Witness::On(Where::Coord(p)))
            });
            // A ring that is a whole circle has the four exact rim points `rim_and_centre` gives
            // a `Cell::Disk`, yet this arm offers only the centre — two arms of one supply reading
            // differently, which this module exists to prevent. **Deliberately:** such a ring
            // never sources an engine question in this corpus (`ring_own_circle`'s note), so the
            // rim would be built for nobody; its centre answers as an interior witness, and that
            // is enough for every row measured. The arm is also eager — `Option::map` runs
            // `centre_of` before this iterator is polled, against "lazy on purpose" above — and
            // folding both arms onto `rim_and_centre` fixes that in the same move.
            let centre = ring_own_circle(r).map(centre_of).into_iter();
            let pierce = r.iter().filter_map(|e| {
                combinatorics::pierce_name(e.node).map(|_| Witness::On(Where::Named(e.node)))
            });
            let stated = r.iter().filter_map(|e| {
                let at = combinatorics::stated_node(jd, cyls, e.node)?;
                Some(Witness::On(Where::Stated(Box::new(at))))
            });
            Box::new(
                named
                    .chain(coords)
                    .chain(centre)
                    .chain(pierce)
                    .chain(stated),
            )
        }
    }
}

/// **What this witness says about that cell** — the one place a point is ranked against a target.
fn ask<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    wc: usize,
    w: &Where<N>,
    target: Cell<'_, N>,
) -> Result<Said, BoolError> {
    let disk = |side: RingSide| match side {
        RingSide::Inside => Said::In,
        RingSide::Outside => Said::Out,
        // On the rim: this witness says nothing, the next may — one reading for the ring and
        // the disk alike.
        RingSide::OnBoundary => Said::Abstain,
    };
    Ok(match (w, target) {
        (Where::Named(n), Cell::Ring(rb)) => {
            #[expect(
                clippy::disallowed_methods,
                reason = "one witness's answer; the retry over witnesses is `cell_inside`'s loop"
            )]
            let inside = combinatorics::point_in_ring(jd, cyls, wc, *n, rb);
            match inside {
                Ok(true) => Said::In,
                Ok(false) => Said::Out,
                // What the road's refusal means is read in one place (`combinatorics::ray_refusal`).
                Err(e) => match Said::of_ray_error(e)? {
                    // A name the ray road could not read is asked the ring's box alone — as an
                    // interval it has no rational ray plane to solve an arc step against — the
                    // filter the coordinate arm below asks first.
                    Said::Abstain | Said::Unformed
                        if crate::planes::silent_among(cyls, &name_planes(jd, *n)) =>
                    {
                        combinatorics::silent_name_by_box(jd, cyls, wc, *n, rb)
                    }
                    said => said,
                },
            }
        }
        // The one coordinate reading of a ring: it reads a silent class's ring by its box and then
        // by the walk over its corners' intervals, and names a value it could not form; a straight
        // ring too short to bound anything is a producer defect and is raised, as the ray road's
        // reading raises it.
        (Where::Coord(p), Cell::Ring(rb)) => {
            combinatorics::rational_point_in_ring(jd, cyls, wc, p, rb)?
        }
        (Where::Named(n), Cell::Disk(def)) => {
            // A pierce name abstains against a disk: the shortcut below rests on a class of the
            // name lying on one of the cell's faces, which a pierce pair chosen in a pencil need
            // not.
            let Some(t) = combinatorics::three_plane_name(*n) else {
                return Ok(Said::Abstain);
            };
            // **A corner on a class the gate proved apart from this disk's cylinder is outside
            // the disk, exactly** — here, and not in the shared reading below: the corner lies on
            // a face of that class (a class's segments are its faces met by the cell's plane),
            // those faces stand apart from the lateral boxes, and the disk lies in the box its rim
            // does. A `Sectioned` class reads the same: the chord it cuts from a disk lies on its
            // own arrangement, and the disk's cells on the arrangement of the class ⊥ the axis, so
            // a corner of such a cell that names the sectioned class comes from one of its faces.
            // The premise is «a corner named by the class lies on one of its faces»: an alias that
            // put the class into the name of a point off its faces would break it unseen. The
            // gate's shared lines do fold such names — a point on a cylinder's rim into a
            // three-plane name with a class of no world statement (`Aliases::record_shared_ruling`,
            // `Aliases::record_graze_line`) — and what keeps this reading honest is the
            // representative: a point on a cylinder is represented by its pierce name, which the arm
            // abstains from above. A class proved `Beside` the cylinder needs no such premise and is
            // read by the shared rule.
            let apart = cyls
                .iter()
                .find(|cy| cy.def.same_numbers(def))
                .is_some_and(|cy| t.iter().any(|&k| cy.is_silent(k) && cy.beside(k).is_none()));
            if apart {
                return Ok(Said::Out);
            }
            match combinatorics::named_point_in_disk(jd, cyls, *n, def) {
                Some(side) => disk(side),
                None => Said::Unformed,
            }
        }
        (Where::Coord(p), Cell::Disk(def)) => disk(combinatorics::point_in_disk(p, def)),
        (Where::Stated(p), Cell::Ring(rb)) => {
            combinatorics::stated_ring_side(jd, cyls, wc, p, rb)?.said()
        }
        (Where::Stated(p), Cell::Disk(def)) => disk(combinatorics::stated_point_in_disk(p, def)),
    })
}

pub(crate) fn cell_inside<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    wc: usize,
    a: Cell<'_, N>,
    b: Cell<'_, N>,
) -> Result<bool, BoolError> {
    inside(jd, cyls, wc, a, b, true)
}

fn inside<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    wc: usize,
    a: Cell<'_, N>,
    b: Cell<'_, N>,
    // **The converse is asked one level deep and no further.** An interior witness of `a` that
    // lands in `b` leaves the question open, and `b`'s **boundary** witnesses settle it; if `b`
    // has none, the honest answer is the refusal below — not a second descent, which two cells
    // that each offer only an interior point (two rings that are both whole circles) would turn
    // into an infinite one.
    may_ask_interior: bool,
) -> Result<bool, BoolError> {
    // **The list is one list, and it is walked to the end.** Answering a ring target on names
    // **alone** once it names any probe would cut it short — and refuse a ring whose every ray
    // grazed with coordinates still in hand. That is a fact about a *road*, not about whether `a`
    // is inside `b`, and the premise that lets it go is measured, not assumed: where both roads
    // can answer they agree (`the_two_roads_never_disagree`).
    let mut said = WitnessTally::default();
    for w in witnesses(jd, cyls, wc, a.clone()) {
        let (p, interior) = match w {
            Witness::Unformed(s) => {
                said.note(&s);
                continue;
            }
            Witness::Fault(defect) => return Err(reject(defect)),
            Witness::On(p) => (p, false),
            Witness::In(p) => {
                if !may_ask_interior {
                    continue;
                }
                (p, true)
            }
        };
        match ask(jd, cyls, wc, &p, b.clone())? {
            // A point of `a` outside `b`: whether it is a boundary point or an interior one, `a`
            // is not inside `b`.
            Said::Out => return Ok(false),
            Said::In if !interior => return Ok(true),
            Said::In => return Ok(!inside(jd, cyls, wc, b, a, false)?),
            other => said.note(&other),
        }
    }
    Err(reject(said.reason()))
}

/// **The arrangement's adapter onto [`cell_inside`]** — its cells arrive as indices into the
/// walk's rings and circle defs, and two questions are settled before a witness is asked.
///
/// **The indices are the caller's; the shapes are not** — [`Cell`]'s rule one level up: this is
/// handed the exact statement of each circle, never the vessel the arrangement merged it in.
///
/// `Ok(None)` is *not comparable*: two polygons that **share a node** touch rather than nest (a
/// shared node is a split point, and that also excludes a contour's own `+1` partner, which
/// carries the same ring). It is a **ring-ring** rule and stays one: the disk arms do not ask it,
/// and hoisting it into the engine would answer «not comparable» where they answer — and would
/// change the coplanar merge, the engine's other road, whose rings do share nodes. Whether the
/// asymmetry is right is an open question of its own.
///
/// **The engine's precondition holds here structurally**: these cells are faces of one class's
/// DCEL, and the split gave every crossing a vertex — so two of their loops cannot cross, they can
/// only nest or share nodes.
///
/// `crate::arrangement::cells::nest_cells` asks it of (contour, `+1` cell) to find hosts and
/// `innermost_host` of (host, host) to order them.
#[allow(clippy::too_many_arguments)]
pub(crate) fn cell_in_cell<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    wc: usize,
    rings: &[Vec<combinatorics::RingEdge<N>>],
    circle_defs: &[&nacre_exact::Cylinder<N>],
    circle_ix: &[Option<usize>],
    a: usize,
    b: usize,
) -> Result<Option<bool>, BoolError> {
    // **The route is one named decision.** Spelled as three fall-throughs with the instrument
    // below sitting above all of them, most of its rows describe questions no witness is asked
    // for (`nesting_probe`'s note measures how many), and a row that says "the source had N
    // witnesses" about a question answered by a shared node, or by two disks, is a lie the audit
    // tests then read.
    let route = if circle_ix[a].is_none() && circle_ix[b].is_none() {
        let (ra, rb) = (&rings[a], &rings[b]);
        if ra.iter().any(|e| rb.iter().any(|f| f.node == e.node)) {
            Route::SharedNode
        } else {
            Route::Engine
        }
    } else if let (Some(ca), Some(cb)) = (circle_ix[a], circle_ix[b]) {
        Route::DiskPair { ca, cb }
    } else {
        Route::Engine
    };
    #[cfg(test)]
    if nesting_probe::on() {
        let inv = |i: usize| -> (usize, usize, usize, usize, usize, bool) {
            if circle_ix[i].is_some() {
                return (0, 0, 0, 0, 0, false);
            }
            let r = &rings[i];
            (
                r.iter()
                    .filter(|e| combinatorics::three_plane_name(e.node).is_some())
                    .count(),
                r.iter()
                    .filter(|e| combinatorics::node_coords_rat(jd, e.node).is_some())
                    .count(),
                r.iter()
                    .filter(|e| combinatorics::pierce_coords_rat(jd, cyls, e.node).is_some())
                    .count(),
                r.iter()
                    .filter(|e| combinatorics::conjugate_midpoint(jd, cyls, e).is_some())
                    .count(),
                r.iter()
                    .filter(|e| combinatorics::pierce_ends_between(jd, cyls, e).is_some())
                    .count(),
                ring_own_circle(r).is_some(),
            )
        };
        let (named, coords, pierce, chord, edge, circle) = inv(a);
        // `inv` speaks a *ring's* vocabulary, so a disk reads all zeros there; its rim is its
        // supply, so the row says how many it offered.
        let rim = match circle_ix[a] {
            Some(c) => rim_and_centre(jd, wc, circle_defs[c])
                .iter()
                .filter(|w| matches!(w, Witness::On(_)))
                .count(),
            None => 0,
        };
        // Where both roads can answer, ask both — the premise under test.
        let roads = (|| {
            if circle_ix[a].is_some() || circle_ix[b].is_some() {
                return None;
            }
            let (ra, rb) = (&rings[a], &rings[b]);
            // Through the engine's own per-witness door, so the comparison is between the two
            // **roads** and not between two hand-written loops: the first name that decides
            // against the first coordinate that decides.
            let decided = |w: Where<N>| match ask(jd, cyls, wc, &w, Cell::Ring(rb)) {
                Ok(Said::In) => Some(true),
                Ok(Said::Out) => Some(false),
                Ok(Said::Abstain | Said::Unformed | Said::Silent) | Err(_) => None,
            };
            let by_name = ra
                .iter()
                .filter(|e| combinatorics::three_plane_name(e.node).is_some())
                .find_map(|e| decided(Where::Named(e.node)))?;
            let by_coord = ra
                .iter()
                .flat_map(|e| combinatorics::edge_witness_points(jd, cyls, e))
                .find_map(|p| decided(Where::Coord(p)))?;
            Some((by_name, by_coord))
        })();
        nesting_probe::push(nesting_probe::Row {
            a_disk: circle_ix[a].is_some(),
            b_disk: circle_ix[b].is_some(),
            b_mixed: circle_ix[b].is_none() && combinatorics::ring_is_mixed(&rings[b]),
            named,
            coords,
            pierce,
            chord,
            edge,
            circle,
            rim,
            route,
            roads,
        });
    }
    // **Two disks are not a witness question at all** (`disk_in_disk`). Answering `None` here
    // leaves two disk cells unnested and *silently* keeps both operands' caps: a pin stacked on a
    // boss fuses into **two** untouched bodies.
    match route {
        Route::SharedNode => Ok(None),
        Route::DiskPair { ca, cb } => {
            disk_in_disk(jd, wc, circle_defs[ca], circle_defs[cb]).map(Some)
        }
        Route::Engine => {
            let cell = |i: usize| match circle_ix[i] {
                Some(c) => Cell::Disk(circle_defs[c]),
                None => Cell::Ring(&rings[i]),
            };
            cell_inside(jd, cyls, wc, cell(a), cell(b)).map(Some)
        }
    }
}

/// **Which road answers a nesting question** — named because the instrument has to say so, and
/// because a rule spelled at the pierce and again at the probe is two rules
/// (`nesting_probe::Row::route`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Route {
    /// Two loops that share a node touch rather than nest: not comparable, no witness asked.
    SharedNode,
    /// Two disks ([`disk_in_disk`]). It carries the two circle indices rather than letting the arm
    /// re-derive them — the decision already knows them, and a second
    /// `let … else { unreachable!() }` would be the rule spelled twice.
    DiskPair { ca: usize, cb: usize },
    /// The witness engine ([`cell_inside`]).
    Engine,
}

/// **What every nesting question is asked with** (test-only).
///
/// **A row is not a population, and for two reasons — both measured.**
/// 1. **Most rows are about questions no witness was asked for.** This pushes from
///    [`cell_in_cell`], which answers by [`Route`]: a shared node, two disks, or the engine.
///    Over the lib suite 84% of the questions are answered by one of the first two, so roughly
///    **five of every six rows** describe an offer nobody read. Filter on [`Row::route`] before counting anything, and never read a raw
///    row count as a population (the rule `reject_census` states for raises, one layer in).
/// 2. **The merge road is invisible.** `boolean` calls [`cell_inside`] directly, so those
///    questions never pass here at all — sampled at **~1% of engine questions in the lib suite and
///    ~3% in census**, which is why this is a footnote rather than the headline.
///
/// **The defect this instrument watches for is invisible to a reject count**: a corpus that never
/// puts a **ring with no three-plane corner** against a **disk** never fires the truncated arm the
/// `nesting` module doc describes. So the instrument measures the **population**: for each
/// question, what the source cell had to offer and which road could answer.
///
/// Recorded only for work a test asked to own (`ledger::owned`): describing a question's **supply**
/// is not cheap and the suite asks tens of thousands of questions, and the road-agreement column
/// runs *both* roads where both are available — work no ordinary test should pay for.
#[cfg(test)]
pub(crate) mod nesting_probe {
    use crate::ledger::Ledger;

    /// One question, as it arrived.
    #[derive(Clone, Copy, Debug)]
    pub(crate) struct Row {
        pub a_disk: bool,
        pub b_disk: bool,
        pub b_mixed: bool,
        /// `a`'s witnesses by kind. `chord` and `edge` are two arms of
        /// [`combinatorics::edge_interior_points`], one rule; the breakdown is kept because a
        /// *count per kind* is not a spelling of the rule.
        pub named: usize,
        pub coords: usize,
        pub pierce: usize,
        pub chord: usize,
        pub edge: usize,
        pub circle: bool,
        /// A **disk's** supply, which the ring counts above cannot describe: how many rim
        /// witnesses it offered. `0` for a ring, including one that is a whole circle.
        pub rim: usize,
        /// **Which road answered.** Only [`super::Route::Engine`] rows have a witness asked of
        /// them; the counts above describe an offer nobody read on the other two, which are most
        /// rows (`nesting_probe`'s note), so a population read off rows unfiltered is wrong.
        pub route: super::Route,
        /// Where **both** roads could answer, what each said — the direct measurement of the
        /// engine's premise, that any witness gives the same answer.
        pub roads: Option<(bool, bool)>,
    }

    /// One row per question, owned by the test whose work asked it.
    pub(crate) static ROWS: Ledger<Row> = Ledger::new();

    /// Whether to record here at all (the module note says why only an owning test does).
    pub(crate) fn on() -> bool {
        crate::ledger::owned_thread()
    }

    pub(crate) fn push(r: Row) {
        ROWS.push(r);
    }
}

#[cfg(test)]
#[path = "tests/nesting.rs"]
mod tests;
