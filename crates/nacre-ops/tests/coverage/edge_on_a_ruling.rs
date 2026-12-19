//! **One solid's edge on a ruling of the other's cylinder.**
//!
//! Two planes along a cylinder's axis meet in a line along it, so where a prism's corner lies on
//! the cylinder, the prism's edge there lies on a ruling — the whole line, not a point. Two
//! families put it there:
//!
//! - **two secant walls**: both of `B`'s walls at the corner cut `A`'s lateral, one entering `A`;
//! - **a tangent wall and a secant one — the keyhole**: a box as wide as the cylinder's diameter,
//!   its side walls tangent, its corners on the circle. The commonest shape of the two.
//!
//! Both families build.
//!
//! Plus the shapes whose corner stands on `A`'s rim: both walls entering `A` (an inward wedge —
//! its `A − B` touches itself along the line, a refusal by name) and a corner touching `A` from
//! outside (a line contact, a tangent side), which builds — see
//! [`a_vertex_on_a_cap_circle_builds_or_is_refused_by_name`]. And a V-notch whose apex lies on
//! the lateral — a box round `A`, the two walls opening away from the axis: its `B − A` touches
//! itself along the line, a refusal by name — see
//! [`a_notch_whose_apex_is_on_a_lateral_builds_or_is_refused_by_name`]. And an inward wedge whose
//! apex line a third plane of `B` runs through, met first from the lateral — see
//! [`an_inward_wedge_with_a_third_plane_through_its_apex_line`].
//!
//! And the shapes whose line is `A`'s own edge, where its lateral ends on a flat: a wall tangent
//! to the cylinder there — ending on the edge or running across it, on a half cylinder and on a
//! half bore, from inside or outside, it builds or is refused by name where the result touches
//! itself — see
//! [`a_tangent_wall_on_a_flats_edge_builds_or_is_refused`],
//! [`a_tangent_wall_on_a_flats_edge_from_outside_builds_or_is_refused`] and
//! [`a_tangent_wall_on_a_half_bores_edge_builds`]; ending there beside a secant of
//! `B`'s own, three planes on one line, it builds ([`three_planes_on_a_laterals_own_edge_build`]);
//! and a wall through that edge from the side `A` does not fill — see
//! [`a_body_touching_itself_along_a_laterals_own_edge_is_refused`]. And the line running through
//! `A`'s lateral where `B` ends on it with one side tangent and one across, into a notch or a bore,
//! and past the notch over a plane through the line — see
//! [`a_tangent_wall_ending_on_a_line_the_lateral_runs_through`]. And `A`'s face ending on its own
//! tangent ruling, a cusp's floor or a fillet's wall, with `B` meeting the line from beyond the
//! wall: it builds — see [`a_body_meeting_a_tangent_ruling_from_beyond_its_wall_builds`].
//!
//! Every family runs over both frames (the world and [`pythagorean_frame`]), the polygon as
//! written and rotated by one vertex (which reorders the plane classes), and four placements
//! of `B` along `A`'s axis ([`Height`]).

use crate::common::*;
use nacre_math::Point3;
use nacre_ops::{BoolError, BoolKind, Profile2d, RejectClass, RejectReason, boolean};
use nacre_store::Handle;
use nacre_topo::{Model, Solid};

/// Where `B` stands along `A`'s axis — `A` spans `0…2` on the frame.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Height {
    /// On `A`'s base cap.
    OnBase,
    /// Inside `A`'s span.
    Inside,
    /// Past `A`'s top.
    PastTop,
    /// Past both of `A`'s caps.
    PastBoth,
}

impl Height {
    const ALL: [Height; 4] = [
        Height::OnBase,
        Height::Inside,
        Height::PastTop,
        Height::PastBoth,
    ];

    /// `B`'s `(lift, height)` on the frame.
    fn span(self) -> (f64, f64) {
        match self {
            Height::OnBase => (0.0, 1.0),
            Height::Inside => (0.5, 1.0),
            Height::PastTop => (0.5, 2.0),
            Height::PastBoth => (-0.5, 3.0),
        }
    }

    /// The height `A` and `B` share.
    fn shared(self) -> f64 {
        let (lift, height) = self.span();
        (lift + height).min(2.0) - lift.max(0.0)
    }
}

/// One placement of `B` against `A` — what the six booleans of [`every_six`] share. The facts
/// travel as values; `Display` is the label, for messages only.
#[derive(Clone, Copy, Debug)]
struct Placement<'q> {
    family: &'q str,
    /// `B`'s profile as written (its area does not depend on the vertex order).
    quad: &'q [[f64; 2]],
    tilted: bool,
    rotated: bool,
    height: Height,
}

impl Placement<'_> {
    /// `|B|`.
    fn b_volume(&self) -> f64 {
        let q = self.quad;
        let area = (0..q.len())
            .map(|k| {
                let (p, r) = (q[k], q[(k + 1) % q.len()]);
                p[0] * r[1] - r[0] * p[1]
            })
            .sum::<f64>()
            .abs()
            / 2.0;
        area * self.height.span().1
    }
}

impl std::fmt::Display for Placement<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (lift, height) = self.height.span();
        write!(
            f,
            "{}, tilted = {}, rotated = {}, {:?} (lift = {lift}, height = {height})",
            self.family, self.tilted, self.rotated, self.height
        )
    }
}

/// One boolean of a [`Placement`]: the operation and whether `B` comes first.
struct Case<'a, 'q> {
    placement: &'a Placement<'q>,
    kind: BoolKind,
    swapped: bool,
}

impl std::fmt::Display for Case<'_, '_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}, {:?} swapped = {}",
            self.placement, self.kind, self.swapped
        )
    }
}

/// Every boolean of `A` (extruded over `a`) against the prism over each of `quads`, over both
/// frames, both vertex orders and every [`Height`], handed to `check` as a [`Case`]. Returns how
/// many booleans ran.
fn every_placement<'q>(
    a: fn() -> Profile2d,
    quads: &[(&'q str, &'q [[f64; 2]])],
    mut check: impl FnMut(&Case<'_, 'q>, &mut Model, Result<Vec<Handle<Solid>>, BoolError>),
) -> usize {
    let mut ran = 0;
    for tilted in [false, true] {
        for &(family, quad) in quads {
            for rotated in [false, true] {
                let mut written = quad.to_vec();
                if rotated {
                    written.rotate_left(1);
                }
                for height in Height::ALL {
                    let placement = Placement {
                        family,
                        quad,
                        tilted,
                        rotated,
                        height,
                    };
                    let (lift, tall) = height.span();
                    for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
                        for swapped in [false, true] {
                            let (mut m, x, y) = a_solid_and_a_placed_prism(
                                |m| {
                                    if tilted {
                                        pythagorean_frame(m, Point3::from_array([0.0; 3]))
                                    } else {
                                        nacre_ops::SketchFrame::world(m, nacre_exact::Axis::Z)
                                    }
                                },
                                a(),
                                &written,
                                lift,
                                tall,
                            );
                            let (x, y) = if swapped { (y, x) } else { (x, y) };
                            let got = boolean(&mut m, kind, x, y);
                            let case = Case {
                                placement: &placement,
                                kind,
                                swapped,
                            };
                            check(&case, &mut m, got);
                            ran += 1;
                        }
                    }
                }
            }
        }
    }
    ran
}

/// One placement's six booleans, in the order `A ∪ B`, `B ∪ A`, `A − B`, `B − A`, `A ∩ B`,
/// `B ∩ A`: each built result as `(bodies, volume)` — validated here — or the refusal's reason.
type Six = [Result<(usize, f64), RejectReason>; 6];

/// Every placement of the prism over each of `quads` against `A` over `a`, as in
/// [`every_placement`], gathered into [`Six`] per [`Placement`].
fn every_six<'q>(
    a: fn() -> Profile2d,
    quads: &[(&'q str, &'q [[f64; 2]])],
) -> Vec<(Placement<'q>, Six)> {
    let mut out: Vec<(Placement<'q>, Six)> = Vec::new();
    let mut cur: Vec<Result<(usize, f64), RejectReason>> = Vec::new();
    every_placement(a, quads, |c, m, got| {
        cur.push(match got {
            Ok(solids) => {
                let vs = nacre_validate::validate(m);
                assert!(vs.is_empty(), "{c}: {vs:?}");
                let v = solids.iter().map(|&s| volume(m, s)).sum();
                drawn(c, m, &solids, v);
                Ok((solids.len(), v))
            }
            Err(BoolError::Rejected { reason, .. }) => Err(reason),
            Err(e) => panic!("{c}: {e:?}"),
        });
        if cur.len() == 6 {
            let six: Six = std::mem::take(&mut cur).try_into().expect("six booleans");
            out.push((*c.placement, six));
        }
    });
    out
}

/// The volume identities a wrong answer `validate` cannot see would break, wherever the booleans
/// they need built: `Fuse + Common = |A| + |B|`, `(A − B) + Common = |A|`, `(B − A) + Common =
/// |B|`, and each pair of swapped operands alike.
fn identities(p: &Placement<'_>, six: &Six) {
    identities_with(p, six, 2.0 * std::f64::consts::PI);
}

/// [`identities`] for an `A` of volume `a`.
fn identities_with(p: &Placement<'_>, six: &Six, a: f64) {
    let b = p.b_volume();
    let v = |i: usize| six[i].as_ref().ok().map(|&(_, v)| v);
    for (x, y) in [(0, 1), (4, 5)] {
        if let (Some(r), Some(q)) = (v(x), v(y)) {
            assert!((r - q).abs() < 1e-9, "{p}: {x} vs {y}: {r} vs {q}");
        }
    }
    for (i, want) in [(0, a + b), (2, a), (3, b)] {
        if let (Some(r), Some(c)) = (v(i), v(4)) {
            assert!(
                (r + c - want).abs() < 1e-9,
                "{p}: [{i}] + Common = {}, want {want}",
                r + c
            );
        }
    }
}

/// **Two secant walls, one entering `A` — the corner on the rim's seam (`(1, 0)`, `θ = 0` on
/// both frames) and off it (`(0.8, −0.6)`).** Every boolean builds one body, valid, and the
/// volumes add up; on the seam, `A ∩ B` is the circular segment beyond the slanted wall
/// `0.8x + y = 0.8` (its distance from the axis `d = 0.8/√1.64`, area `acos d − d·√(1 − d²)`)
/// over the height the two solids share. A corner `0.001` off the lateral builds as well.
#[test]
fn a_corner_entering_a_lateral_builds() {
    let on_the_seam: &[[f64; 2]] = &[[-1.0, 1.6], [1.0, 0.0], [3.0, 0.0], [3.0, 3.6]];
    let off_the_seam: &[[f64; 2]] = &[[-1.0, 1.6], [0.8, -0.6], [3.0, -0.6], [3.0, 3.6]];
    let all = every_six(
        unit_disk,
        &[("on the seam", on_the_seam), ("off the seam", off_the_seam)],
    );
    assert_eq!(all.len(), 2 * 2 * 2 * 4, "the family");
    let d = 0.8 / 1.64f64.sqrt();
    let segment = d.acos() - d * (1.0 - d * d).sqrt();
    for (p, six) in &all {
        for (i, r) in six.iter().enumerate() {
            match r {
                Ok((1, _)) => {}
                other => panic!("{p}: [{i}] {other:?}"),
            }
        }
        identities(p, six);
        if p.family == "on the seam" {
            let common = six[4].as_ref().expect("built").1;
            let want = segment * p.height.shared();
            assert!(
                (common - want).abs() < 1e-9,
                "{p}: Common {common}, want {want}"
            );
        }
    }
    let off: &[[f64; 2]] = &[[-1.0, 1.6], [1.0, 0.001], [3.0, 0.001], [3.0, 3.6]];
    every_placement(unit_disk, &[("0.001 off", off)], |c, _, got| {
        got.unwrap_or_else(|e| panic!("{c}: {e:?}"));
    });
}

/// **The keyhole**: the box `[−1, 1] × [0, 3]` against the unit cylinder — its walls `x = ±1`
/// tangent, its wall `y = 0` through the axis, its corners `(±1, 0)` on the circle. Every boolean
/// builds one body, valid, and the volumes add up; `A ∩ B` is the half disk over the height the
/// two share. At the caps the rim's arc and the tangent wall leave each corner tangent and the
/// same way (ordered by the arc's bending), `B − A`'s cap has a cusp there, and the tangency's
/// verdict leaves the line — an edge of both solids' faces — to the assembly's structure.
#[test]
fn a_keyhole_builds() {
    let keyhole: &[[f64; 2]] = &[[-1.0, 0.0], [1.0, 0.0], [1.0, 3.0], [-1.0, 3.0]];
    let all = every_six(unit_disk, &[("the keyhole", keyhole)]);
    assert_eq!(all.len(), 2 * 2 * 4, "the family");
    let half_disk = std::f64::consts::PI / 2.0;
    for (p, six) in &all {
        for (i, r) in six.iter().enumerate() {
            match r {
                Ok((1, _)) => {}
                other => panic!("{p}: [{i}] {other:?}"),
            }
        }
        identities(p, six);
        let common = six[4].as_ref().expect("built").1;
        let want = half_disk * p.height.shared();
        assert!(
            (common - want).abs() < 1e-9,
            "{p}: Common {common}, want {want}"
        );
    }
}

/// **A tangent wall on the edge of a flat through `A`'s own axis.** `A` is the half cylinder
/// over [`upper_half_disk`], so its flat `y = 0` meets its lateral in the ruling `(1, 0)` — `A`'s
/// own edge, where the lateral ends. `B`'s wall `x = 1` is tangent to `A`'s cylinder along that
/// edge, either running across it or ending on it (then `B`'s face `y = 0` lies on `A`'s flat).
///
/// - **Ending**, either order and frame: the line is an edge of both solids' faces, so the gate
///   passes it to the structure. On `B`'s wall class `A`'s flat and `A`'s lateral each state their
///   side of the line — both below the wall, the lateral bending to its axis — and the pair flips
///   nothing (`arrangement::lateral_half_of_plane_pair_lines` on the tangent ruling). Every
///   boolean builds, valid, drawn, the volumes in closed form — `A ∩ B` is the half disk's strip
///   `y ∈ [0, 1/2]` over the height the two share.
/// - **Across**, either order and frame: `B`'s wall runs across the line and `A`'s flat and lateral
///   end on it, so `A` has an edge there and the structure judges what meets on it. Every boolean
///   builds, valid, drawn, the volumes in closed form as when ending, except `B − A`: the sliver
///   between `A`'s lateral and `B`'s wall meets the rest of `B − A` on the line alone — two bodies
///   where `B` stands within `A`'s span, one body touching itself where `B` reaches past `A`'s top
///   and the two join above it (`SelfTouchingResult`).
#[test]
fn a_tangent_wall_on_a_flats_edge_builds_or_is_refused() {
    let across: &[[f64; 2]] = &[[-3.0, -2.0], [1.0, -2.0], [1.0, 0.5], [-3.0, 0.5]];
    let ending: &[[f64; 2]] = &[[-3.0, 0.0], [1.0, 0.0], [1.0, 0.5], [-3.0, 0.5]];
    let (a, strip) = (
        std::f64::consts::PI,
        0.5 * 0.75f64.sqrt() + std::f64::consts::FRAC_PI_6,
    );
    let all = every_six(upper_half_disk, &[("across the edge", across)]);
    assert_eq!(all.len(), 2 * 2 * 4, "the family across");
    for (p, six) in &all {
        identities_with(p, six, a);
        let (b, common) = (p.b_volume(), strip * p.height.shared());
        let b_less_a = match p.height {
            Height::OnBase | Height::Inside => Ok((2, b - common)),
            Height::PastTop | Height::PastBoth => Err(RejectReason::SelfTouchingResult),
        };
        let want = [
            Ok((1, a + b - common)),
            Ok((1, a + b - common)),
            Ok((1, a - common)),
            b_less_a,
            Ok((1, common)),
            Ok((1, common)),
        ];
        for (i, (got, want)) in six.iter().zip(want).enumerate() {
            match (got, want) {
                (Ok((n, v)), Ok((wn, wv))) => {
                    assert_eq!(*n, wn, "{p}: [{i}] bodies");
                    assert!((v - wv).abs() < 1e-9, "{p}: [{i}] {v}, want {wv}");
                }
                (Err(r), Err(w)) => assert_eq!(*r, w, "{p}: [{i}]"),
                (got, want) => panic!("{p}: [{i}] {got:?}, want {want:?}"),
            }
        }
    }
    let all = every_six(upper_half_disk, &[("ending on the edge", ending)]);
    assert_eq!(all.len(), 2 * 2 * 4, "the family ending");
    for (p, six) in &all {
        identities_with(p, six, a);
        let (b, common) = (p.b_volume(), strip * p.height.shared());
        let want = [
            a + b - common,
            a + b - common,
            a - common,
            b - common,
            common,
            common,
        ];
        for (i, (got, want)) in six.iter().zip(want).enumerate() {
            match got {
                Ok((_, v)) => assert!((v - want).abs() < 1e-9, "{p}: [{i}] {v}, want {want}"),
                Err(r) => panic!("{p}: [{i}] {r:?}"),
            }
        }
    }
}

/// **A tangent wall ending on the flat edge from outside the half cylinder** — `B` touches `A`
/// along the edge line alone: below the flat (`[1, 3] × [−1, 0]`, `B`'s top on `A`'s flat plane) or
/// beside it (`[1, 3] × [0, 1/2]`, the two bottoms on one plane). On `B`'s wall class `A`'s flat and
/// lateral state the line from one side and cancel, as when the wall ends on the edge from inside.
/// Every boolean builds — `A ∪ B` the two bodies meeting on the line, `A ∩ B` empty. Beside, `A`'s
/// flat and `B`'s side `y = 0` lie on one plane and share the line, which four faces use: a contact,
/// across which the coplanar merge joins nothing (`unify_coplanar_faces`), so the two faces stay
/// two and so do the bodies. red: the merge joining across the line → `A ∪ B` one body touching
/// itself, `SelfTouchingResult`.
#[test]
fn a_tangent_wall_on_a_flats_edge_from_outside_builds_or_is_refused() {
    let below: &[[f64; 2]] = &[[1.0, -1.0], [3.0, -1.0], [3.0, 0.0], [1.0, 0.0]];
    let beside: &[[f64; 2]] = &[[1.0, 0.0], [3.0, 0.0], [3.0, 0.5], [1.0, 0.5]];
    let all = every_six(upper_half_disk, &[("below", below), ("beside", beside)]);
    assert_eq!(all.len(), 2 * 2 * 2 * 4, "the family");
    let a = std::f64::consts::PI;
    for (p, six) in &all {
        identities_with(p, six, a);
        let b = p.b_volume();
        let fuse = Ok((2, a + b));
        let want = [
            fuse,
            fuse,
            Ok((1, a)),
            Ok((1, b)),
            Ok((0, 0.0)),
            Ok((0, 0.0)),
        ];
        for (i, (got, want)) in six.iter().zip(want).enumerate() {
            match (got, want) {
                (Ok((n, v)), Ok((wn, wv))) => {
                    assert_eq!(*n, wn, "{p}: [{i}] bodies");
                    assert!((v - wv).abs() < 1e-9, "{p}: [{i}] volume {v}, want {wv}");
                }
                (Err(r), Err(w)) => assert_eq!(*r, w, "{p}: [{i}]"),
                (got, want) => panic!("{p}: [{i}] {got:?}, want {want:?}"),
            }
        }
    }
}

/// The unit square less the circle about `(1, 1)` of radius 1 — a cusp whose floor `y = 0` and
/// wall `x = 0` each end on their tangent ruling, `(1, 0)` and `(0, 1)`, where the lateral ends.
fn cusp() -> Profile2d {
    use nacre_exact::Rat;
    let r = Rat::from_int;
    let ring = nacre_ops::Ring2d::new(
        vec![[r(0), r(0)], [r(1), r(0)], [r(0), r(1)]],
        vec![
            nacre_ops::Edge2d::Line,
            nacre_ops::Edge2d::Arc {
                center: [r(1), r(1)].map(Into::into),
                r2: r(1).into(),
                ccw: false,
            },
            nacre_ops::Edge2d::Line,
        ],
    )
    .expect("a cusp");
    nacre_ops::from_paths(vec![ring]).expect("a cusp").remove(0)
}

/// The square `[0, 2]²` with its corner `(2, 2)` rounded about `(1, 1)`: the fillet's lateral
/// ends on the walls `x = 2` and `y = 2` along their tangent rulings `(2, 1)` and `(1, 2)`, and
/// keeps its inside.
fn rounded_corner() -> Profile2d {
    use nacre_exact::Rat;
    let r = Rat::from_int;
    let ring = nacre_ops::Ring2d::new(
        vec![
            [r(0), r(0)],
            [r(2), r(0)],
            [r(2), r(1)],
            [r(1), r(2)],
            [r(0), r(2)],
        ],
        vec![
            nacre_ops::Edge2d::Line,
            nacre_ops::Edge2d::Line,
            nacre_ops::Edge2d::Arc {
                center: [r(1), r(1)].map(Into::into),
                r2: r(1).into(),
                ccw: true,
            },
            nacre_ops::Edge2d::Line,
            nacre_ops::Edge2d::Line,
        ],
    )
    .expect("a rounded corner");
    nacre_ops::from_paths(vec![ring])
        .expect("a rounded corner")
        .remove(0)
}

/// **A face ending on its own tangent ruling, and `B` meeting that line from beyond the wall** —
/// `A` is the [`cusp`] (its floor and lateral end on `(1, 0)`) or the [`rounded_corner`] (its wall
/// `y = 2` and fillet end on `(1, 2)`), and `B` stands on the wall's far side with its corner on
/// the line: a prism whose slanted face runs through the line, or a box whose face through the line
/// runs through the axis too. The two bodies touch along the line alone, and every boolean builds
/// with each body as its operand was — `A ∪ B` the two, `A − B` and `B − A` one, `A ∩ B` none —
/// faces and volume per body; axis-aligned and side by side, the unions are `5 + 5`, `5 + 6`,
/// `7 + 5` and `7 + 6` faces, and OCCT 7.9 gives the same volumes and face totals. On the wall's class the two cells beside
/// the line differ on the far side — `B`'s face ending there flips `B`'s bits on one side only —
/// and the lateral's star reads each wall half's own (`Chart::slit_at`). red: the star asking the
/// two cells to agree → every boolean `LabelConflict`.
#[test]
fn a_body_meeting_a_tangent_ruling_from_beyond_its_wall_builds() {
    let pi = std::f64::consts::PI;
    // `A`'s profile, faces and volume, and `B`'s two prisms.
    type Family = (
        fn() -> Profile2d,
        usize,
        f64,
        [(&'static str, &'static [[f64; 2]]); 2],
    );
    let families: [Family; 2] = [
        (
            cusp,
            5,
            2.0 * (1.0 - pi / 4.0),
            [
                (
                    "a prism slanted under the cusp",
                    &[[1.0, 0.0], [2.0, 0.0], [2.0, -1.0]],
                ),
                (
                    "a box under the cusp",
                    &[[1.0, -1.0], [2.0, -1.0], [2.0, 0.0], [1.0, 0.0]],
                ),
            ],
        ),
        (
            rounded_corner,
            7,
            2.0 * (3.0 + pi / 4.0),
            [
                (
                    "a wedge on the rounded wall",
                    &[[1.0, 2.0], [3.0, 2.0], [3.0, 4.0]],
                ),
                (
                    "a box on the rounded wall",
                    &[[1.0, 2.0], [3.0, 2.0], [3.0, 3.0], [1.0, 3.0]],
                ),
            ],
        ),
    ];
    let by_size = |x: &(usize, f64), y: &(usize, f64)| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1));
    for (a_profile, fa, a, quads) in families {
        let ran = every_placement(a_profile, &quads, |c, m, got| {
            let solids = got.unwrap_or_else(|e| panic!("{c}: {e:?}"));
            let vs = nacre_validate::validate(m);
            assert!(vs.is_empty(), "{c}: {vs:?}");
            let mut bodies: Vec<(usize, f64)> = solids
                .iter()
                .map(|&s| (face_count(m, s), volume(m, s)))
                .collect();
            drawn(c, m, &solids, bodies.iter().map(|b| b.1).sum());
            let a_body = (fa, a);
            let b_body = (c.placement.quad.len() + 2, c.placement.b_volume());
            let mut want = match (c.kind, c.swapped) {
                (BoolKind::Fuse, _) => vec![a_body, b_body],
                (BoolKind::Cut, false) => vec![a_body],
                (BoolKind::Cut, true) => vec![b_body],
                (BoolKind::Common, _) => vec![],
            };
            bodies.sort_by(by_size);
            want.sort_by(by_size);
            assert_eq!(
                bodies.len(),
                want.len(),
                "{c}: bodies {bodies:?}, want {want:?}"
            );
            for (got, want) in bodies.iter().zip(&want) {
                assert_eq!(
                    got.0, want.0,
                    "{c}: faces, bodies {bodies:?}, want {want:?}"
                );
                assert!(
                    (got.1 - want.1).abs() < 1e-9,
                    "{c}: volume, bodies {bodies:?}"
                );
            }
        });
        assert_eq!(ran, 2 * 2 * 2 * 4 * 6, "the family");
    }
}

/// **Three plane classes on one ruling — a tangent wall and a secant ending together on the flat
/// edge.** `B` is the triangle `(1, 0), (1, 2), (−1, 2)`: its wall `x = 1` touches `A`'s cylinder
/// along the edge line and its wall `x + y = 1` cuts it there, both ending on the line, which `A`'s
/// flat `y = 0` holds too. Every boolean builds one body, valid, drawn, the volumes in closed form:
/// `A ∩ B` is the circular segment beyond the chord `x + y = 1` (area `π/4 − 1/2`) over the height
/// the two share. Two facts carry it. The chamber beside the lateral at the line is closed by
/// `x + y = 1`'s chord, not by the flat's, though only the flat draws the station there. And `B`'s
/// edge on the line is a knife edge on the flat's class whose ends cut the flat's ruling before it
/// is dropped — the other classes on the line put those vertices in their rings.
#[test]
fn three_planes_on_a_laterals_own_edge_build() {
    let triangle: &[[f64; 2]] = &[[1.0, 0.0], [1.0, 2.0], [-1.0, 2.0]];
    let all = every_six(upper_half_disk, &[("the triangle", triangle)]);
    assert_eq!(all.len(), 2 * 2 * 4, "the family");
    let (a, segment) = (std::f64::consts::PI, std::f64::consts::FRAC_PI_4 - 0.5);
    for (p, six) in &all {
        identities_with(p, six, a);
        let (b, common) = (p.b_volume(), segment * p.height.shared());
        let want = [
            a + b - common,
            a + b - common,
            a - common,
            b - common,
            common,
            common,
        ];
        for (i, (got, want)) in six.iter().zip(want).enumerate() {
            match got {
                Ok((n, v)) => {
                    assert_eq!(*n, 1, "{p}: [{i}] bodies");
                    assert!((v - want).abs() < 1e-9, "{p}: [{i}] {v}, want {want}");
                }
                Err(r) => panic!("{p}: [{i}] {r:?}"),
            }
        }
    }
}

/// `[−2, 2] × [0, 2]` less the upper half of the unit disk — a half bore whose lateral ends on the
/// box's face `y = 0` at `(±1, 0)`.
fn half_bored_box() -> Profile2d {
    use nacre_exact::Rat;
    let r = Rat::from_int;
    let ring = nacre_ops::Ring2d::new(
        vec![
            [r(-2), r(0)],
            [r(-1), r(0)],
            [r(1), r(0)],
            [r(2), r(0)],
            [r(2), r(2)],
            [r(-2), r(2)],
        ],
        vec![
            nacre_ops::Edge2d::Line,
            nacre_ops::Edge2d::Arc {
                center: [r(0), r(0)].map(Into::into),
                r2: r(1).into(),
                ccw: false,
            },
            nacre_ops::Edge2d::Line,
            nacre_ops::Edge2d::Line,
            nacre_ops::Edge2d::Line,
            nacre_ops::Edge2d::Line,
        ],
    )
    .expect("a half-bored box");
    nacre_ops::from_paths(vec![ring])
        .expect("a half-bored box")
        .remove(0)
}

/// **A tangent wall on the edge of a half bore** — the flat-edge family turned inside out: `A` is
/// the box [`half_bored_box`], whose bore's lateral ends on the box's face `y = 0` along the ruling
/// `(1, 0)`, and `B`'s wall `x = 1` is tangent to the bore there. `B` stands below the face beside
/// the bore, on it away from the bore, or on it over the bore, or its wall runs across the line —
/// away from the bore or over it, the bore's lateral and `A`'s face ending on the line, which the
/// structure judges (`planes::TangentReading::through` is empty). Away from the bore, on `B`'s
/// cross-section the wall's line runs on through the corner where the bore's arc and `A`'s flat
/// end, the arc leaving tangent to the line: with the line's one way as the reference, its other
/// way and the arc are both a half turn off it, and only the arc's bending orders the two
/// (`combinatorics::angular_order`). A bore's material is outside its
/// cylinder, but its lateral still bends to the axis on both sides of the tangent line, so on
/// `B`'s wall class the lateral's side of the line is the axis side, as on a boss — the one bit
/// that holds for both (`arrangement::rulings::axis_above`). Every boolean builds, valid, the
/// volumes in closed form, and is drawn. `A ∪ B` beside the bore and
/// `A − B` away from it, with `B` short of either of `A`'s caps, leave a vertex part way along the
/// lateral's ruling edge, with no circle at its height — drawn too, in both frames.
#[test]
fn a_tangent_wall_on_a_half_bores_edge_builds() {
    let below: &[[f64; 2]] = &[[1.0, -1.0], [3.0, -1.0], [3.0, 0.0], [1.0, 0.0]];
    let away: &[[f64; 2]] = &[[1.0, 0.0], [3.0, 0.0], [3.0, 0.5], [1.0, 0.5]];
    let over: &[[f64; 2]] = &[[-3.0, 0.0], [1.0, 0.0], [1.0, 0.5], [-3.0, 0.5]];
    let across_away: &[[f64; 2]] = &[[1.0, -1.0], [3.0, -1.0], [3.0, 1.0], [1.0, 1.0]];
    let across_over: &[[f64; 2]] = &[[-0.5, -1.0], [1.0, -1.0], [1.0, 0.5], [-0.5, 0.5]];
    let strip = 0.5 * 0.75f64.sqrt() + std::f64::consts::FRAC_PI_6;
    // The sliver between the bore's lateral and `x = 1` over `y ∈ [0, 1/2]`.
    let sliver = 0.5 - 0.75f64.sqrt() / 4.0 - std::f64::consts::PI / 12.0;
    let all = every_six(
        half_bored_box,
        &[
            ("below, beside", below),
            ("above, away from the bore", away),
            ("above, over the bore", over),
            ("across, away from the bore", across_away),
            ("across, over the bore", across_over),
        ],
    );
    assert_eq!(all.len(), 5 * 2 * 2 * 4, "the family");
    let a = 16.0 - std::f64::consts::PI;
    for (p, six) in &all {
        identities_with(p, six, a);
        let area = match p.family {
            "below, beside" => 0.0,
            "above, away from the bore" => 0.5,
            "above, over the bore" => 1.5 - strip,
            "across, away from the bore" => 1.0,
            _ => sliver,
        };
        let (b, common) = (p.b_volume(), area * p.height.shared());
        let want = [
            a + b - common,
            a + b - common,
            a - common,
            b - common,
            common,
            common,
        ];
        for (i, (got, want)) in six.iter().zip(want).enumerate() {
            match got {
                Ok((_, v)) => assert!((v - want).abs() < 1e-9, "{p}: [{i}] {v}, want {want}"),
                Err(r) => panic!("{p}: [{i}] {r:?}"),
            }
        }
    }
}

/// **An inward wedge with a third plane through its apex line** — the wedge of
/// [`an_inward_wedge_on_a_lateral_builds_or_is_refused_by_name`] on the seam, its far side bent so
/// that one of its faces, `(−2, 6)–(−3, 8)`, lies on `2x + y = 2`: a plane through the apex line
/// whose face is far off. Three secant walls run through the station, and that plane's chord is
/// met first turning in from the lateral's `+θ` tangent, so the chamber between the wedge's walls —
/// the one whose absence from `A − B` cuts the lateral there — is the second between two chords,
/// not the first. Every boolean answers as the wedge's do: `A − B` two bodies past both caps and
/// `NonManifoldResultEdge` elsewhere, the rest one body. The third plane's class sees `B`'s apex
/// edge as a knife edge (both wedge walls leave it on one side), whose ends cut its ruling.
#[test]
fn an_inward_wedge_with_a_third_plane_through_its_apex_line() {
    let bent: &[[f64; 2]] = &[
        [1.0, 0.0],
        [-3.0, 3.0],
        [-2.0, 6.0],
        [-3.0, 8.0],
        [-10.0, 8.0],
        [-10.0, -3.0],
        [-3.0, -3.0],
    ];
    let all = every_six(unit_disk, &[("the bent wedge", bent)]);
    assert_eq!(all.len(), 2 * 2 * 4, "the family");
    for (p, six) in &all {
        for (i, r) in six.iter().enumerate() {
            match (i, r) {
                (2, Ok((n, _))) => {
                    assert_eq!(*n, 2, "{p}: A − B is two bodies or none");
                    assert_eq!(p.height, Height::PastBoth, "{p}: A − B built");
                }
                (_, Ok((n, _))) => assert_eq!(*n, 1, "{p}: [{i}]"),
                (2, Err(reason)) => {
                    assert_ne!(p.height, Height::PastBoth, "{p}: A − B refused");
                    assert_eq!(
                        *reason,
                        RejectReason::NonManifoldResultEdge,
                        "{p}: A − B refused as {reason:?}"
                    );
                }
                (_, Err(reason)) => panic!("{p}: [{i}] {reason:?}"),
            }
        }
        identities(p, six);
    }
}

/// **Both walls entering `A` — an inward wedge**, its apex on the lateral at the seam and off
/// it. Near the line, `A − B` is two lobes meeting on it alone: where they join elsewhere (`B`
/// inside `A`'s span or reaching past one cap) that is one solid touching itself and is refused
/// (`NonManifoldResultEdge`); where `B`
/// cuts `A` through (past both caps) it is two solids. **It is never one body** — the lateral run
/// through the line as one face would hide the touch under a closed shell. Common, `B − A` and
/// the Fuse build one body; the volumes add up. The apex on the seam names the touch as it does
/// off it — the lateral's chart meets the apex as a corner its region walk passes twice, wherever
/// `θ = 0` falls, and the shell guard speaks. No placement answers `SuspectedDefect`.
#[test]
fn an_inward_wedge_on_a_lateral_builds_or_is_refused_by_name() {
    let on_the_seam: &[[f64; 2]] = &[[1.0, 0.0], [-3.0, 3.0], [-3.0, -3.0]];
    let off_the_seam: &[[f64; 2]] = &[[0.8, -0.6], [-3.0, 3.0], [-3.0, -3.0]];
    let all = every_six(
        unit_disk,
        &[("on the seam", on_the_seam), ("off the seam", off_the_seam)],
    );
    assert_eq!(all.len(), 2 * 2 * 2 * 4, "the family");
    for (p, six) in &all {
        for (i, r) in six.iter().enumerate() {
            match (i, r) {
                (2, Ok((n, _))) => {
                    assert_eq!(*n, 2, "{p}: A − B is two bodies or none");
                    assert_eq!(p.height, Height::PastBoth, "{p}: A − B built");
                }
                (_, Ok((n, _))) => assert_eq!(*n, 1, "{p}: [{i}]"),
                (2, Err(reason)) => {
                    assert_ne!(p.height, Height::PastBoth, "{p}: A − B refused");
                    assert_eq!(
                        *reason,
                        RejectReason::NonManifoldResultEdge,
                        "{p}: A − B refused as {reason:?}"
                    );
                }
                (_, Err(reason)) => panic!("{p}: [{i}] {reason:?}"),
            }
        }
        identities(p, six);
    }
}

/// **A V-notch whose apex lies on the lateral** — `B` a box round `A` with a notch opening away
/// from the axis, its two walls meeting on a ruling of `A` at the seam and off it: the inward
/// wedge's walls turned inside out. `A` lies inside `B` but for that line, so `B − A` keeps the
/// material **outside** the cylinder on both sides of the line and none in the notch between the
/// walls — two lobes meeting on the line alone, one solid touching itself, refused
/// (`NonManifoldResultEdge`). The lateral keeps the outside here, so whether it runs on across the
/// line is asked of the chamber between the walls outside the cylinder
/// (`cyl_chart::Chart::slit_at`); read off the chamber inside, which is `A`'s and gone, the answer
/// would be right by accident, and read off no chamber the lateral would run through the line as
/// one face over a body touching itself — `validate` clean and the volumes right. Everything else
/// builds: `A ∩ B` is `A` over the height the two share, `A − B` the rest of `A` (two bodies with
/// `B` inside `A`'s span, none with `B` past both caps).
#[test]
fn a_notch_whose_apex_is_on_a_lateral_builds_or_is_refused_by_name() {
    let on_the_seam: &[[f64; 2]] = &[
        [-2.0, -2.0],
        [3.0, -2.0],
        [3.0, -1.0],
        [1.0, 0.0],
        [3.0, 1.0],
        [3.0, 2.0],
        [-2.0, 2.0],
    ];
    // The same box turned by `(x, y) → (0.8x + 0.6y, −0.6x + 0.8y)`: the apex at `(0.8, −0.6)`.
    let off_the_seam: &[[f64; 2]] = &[
        [-2.8, -0.4],
        [1.2, -3.4],
        [1.8, -2.6],
        [0.8, -0.6],
        [3.0, -1.0],
        [3.6, -0.2],
        [-0.4, 2.8],
    ];
    let all = every_six(
        unit_disk,
        &[("on the seam", on_the_seam), ("off the seam", off_the_seam)],
    );
    assert_eq!(all.len(), 2 * 2 * 2 * 4, "the family");
    for (p, six) in &all {
        for (i, r) in six.iter().enumerate() {
            match (i, r) {
                (2, Ok((n, _))) => {
                    let lobes = match p.height {
                        Height::OnBase | Height::PastTop => 1,
                        Height::Inside => 2,
                        Height::PastBoth => 0,
                    };
                    assert_eq!(*n, lobes, "{p}: A − B");
                }
                (3, Err(reason)) => assert_eq!(
                    *reason,
                    RejectReason::NonManifoldResultEdge,
                    "{p}: B − A refused as {reason:?}"
                ),
                (3, Ok(got)) => panic!("{p}: B − A touches itself on the line, built: {got:?}"),
                (_, Ok((n, _))) => assert_eq!(*n, 1, "{p}: [{i}]"),
                (_, Err(reason)) => panic!("{p}: [{i}] {reason:?}"),
            }
        }
        identities(p, six);
        let common = six[4].as_ref().expect("built").1;
        let want = std::f64::consts::PI * p.height.shared();
        assert!(
            (common - want).abs() < 1e-9,
            "{p}: Common {common}, want {want}"
        );
    }
}

/// **A body touching itself along a ruling is refused; two bodies touching there build.** The
/// prism's two walls meet on a ruling of `A`'s cylinder and reach it from the side `A`'s lateral
/// does not keep — into the bore of a plate, or from outside a cylinder — so the lateral runs on
/// across the line and the line is an edge of the walls alone. Where that edge's body is the
/// lateral's own, joined elsewhere — a wedge across the bore into the plate beyond, a C-shaped
/// prism round the cylinder through it — the edge lies inside the solid's own face, and the result
/// is refused (`SelfTouchingResult`, the self-touch verdict's lateral arms,
/// `combinatorics::ruling_meets_lateral`). Where it is another body — a short wedge inside the
/// bore, a corner touching the cylinder — the answer is the two bodies. Each refusal sits beside
/// a twin that must build, as the self-touch propositions do (`tests/probes/self_touch.rs`): a
/// check that refused every such touch would pass half of them.
#[test]
fn a_body_touching_itself_along_a_ruling_is_refused() {
    let tau = 2.0 * std::f64::consts::PI;
    type Case = (
        &'static str,
        fn() -> Profile2d,
        &'static [[f64; 2]],
        Option<(usize, f64)>,
    );
    let cases: [Case; 4] = [
        (
            "a wedge across the bore into the plate",
            bored_square,
            &[[1.0, 0.0], [-3.0, 1.0], [-3.0, -1.0]],
            None,
        ),
        (
            "a wedge inside the bore",
            bored_square,
            &[[1.0, 0.0], [0.0, 0.3], [0.0, -0.3]],
            Some((2, 32.0 - tau + 0.3)),
        ),
        (
            "a C round the cylinder and through it",
            unit_disk,
            &[
                [1.0, 0.0],
                [3.0, -2.0],
                [4.0, 0.0],
                [4.0, 3.0],
                [-0.6, 3.0],
                [-0.6, -2.0],
                [-0.3, -2.0],
                [-0.3, 2.5],
                [3.0, 2.5],
                [3.0, 2.0],
            ],
            None,
        ),
        (
            "a corner touching the cylinder",
            unit_disk,
            &[[1.0, 0.0], [3.0, -2.0], [4.0, 0.0], [3.0, 2.0]],
            Some((2, tau + 6.0)),
        ),
    ];
    for tilted in [false, true] {
        for &(family, a, b, want) in &cases {
            for swapped in [false, true] {
                let (mut m, x, y) = a_solid_and_a_placed_prism(
                    |m| {
                        if tilted {
                            pythagorean_frame(m, Point3::from_array([0.0; 3]))
                        } else {
                            nacre_ops::SketchFrame::world(m, nacre_exact::Axis::Z)
                        }
                    },
                    a(),
                    b,
                    0.5,
                    1.0,
                );
                let (x, y) = if swapped { (y, x) } else { (x, y) };
                let at = format!("{family}, tilted = {tilted}, swapped = {swapped}");
                match (boolean(&mut m, BoolKind::Fuse, x, y), want) {
                    (Ok(solids), Some((bodies, v))) => {
                        let vs = nacre_validate::validate(&m);
                        assert!(vs.is_empty(), "{at}: {vs:?}");
                        assert_eq!(solids.len(), bodies, "{at}: bodies");
                        let got: f64 = solids.iter().map(|&s| volume(&m, s)).sum();
                        assert!((got - v).abs() < 1e-9, "{at}: volume {got}, want {v}");
                        let t = nacre_tess::tessellate(&m, &nacre_tess::TessConfig::default())
                            .unwrap_or_else(|e| panic!("{at}: the mesher refuses it: {e:?}"));
                        let faults =
                            nacre_tess::drawing_faults(&m, &t, &nacre_tess::TessConfig::default());
                        assert!(faults.is_empty(), "{at}: {faults:?}");
                    }
                    (Err(BoolError::Rejected { reason, .. }), None) => assert_eq!(
                        reason,
                        RejectReason::SelfTouchingResult,
                        "{at}: refused as {reason:?}"
                    ),
                    (got, _) => panic!("{at}: {got:?}"),
                }
            }
        }
    }
}

/// **A vertex lying on a cap's circle, and nothing else crossing it.** The prism's corner
/// sits on `A`'s rim — from inside the disk (a wedge whose apex alone reaches the lateral, on the
/// seam and off it) or from outside, with one side tangent there or with both sides leaving it (a
/// line contact) — so the circle is cut at exactly that one node: one arc from the node back to
/// itself. The planar arrangement takes that ring
/// (`combinatorics::ring_floor`, the self-loop OCCT and Parasolid keep for a closed edge), the
/// lateral's chart reads a rim of one node through that arc for every sector
/// (`Chart::arc_over`), and the region walk spells it as that one arc (`cyl_chart::regions`).
/// The wedge's union past `A`'s top leaves the cap **pinched** — the groove's tip on the rim —
/// and the closed edge sits in a loop of several: its half-edge runs the way its wall says, not
/// the way its one vertex could (`assembly::reconstruct`), and every reader takes it as the whole
/// turn (`Model::derive_edge_curve`); the mesher draws the pinch (`every_six`'s [`drawn`]).
/// Standing on `A`'s base, the wedge's floor merges into the cap: the coplanar merge leaves the
/// arc from the apex back to itself — a ring by the same floor — and the cleaning closes it as the
/// whole circle, so the union is `A`.
///
/// The cap ring an outside corner leaves is pinched at the node on the rim — the circle and the
/// prism's section meet there alone — and on either frame its winding is read where the circle
/// bulges past that node, so it is no refusal (`combinatorics::loop_winding`). Past `A`'s top,
/// `B`'s edge on the line of contact is stated as a ruling along `A`'s lateral and as a plane
/// segment above the rim — one line spelled two ways, which the straight-angle cleaning reads as
/// one (`combinatorics::SharedLines`), so `B` keeps no vertex at the rim point. Past both caps
/// the union is two bodies touching along that line, and the cylinder's every corner lies on it;
/// which body is inside which is read through its caps, each the arc from the corner back to
/// itself — a closed arc, whose span is the whole turn (`combinatorics::arc_span`).
///
/// What builds is checked against the input: `A ∩ B` is the wedge's section over the height the
/// two share (an outside corner meets `A` in a line only — empty), and [`identities`] carries
/// that to the union and the differences; the body counts are asserted beside. Two answers are
/// fixed whatever builds: the wedge's `A − B` never builds — the groove touches the lateral along
/// a line, a solid touching itself, `NonManifoldResultEdge` at every height — and no refusal is a
/// suspected defect. Everything else builds.
#[test]
fn a_vertex_on_a_cap_circle_builds_or_is_refused_by_name() {
    use std::collections::BTreeMap;
    let shapes: &[(&str, &[[f64; 2]])] = &[
        ("wedge on the seam", &[[1.0, 0.0], [0.5, 0.3], [0.5, -0.3]]),
        (
            "wedge off the seam",
            &[[0.8, -0.6], [0.5, -0.5], [0.4, -0.1]],
        ),
        ("tangent side", &[[1.0, 0.0], [1.0, -1.0], [2.0, -0.5]]),
        (
            "line contact",
            &[[1.0, 0.0], [3.0, -2.0], [4.0, 0.0], [3.0, 2.0]],
        ),
    ];
    let tau = 2.0 * std::f64::consts::PI;
    let close = |got: f64, want: f64| (got - want).abs() < 1e-9;
    let mut tally: BTreeMap<(&str, usize, String, String), usize> = BTreeMap::new();
    for (p, six) in every_six(unit_disk, shapes) {
        identities(&p, &six);
        let (_, h) = p.height.span();
        let shared = p.height.shared();
        let section = p.b_volume() / h;
        let wedge = p.family.starts_with("wedge");
        // The pieces of the wedge outside `A`: none, the part above its top, or both ends.
        let outside = match p.height {
            Height::OnBase | Height::Inside => 0,
            Height::PastTop => 1,
            Height::PastBoth => 2,
        };
        for (i, r) in six.iter().enumerate() {
            match r {
                Ok((n, v)) => {
                    let (bodies, volume) = match (i, wedge) {
                        (0 | 1, true) => (1, tau + section * (h - shared)),
                        (0 | 1, false) => (2, tau + section * h),
                        (2, true) => panic!("{p}: [2] the wedge's `A − B` touches itself, built"),
                        (2, false) => (1, tau),
                        (3, true) => (outside, section * (h - shared)),
                        (3, false) => (1, section * h),
                        (_, true) => (1, section * shared),
                        (_, false) => (0, 0.0),
                    };
                    assert_eq!(*n, bodies, "{p}: [{i}] bodies");
                    assert!(close(*v, volume), "{p}: [{i}] volume {v}, want {volume}");
                }
                Err(reason) => {
                    assert_ne!(
                        reason.class(),
                        RejectClass::SuspectedDefect,
                        "{p}: [{i}] {reason:?}"
                    );
                    *tally
                        .entry((
                            p.family,
                            i,
                            format!("{:?}", p.height),
                            format!("{reason:?}"),
                        ))
                        .or_default() += 1;
                }
            }
        }
    }
    let mut want: BTreeMap<(&str, usize, String, String), usize> = BTreeMap::new();
    let mut pin = |family, ops: &[usize], heights: &[Height], reason: &str, each: usize| {
        for &i in ops {
            for h in heights {
                want.insert((family, i, format!("{h:?}"), reason.to_string()), each);
            }
        }
    };
    for wedge in ["wedge on the seam", "wedge off the seam"] {
        pin(wedge, &[2], &Height::ALL, "NonManifoldResultEdge", 4);
    }
    assert_eq!(tally, want);
}

/// **A tangent face that ends on the line at one height and crosses it at another.** `B` is an
/// L-shaped profile in the plane `x = −1` extruded to `x = 1`: its caps `x = ±1` are tangent to
/// `A`'s unit cylinder, each an L whose concave corner puts one stretch of its boundary on the line
/// `(±1, 0)` — beside `B`'s wall `y = 0`, a secant through `A`'s axis — while below that stretch
/// the line runs through the cap's interior. One row, two grounds: where the cap ends on the line
/// `B` has an edge there and the structure judges; where both the cap and `A`'s lateral run through
/// it, the material parts there in `B − A` alone, and the cap's class draws the line as a knife
/// (`rulings::tangent_knife`) whose pieces fold into the station of `y = 0`'s ruling
/// (`cyl_chart::Station::tangent_rulings`) — the lateral is cut there, and the structure judges
/// that too. `(1, 0)` is the unit disk's seam and `(−1, 0)` is not, so the caps read the line once
/// on the seam and once off it.
///
/// - **The L** (`y` from `−1`): `B`'s face `y = −1` is tangent to `A` as well. `A − B` is two bodies —
///   the slab `z ∈ [1/2, 1]` takes the whole disk — and `B − A` is three: below the corner each cap
///   keeps the two wedges either side of the lateral, two lumps of five faces meeting the rest of
///   `B` on the lines alone (OCCT 7.9 the same: faces `5 + 6 + 5`, the volumes).
/// - **The L whose caps alone are tangent** (`y` from `−1/2`): `A − B` is one body, `B − A` three as
///   above.
///
/// Each family has two twins ([`Twin`]). `B`'s lower slab reaching past `A`'s floor: the wedges
/// join the rest of `B − A` below `A`, so the knife ends inside the cap face — the material passes
/// round its end — and the line is no edge of the result; `B − A` is one body touching itself
/// along the line, refused (`SelfTouchingResult`). And `A` notched above `B`: `A`'s lateral has an
/// edge and a node on the line `(1, 0)` above `B`, and the notch's wall `x = 0` holds the line
/// `(0, −1)`. `B − A` is the plain
/// family's three bodies (OCCT 7.9 the same: faces `5 + 6 + 5`, the volumes) — each knife runs
/// over the stretch where the lateral runs through its line, as the gate reads it
/// (`WorkingCyl::through`). The notched union builds the one body
/// whose volume the closed form gives in either order: a point where a cap or a wall touches `A`
/// lies on a plane of the notch as well (`x = 0`, `y = 0`), so it has a pierce name of that plane's
/// pair too, which in `A ∪ B` is the one the rings carry — the wall's edge is cut there all the
/// same, the point being on both its planes (`combinatorics::pierce_on_line`).
///
/// Both frames (the world and [`pythagorean_frame`]), both vertex orders, all six booleans, the
/// volumes in closed form, the faces of each body ([`answer`]), and every body drawn.
#[test]
fn a_tangent_face_across_its_edge_on_the_line_is_judged_where_it_crosses() {
    use nacre_math::Vector3;
    use nacre_ops::{OpOutput, Operation, SketchPlane, apply};
    let pi = std::f64::consts::PI;
    // The disk's segment beyond `y = −d`.
    let segment = |d: f64| d.acos() - d * (1.0 - d * d).sqrt();
    let mut ran = 0;
    for (family, y0) in [
        ("the L", -1.0),
        ("the L whose caps alone are tangent", -0.5),
    ] {
        for twin in [Twin::Plain, Twin::Low, Twin::Notched] {
            let z_low = if twin == Twin::Low { -0.5 } else { 0.5 };
            let b = 2.0 * ((3.0 - y0) * (1.0 - z_low) + 1.5);
            let common = (1.0 - f64::max(z_low, 0.0)) * (pi - segment(-y0)) + 0.25 * pi;
            let a = if twin == Twin::Notched {
                1.9 * pi
            } else {
                2.0 * pi
            };
            let l: &[[f64; 2]] = &[
                [y0, z_low],
                [3.0, z_low],
                [3.0, 1.5],
                [0.0, 1.5],
                [0.0, 1.0],
                [y0, 1.0],
            ];
            for tilted in [false, true] {
                for rotated in [false, true] {
                    let mut l = l.to_vec();
                    if rotated {
                        l.rotate_left(1);
                    }
                    for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
                        for swapped in [false, true] {
                            let mut m = Model::new();
                            let extrude = |m: &mut Model, frame, profile, dist| {
                                let Ok(OpOutput::Extrude { solid, .. }) = apply(
                                    m,
                                    &Operation::Extrude {
                                        frame,
                                        profile,
                                        dist,
                                    },
                                ) else {
                                    panic!("extrude")
                                };
                                solid
                            };
                            let [u, v, w] = if tilted {
                                [[0.6, 0.8, 0.0], [-0.48, 0.36, 0.8], [0.64, -0.48, 0.6]]
                            } else {
                                [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
                            };
                            let base = if tilted {
                                pythagorean_frame(&mut m, Point3::from_array([0.0; 3]))
                            } else {
                                nacre_ops::SketchFrame::world(&m, nacre_exact::Axis::Z)
                            };
                            let mut sa = extrude(&mut m, base, unit_disk(), 2.0);
                            if twin == Twin::Notched {
                                let top = if tilted {
                                    [1.024, -0.768, 0.96]
                                } else {
                                    [0.0, 0.0, 1.6]
                                };
                                let frame = datum_frame(
                                    &mut m,
                                    SketchPlane::from_axes(
                                        Point3::from_array(top),
                                        Vector3::from_array(u),
                                        Vector3::from_array(v),
                                    ),
                                );
                                let quarter = Profile2d::polygon(vec![
                                    p2(0.0, 0.0),
                                    p2(2.0, 0.0),
                                    p2(2.0, 2.0),
                                    p2(0.0, 2.0),
                                ])
                                .expect("a square");
                                let tool = extrude(&mut m, frame, quarter, 0.9);
                                sa =
                                    boolean(&mut m, BoolKind::Cut, sa, tool).expect("the notch")[0];
                            }
                            let side = datum_frame(
                                &mut m,
                                SketchPlane::from_axes(
                                    Point3::from_array(u.map(|c| -c)),
                                    Vector3::from_array(v),
                                    Vector3::from_array(w),
                                ),
                            );
                            let profile =
                                Profile2d::polygon(l.iter().map(|q| p2(q[0], q[1])).collect())
                                    .expect("an L");
                            let sb = extrude(&mut m, side, profile, 2.0);
                            let (x, y) = if swapped { (sb, sa) } else { (sa, sb) };
                            let at = format!(
                                "{family}, {twin:?}, tilted = {tilted}, rotated = {rotated}, {kind:?} swapped = {swapped}"
                            );
                            let v_want = match (kind, swapped) {
                                (BoolKind::Fuse, _) => a + b - common,
                                (BoolKind::Cut, false) => a - common,
                                (BoolKind::Cut, true) => b - common,
                                (BoolKind::Common, _) => common,
                            };
                            match (boolean(&mut m, kind, x, y), answer(y0, twin, kind, swapped)) {
                                (Ok(solids), Ok(want)) => {
                                    let vs = nacre_validate::validate(&m);
                                    assert!(vs.is_empty(), "{at}: {vs:?}");
                                    let got: f64 = solids.iter().map(|&s| volume(&m, s)).sum();
                                    assert!(
                                        (got - v_want).abs() < 1e-9,
                                        "{at}: volume {got}, want {v_want}"
                                    );
                                    let mut faces: Vec<usize> = solids
                                        .iter()
                                        .map(|&s| m.shell(m.solid(s).outer).faces.len())
                                        .collect();
                                    faces.sort_unstable();
                                    assert_eq!(faces, want, "{at}: faces per body");
                                    drawn(&at, &m, &solids, v_want);
                                }
                                (Err(BoolError::Rejected { reason, .. }), Err(w)) => {
                                    assert_eq!(reason, w, "{at}");
                                }
                                (got, want) => panic!("{at}: {got:?}, want {want:?}"),
                            }
                            ran += 1;
                        }
                    }
                }
            }
        }
    }
    assert_eq!(ran, 2 * 3 * 2 * 2 * 6, "the families");
}

/// The variants of `a_tangent_face_across_its_edge_on_the_line_is_judged_where_it_crosses`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Twin {
    /// `B`'s lower slab on `z ∈ [1/2, 1]`, within `A`'s span.
    Plain,
    /// The lower slab on `z ∈ [−1/2, 1]`, past `A`'s floor, where the wedges join the rest of `B`.
    Low,
    /// The plain `B`, and `A` less the quarter `x, y ≥ 0` over `z ∈ [1.6, 2]`: `A`'s lateral has
    /// an edge on the line `(1, 0)` above `B`.
    Notched,
}

/// What each boolean of that test answers — the faces of each body, fewest first, or the refusal.
/// `y0` names the family: `−1` the L, `−1/2` the L whose caps alone are tangent.
fn answer(y0: f64, twin: Twin, kind: BoolKind, swapped: bool) -> Result<Vec<usize>, RejectReason> {
    use RejectReason::SelfTouchingResult;
    let the_l = y0 == -1.0;
    Ok(match (kind, swapped) {
        (BoolKind::Cut, true) => match twin {
            Twin::Plain | Twin::Notched => vec![5, 5, 6],
            Twin::Low => return Err(SelfTouchingResult),
        },
        (BoolKind::Fuse, _) => match twin {
            Twin::Plain => vec![14],
            Twin::Low => vec![if the_l { 10 } else { 11 }],
            Twin::Notched => vec![17],
        },
        (BoolKind::Cut, false) => match (the_l, twin) {
            (true, Twin::Plain) => vec![3, 5],
            (true, Twin::Low) => vec![5],
            (true, Twin::Notched) => vec![3, 8],
            (false, Twin::Plain) => vec![8],
            (false, Twin::Low) => vec![7],
            (false, Twin::Notched) => vec![11],
        },
        (BoolKind::Common, _) => vec![if the_l { 5 } else { 6 }],
    })
}

/// **A pinched cap as an operand** — the union a wedge with its apex on the rim leaves past the
/// cylinder's top ([`nacre_ops::fixtures::wedge_on_a_rim`]), whose top cap passes the apex twice,
/// taken into a second boolean against a box: far from the pinch on top, across it, and apart.
/// Every one builds, checked as the other families are — `validate`, the mesh, the volume
/// identities over the six booleans.
///
/// The cap's loop names the apex once, by its own definition (`combinatorics::loop_triples`);
/// the closed rim edge is the whole turn to every reader on the way — the span on its circle
/// (`combinatorics::theta_between`), and a cut line through the apex, which the arc crosses
/// once more at the other root (`combinatorics::ring_against_plane`); and the apex is pinned on a
/// line by the plane of its own that cuts that line (`combinatorics::pin_for`). The wedge's two
/// walls meet on a ruling of the cylinder, one station of its chart; taken from the box across the
/// pinch, the lateral keeps the material outside the cylinder, and whether it runs on across that
/// line is asked of the chamber between the walls out there (`cyl_chart::Chart::slit_at`) — the
/// one between the chords, inside, is the wedge's own and gone.
#[test]
fn a_pinched_cap_as_an_operand_builds() {
    use nacre_ops::fixtures::{cuboid, wedge_on_a_rim};
    let tools: &[(&str, [f64; 3], [f64; 3])] = &[
        ("box far on top", [-0.5, -0.25, 1.5], [0.0, 0.25, 3.0]),
        ("box across the pinch", [0.3, -0.5, 1.5], [1.5, 0.5, 3.0]),
        ("box apart", [5.0, 5.0, 0.0], [6.0, 6.0, 1.0]),
    ];
    for &(tool, lo, hi) in tools {
        let mut six: Vec<f64> = Vec::new();
        let (mut vw, mut vt) = (0.0, 0.0);
        for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
            for swapped in [false, true] {
                let mut m = Model::new();
                let w = wedge_on_a_rim(&mut m, [[1.0, 0.0], [0.5, 0.3], [0.5, -0.3]], 0.5, 2.0);
                let t = cuboid(&mut m, lo, hi);
                (vw, vt) = (volume(&m, w), volume(&m, t));
                let (x, y) = if swapped { (t, w) } else { (w, t) };
                let at = format!("{tool}, {kind:?} swapped = {swapped}");
                let solids =
                    boolean(&mut m, kind, x, y).unwrap_or_else(|e| panic!("{at}: refused — {e:?}"));
                let vs = nacre_validate::validate(&m);
                assert!(vs.is_empty(), "{at}: {vs:?}");
                let t = nacre_tess::tessellate(&m, &nacre_tess::TessConfig::default())
                    .unwrap_or_else(|e| panic!("{at}: the mesher refuses it: {e:?}"));
                let faults = nacre_tess::drawing_faults(&m, &t, &nacre_tess::TessConfig::default());
                assert!(faults.is_empty(), "{at}: {faults:?}");
                six.push(solids.iter().map(|&s| volume(&m, s)).sum());
            }
        }
        // `W ∪ T`, `T ∪ W`, `W − T`, `T − W`, `W ∩ T`, `T ∩ W`.
        let close = |a: f64, b: f64| (a - b).abs() < 1e-9;
        for (x, y) in [(0, 1), (4, 5)] {
            assert!(
                close(six[x], six[y]),
                "{tool}: [{x}] {} vs [{y}] {}",
                six[x],
                six[y]
            );
        }
        for (i, want) in [(0, vw + vt), (2, vw), (3, vt)] {
            assert!(
                close(six[i] + six[4], want),
                "{tool}: [{i}] + Common = {}, want {want}",
                six[i] + six[4]
            );
        }
    }
}

/// **An outside corner as tall as the cylinder** — the tangent side and the line contact of
/// [`a_vertex_on_a_cap_circle_builds_or_is_refused_by_name`], `B` standing on `A`'s base and
/// reaching exactly its top, on both frames. The touch runs the cylinder's whole height, so every
/// corner of `A`'s body lies on the line of contact and both its caps are the closed arc from that
/// corner back to itself. All six build — valid and meshed: the union is two bodies touching along
/// the line, `A ∩ B` is empty, and the differences are the operands.
#[test]
fn an_outside_corner_as_tall_as_the_cylinder_builds() {
    let shapes: &[(&str, &[[f64; 2]])] = &[
        ("tangent side", &[[1.0, 0.0], [1.0, -1.0], [2.0, -0.5]]),
        (
            "line contact",
            &[[1.0, 0.0], [3.0, -2.0], [4.0, 0.0], [3.0, 2.0]],
        ),
    ];
    let tau = 2.0 * std::f64::consts::PI;
    for tilted in [false, true] {
        for &(family, quad) in shapes {
            let q = quad;
            let area = (0..q.len())
                .map(|k| {
                    let (p, r) = (q[k], q[(k + 1) % q.len()]);
                    p[0] * r[1] - r[0] * p[1]
                })
                .sum::<f64>()
                .abs()
                / 2.0;
            let b = area * 2.0;
            let mut i = 0;
            for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
                for swapped in [false, true] {
                    let (mut m, x, y) = a_solid_and_a_placed_prism(
                        |m| {
                            if tilted {
                                pythagorean_frame(m, Point3::from_array([0.0; 3]))
                            } else {
                                nacre_ops::SketchFrame::world(m, nacre_exact::Axis::Z)
                            }
                        },
                        unit_disk(),
                        quad,
                        0.0,
                        2.0,
                    );
                    let (x, y) = if swapped { (y, x) } else { (x, y) };
                    let at = format!("{family}, tilted = {tilted}, {kind:?} swapped = {swapped}");
                    let solids = boolean(&mut m, kind, x, y)
                        .unwrap_or_else(|e| panic!("{at}: refused — {e:?}"));
                    let vs = nacre_validate::validate(&m);
                    assert!(vs.is_empty(), "{at}: {vs:?}");
                    let t = nacre_tess::tessellate(&m, &nacre_tess::TessConfig::default())
                        .unwrap_or_else(|e| panic!("{at}: the mesher refuses it: {e:?}"));
                    let faults =
                        nacre_tess::drawing_faults(&m, &t, &nacre_tess::TessConfig::default());
                    assert!(faults.is_empty(), "{at}: {faults:?}");
                    let v: f64 = solids.iter().map(|&s| volume(&m, s)).sum();
                    let (bodies, want) = match i {
                        0 | 1 => (2, tau + b),
                        2 => (1, tau),
                        3 => (1, b),
                        _ => (0, 0.0),
                    };
                    assert_eq!(solids.len(), bodies, "{at}: bodies");
                    assert!((v - want).abs() < 1e-9, "{at}: volume {v}, want {want}");
                    i += 1;
                }
            }
        }
    }
}

/// **A lateral's own edge inside a face of its own body is refused.** `A` is the upper half
/// cylinder; its lateral ends on its flat face `y = 0` along the ruling `(1, 0)`. `B` is a prism
/// whose wall `x − y = 1` passes through that line from the side `A` does not fill — locally `A`
/// is a quarter wedge there and `B` a half-space, so the two meet on the line alone. Where `B` also
/// reaches across `A` elsewhere (`joined` — a strip `y ∈ [0.2, 0.5]` through the half disk),
/// `A ∪ B` is one solid whose lateral edge lies inside its own face on `x − y = 1`, and it is
/// refused (`SelfTouchingResult` — the planar arm asks an edge whose ends a cylinder made like any
/// straight edge). Where it does not (`apart`), the union is the two bodies. Everything else
/// builds, the volumes in closed form. `A − B` with `B` short of either cap keeps `A`'s flat and
/// lateral ending on the line, `B`'s caps having split the ruling there: the result's one cleaning
/// pass drops those nodes from both rings at once (`arrangement::whole_result_faces`).
#[test]
fn a_body_touching_itself_along_a_laterals_own_edge_is_refused() {
    let apart: &[[f64; 2]] = &[[-0.5, -1.5], [3.0, -1.5], [3.0, 2.0]];
    let joined: &[[f64; 2]] = &[
        [-0.5, -1.5],
        [3.0, -1.5],
        [3.0, 0.5],
        [-0.5, 0.5],
        [-0.5, 0.2],
        [1.2, 0.2],
    ];
    // The strip's cross-section inside the half disk: `∫ (√(1 − y²) + 1/2) dy` over `[0.2, 0.5]`.
    let antiderivative = |y: f64| (y * (1.0 - y * y).sqrt() + y.asin()) / 2.0 + y / 2.0;
    let across = antiderivative(0.5) - antiderivative(0.2);
    let a = std::f64::consts::PI;
    let all = every_six(upper_half_disk, &[("apart", apart), ("joined", joined)]);
    assert_eq!(all.len(), 2 * 2 * 2 * 4, "the family");
    for (p, six) in &all {
        let joined = p.family == "joined";
        let (b, common) = (
            p.b_volume(),
            if joined {
                across * p.height.shared()
            } else {
                0.0
            },
        );
        let fuse = if joined {
            Err(RejectReason::SelfTouchingResult)
        } else {
            Ok((2, a + b))
        };
        let both = Ok((usize::from(joined), common));
        let want = [
            fuse,
            fuse,
            Ok((1, a - common)),
            Ok((1, b - common)),
            both,
            both,
        ];
        for (i, (got, want)) in six.iter().zip(want).enumerate() {
            match (got, want) {
                (Ok((n, v)), Ok((wn, wv))) => {
                    assert_eq!(*n, wn, "{p}: [{i}] bodies");
                    assert!((v - wv).abs() < 1e-9, "{p}: [{i}] volume {v}, want {wv}");
                }
                (Err(r), Err(w)) => assert_eq!(*r, w, "{p}: [{i}]"),
                (got, want) => panic!("{p}: [{i}] {got:?}, want {want:?}"),
            }
        }
    }
}

/// **A tangent wall ending on a line the lateral runs through** — `A` is [`notched_block`], whose
/// notch's lateral keeps the material outside its cylinder and runs through the ruling `(1, 0)`;
/// `B` is a box whose corner stands there, its side `x = 1` tangent to the notch along the line and
/// its side `y = 0` crossing the notch, `B` above the line or below it. `B` ends on the line, so the
/// structure judges it: the station on `y = 0`'s ruling takes `B`'s tangent face as one of the
/// half-faces round the line (`cyl_chart::Station::tangent`), and `A − B` keeps the cusp between the
/// notch and `x = 1` and the material beyond `y = 0` — two sectors meeting on the line alone. Where
/// `B` cuts `A` through (past both caps) they are two bodies; elsewhere they join above or below
/// `B`, one body touching itself along the line, refused as the inward wedge's is
/// (`NonManifoldResultEdge`). Everything else builds, the volumes in closed form.
///
/// Beside it, the twin that must stay refused: [`bored_square`] less the same boxes, where the cusp
/// and the far side join round the bore at every height — a station that cut the bore's lateral
/// into two bodies on its own would build the notch and fail here.
///
/// Each twin stands on both sides of the axis — [`mirrored_notched_block`] and the boxes mirrored
/// in `x = 0`, the line at `(−1, 0)`: the tangent side `x = 1` has the axis on its negative side
/// and `x = −1` on its positive one, the two arms of the gate's `±w → ±τ`
/// (`planes::TangentReading`'s halves), so a sign right on one side alone fails the other. Every
/// cell's bodies are pinned: the union and the common part are one, `B − A` the parts of `B` past
/// `A` — none within the notched block's height, one past its top, two past both caps; one where
/// `B`'s section reaches past `A`'s, as beside the bored plate.
///
/// And a second chord at the station: `B` reaching past the notched block's side `x = 3`, its far
/// side on the plane `x + 2y = 1` (or its mirror) — a plane through the line that cuts the lateral,
/// so its class leaves a ruling piece there and is a chord of the station, with no face on the line
/// (`B`'s face on it stands at `x ≥ 3`). That plane lies outside `B`'s corner, beyond its side
/// `y = 0`: the sector beside `B`'s tangent half is `B`'s, the one beyond `y = 0`'s outer half is
/// not, and only the chord next to the tangent half round the ruling states the first
/// (`Chart::slit_at`). Such a plane inside `B`'s corner would part two
/// sectors of one material, where either chord answers alike.
#[test]
fn a_tangent_wall_ending_on_a_line_the_lateral_runs_through() {
    let above: &[[f64; 2]] = &[[1.0, 0.0], [3.0, 0.0], [3.0, 2.0], [1.0, 2.0]];
    let below: &[[f64; 2]] = &[[1.0, -2.0], [3.0, -2.0], [3.0, 0.0], [1.0, 0.0]];
    let above_left: &[[f64; 2]] = &[[-3.0, 0.0], [-1.0, 0.0], [-1.0, 2.0], [-3.0, 2.0]];
    let below_left: &[[f64; 2]] = &[[-3.0, -2.0], [-1.0, -2.0], [-1.0, 0.0], [-3.0, 0.0]];
    // `B` past the block's side, its far side on `x + 2y = 1` (mirrored: `y` and `x` negated).
    let past: &[[f64; 2]] = &[
        [1.0, 0.0],
        [3.0, 0.0],
        [3.0, -1.0],
        [5.0, -2.0],
        [5.0, 2.0],
        [1.0, 2.0],
    ];
    let past_below: &[[f64; 2]] = &[
        [1.0, 0.0],
        [1.0, -2.0],
        [5.0, -2.0],
        [5.0, 2.0],
        [3.0, 1.0],
        [3.0, 0.0],
    ];
    let past_left: &[[f64; 2]] = &[
        [-1.0, 0.0],
        [-1.0, 2.0],
        [-5.0, 2.0],
        [-5.0, -2.0],
        [-3.0, -1.0],
        [-3.0, 0.0],
    ];
    let past_below_left: &[[f64; 2]] = &[
        [-1.0, 0.0],
        [-3.0, 0.0],
        [-3.0, 1.0],
        [-5.0, 2.0],
        [-5.0, -2.0],
        [-1.0, -2.0],
    ];
    let pi = std::f64::consts::PI;
    // (A, `B` above and below the line, whether `A` is the notch, whether `B`'s section reaches
    // past `A`'s, |A|, the area of `B`'s section inside `A` — `B` lies outside the disk but for
    // the line)
    type Twin<'q> = (
        &'static str,
        fn() -> Profile2d,
        [&'q [[f64; 2]]; 2],
        bool,
        bool,
        f64,
        f64,
    );
    let (notch, bored) = (24.0 - pi, 2.0 * (16.0 - pi));
    let twins: [Twin<'_>; 6] = [
        (
            "a notched block",
            notched_block,
            [above, below],
            true,
            false,
            notch,
            4.0,
        ),
        (
            "a mirrored notched block",
            mirrored_notched_block,
            [above_left, below_left],
            true,
            false,
            notch,
            4.0,
        ),
        (
            "a notched block, B past its side",
            notched_block,
            [past, past_below],
            true,
            true,
            notch,
            4.0,
        ),
        (
            "a mirrored notched block, B past its side",
            mirrored_notched_block,
            [past_left, past_below_left],
            true,
            true,
            notch,
            4.0,
        ),
        (
            "a bored plate",
            bored_square,
            [above, below],
            false,
            true,
            bored,
            2.0,
        ),
        (
            "a bored plate, the boxes mirrored",
            bored_square,
            [above_left, below_left],
            false,
            true,
            bored,
            2.0,
        ),
    ];
    for (twin, a, [up, down], notched, reaches_past, vol, inside) in twins {
        let all = every_six(a, &[("above the line", up), ("below the line", down)]);
        assert_eq!(all.len(), 2 * 2 * 2 * 4, "{twin}: the family");
        for (p, six) in &all {
            identities_with(p, six, vol);
            let two_bodies = notched && p.height == Height::PastBoth;
            let b_less_a = match (reaches_past, p.height) {
                (true, _) => 1,
                (false, Height::OnBase | Height::Inside) => 0,
                (false, Height::PastTop) => 1,
                (false, Height::PastBoth) => 2,
            };
            let (b, common) = (p.b_volume(), inside * p.height.shared());
            let want = [
                (1, vol + b - common),
                (1, vol + b - common),
                (2, vol - common),
                (b_less_a, b - common),
                (1, common),
                (1, common),
            ];
            for (i, (got, (wn, wv))) in six.iter().zip(want).enumerate() {
                match (i, got) {
                    (2, Ok(_)) => assert!(two_bodies, "{twin}, {p}: A − B built"),
                    (2, Err(reason)) => {
                        assert!(!two_bodies, "{twin}, {p}: A − B refused");
                        assert_eq!(
                            *reason,
                            RejectReason::NonManifoldResultEdge,
                            "{twin}, {p}: A − B refused as {reason:?}"
                        );
                        continue;
                    }
                    (_, Err(reason)) => panic!("{twin}, {p}: [{i}] {reason:?}"),
                    _ => {}
                }
                if let Ok((n, v)) = got {
                    assert_eq!(*n, wn, "{twin}, {p}: [{i}] bodies");
                    assert!((v - wv).abs() < 1e-9, "{twin}, {p}: [{i}] {v}, want {wv}");
                }
            }
        }
    }
}
