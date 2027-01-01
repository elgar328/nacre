//! **A cell of the chart asked of the solids themselves** — what [`Chart::read_cell`] does where no
//! section and no wall speaks to a cell a lateral face is in: a point inside the cell, and the parity
//! of what the ray up its ruling meets of each solid's faces.

use super::*;
use crate::arrangement::OperandFaces;
use crate::planes::{ClassIx, WorldNum};
use combinatorics::{BoundEdges, CompFace, CompSurf};
use nacre_exact::cylinder_pair::{Frame, Pair, Ruling};
use nacre_exact::{HpBounded, Num, NumDef, Orient, Rat, cross3, cross3_hp, dot3_hp};
use nacre_geom::intersect::RingSide;

/// How many rulings of the cell are tried: a ray that runs through an edge or along a face says
/// nothing, and the ruling of a point beside it need not.
const RAYS: usize = 4;

impl Chart {
    /// **Which solids the cylinder's inside is in, at this cell** — `(in_a, in_b)`, the chamber
    /// [`read_bits`] reads off a label. `None` where no ray tried could be read.
    pub(super) fn ask_cell<N: WorldNum>(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        cyls: &[WorkingCyl<N>],
        k: usize,
        cell: &Cell,
        solids: &OperandFaces<N>,
    ) -> Option<(bool, bool)> {
        let WorkingCyl { def, crossings, .. } = &cyls[k];
        let frame = Frame::new(def);
        let n = self.at.len();
        // The rulings the cell lies between; none round a circle no event stands on.
        let mut between =
            (n > 0).then(|| [cell.slab, (cell.slab + 1) % n].map(|e| self.at[e].clone()));
        let half = NumDef::from(Rat::new(1, 2).expect("a half"));
        for _ in 0..RAYS {
            let at = frame.ruling_between(between.as_ref().map(|[a, b]| [a, b]));
            let height = |l: usize| match self.lines[l] {
                Line::Section(c) => frame.height_of(&jd.world_rat(c)?, &at),
                Line::Branch {
                    crossing,
                    piece,
                    leg,
                } => {
                    let x = &crossings[crossing];
                    x.pair
                        .height_on(x.pieces[piece].run.legs()[leg].branch.upper, &at)
                }
            };
            if let [Some(lo), Some(hi)] = cell.lines.map(height) {
                let z = lo.add(&hi).mul(&half);
                let ray = Ray {
                    jd,
                    cyls,
                    def,
                    from: frame.point(&at, &z),
                    frame: &frame,
                    at: &at,
                    z: &z,
                };
                // Where the ray leaves by an edge on cylinder `j`, the stretch says whether the sheet
                // of `j` inside this cylinder is the solid's.
                let inner_sheet = |s: usize, j: usize, up: bool| {
                    self.slabs[cell.slab].iter().find_map(|&l| {
                        let Line::Branch {
                            crossing,
                            piece,
                            leg,
                        } = self.lines[l]
                        else {
                            return None;
                        };
                        let x = &crossings[crossing];
                        (x.other == j && x.pieces[piece].run.legs()[leg].branch.upper == up)
                            .then(|| x.sheets[piece][s].there[0])
                    })
                };
                let held =
                    [0, 1].map(|s| ray.starts_in(&solids[s], &|j, up| inner_sheet(s, j, up)));
                if let [Some(a), Some(b)] = held {
                    return Some((a, b));
                }
            }
            let near = between.map_or_else(|| at.clone(), |[a, _]| a);
            between = Some([near, at]);
        }
        None
    }
}

/// The ray up a ruling of cylinder `def` — `at`, in its `frame` — from the point `from` at height `z`.
/// It runs along the cylinder; what is asked is asked of the points just inside it.
struct Ray<'a, 'j, N: Num = nacre_exact::Rat> {
    jd: &'a Judge<'j, WorkingPlane<N>>,
    cyls: &'a [WorkingCyl<N>],
    def: &'a nacre_exact::Cylinder<N>,
    frame: &'a Frame<N>,
    at: &'a Ruling,
    z: &'a NumDef,
    from: [NumDef; 3],
}

impl<N: WorldNum> Ray<'_, '_, N> {
    /// **Does the ray start in this solid?** — the parity of its faces the ray crosses. The faces on
    /// the ray's own cylinder run beside it. `inner_sheet` is whether the solid has the sheet of
    /// another cylinder inside this one, on the edge the two share on this ruling. `None` where a face
    /// could not be read, or the ray meets it at an edge that says nothing.
    fn starts_in(
        &self,
        faces: &[(ClassIx, CompFace<N>)],
        inner_sheet: &dyn Fn(usize, bool) -> Option<bool>,
    ) -> Option<bool> {
        let mut inside = false;
        // Two faces of one cylinder can end on one edge: it speaks once.
        let mut asked: Vec<(usize, bool)> = Vec::new();
        for (class, face) in faces {
            match &face.surf {
                CompSurf::Plane(c) => inside ^= self.meets_flat(*c, face)?,
                CompSurf::Cylinder(d) if d.same_surface(self.def) => {}
                CompSurf::Cylinder(d) => {
                    let (BoundEdges::Lateral(loops), ClassIx::Cyl(j)) = (&face.outer, *class)
                    else {
                        return None;
                    };
                    let pair = Pair::new(self.def, d);
                    let heights = [false, true].map(|up| pair.height_on(up, self.at));
                    let [Some(lo), Some(hi)] = &heights else {
                        continue;
                    };
                    if lo.cmp_value(hi).is_eq() {
                        return None;
                    }
                    let other = Frame::new(d);
                    for (up, h) in [(false, lo), (true, hi)] {
                        if !self.is_past(h)? {
                            continue;
                        }
                        let y = self.frame.point(self.at, h);
                        let x = combinatorics::StatedPoint::new(d, &other, &y);
                        match combinatorics::loop_parity(self.jd, d, loops, &x).ok()? {
                            RingSide::Inside => inside = !inside,
                            RingSide::Outside => {}
                            RingSide::OnBoundary if asked.contains(&(j, up)) => {}
                            RingSide::OnBoundary => {
                                asked.push((j, up));
                                inside ^= inner_sheet(j, up)?;
                            }
                        }
                    }
                }
            }
        }
        Some(inside)
    }

    /// Whether height `h` on the ruling is past the ray's start; `None` at it.
    fn is_past(&self, h: &NumDef) -> Option<bool> {
        match h.cmp_value(self.z) {
            Ordering::Less => Some(false),
            Ordering::Equal => None,
            Ordering::Greater => Some(true),
        }
    }

    /// Whether the ray crosses this face on plane class `c`.
    fn meets_flat(&self, c: usize, face: &CompFace<N>) -> Option<bool> {
        let Some(w) = self.jd.world_rat(c) else {
            return self.meets_boxed(face);
        };
        if nacre_exact::dot_sign(&[w[0].clone(), w[1].clone(), w[2].clone()], &self.def.dir())
            == Orient::Zero
        {
            // A plane along the ray holds it or misses it.
            let on = nacre_exact::plane_side_stated(&w, &self.from) == Orient::Zero;
            return (!on).then_some(false);
        }
        let h = self.frame.height_of(&w, self.at)?;
        if !self.is_past(&h)? {
            return Some(false);
        }
        let y = self.frame.point(self.at, &h);
        let side = |b: &BoundEdges<N>| match b {
            BoundEdges::Ring(r) => {
                combinatorics::stated_side_of(self.jd, self.cyls, &w, &y, r, Some(self.def))
            }
            BoundEdges::Circle(d) if d.same_surface(self.def) => Some(RingSide::Inside),
            BoundEdges::Circle(d) => Some(
                match nacre_exact::cylinder_radial_side_stated(&y, &d.origin(), &d.dir(), d.r2()) {
                    Orient::Negative => RingSide::Inside,
                    Orient::Positive => RingSide::Outside,
                    Orient::Zero => RingSide::OnBoundary,
                },
            ),
            BoundEdges::Lateral(_) => None,
        };
        let sides: Vec<RingSide> = std::iter::once(&face.outer)
            .chain(&face.inner)
            .map(side)
            .collect::<Option<_>>()?;
        if sides.contains(&RingSide::OnBoundary) {
            return None;
        }
        Some(sides[0] == RingSide::Inside && !sides[1..].contains(&RingSide::Inside))
    }

    /// [`Self::meets_flat`] of a face whose plane is not stated, read on its corners'
    /// intervals: across the ray the parity of the outline about it, along it the side of the plane
    /// three of the corners state. `None` where an interval proves no sign that is needed, and for a
    /// face an arc bounds.
    fn meets_boxed(&self, face: &CompFace<N>) -> Option<bool> {
        let prec = self.jd.standard.prec;
        let m = self.def.dir();
        let u = cross3(&m, &self.def.ref_dir())?;
        let v = cross3(&m, &u)?;
        // `(u, v, m)` is right-handed or left-handed as one; only products of two signs are read.
        let basis = [u, v, m].map(|e| e.map(|r| r.near(prec)));
        let [Some(x), Some(y), Some(z)] = self.from.each_ref().map(|c| c.hp(prec)) else {
            return None;
        };
        let from = [x, y, z];
        let outline = |b: &BoundEdges<N>| -> Option<(bool, Vec<[HpBounded; 3]>)> {
            let BoundEdges::Ring(ring) = b else {
                return None;
            };
            let mut at = Vec::with_capacity(ring.len());
            for e in ring {
                if matches!(e.carrier, combinatorics::Carrier::Arc(_)) {
                    return None;
                }
                let p = combinatorics::node_point_hp(self.jd, self.cyls, e.node)?;
                let d: [HpBounded; 3] = std::array::from_fn(|k| p[k].sub(&from[k], prec));
                at.push([0, 1, 2].map(|k| dot3_hp(&basis[k], &d, prec)));
            }
            Some((round_origin(&at, prec)?, at))
        };
        let (mut on, corners) = outline(&face.outer)?;
        for b in &face.inner {
            on = on && !outline(b)?.0;
        }
        if !on {
            return Some(false);
        }
        // The plane of three corners meets the ray at `(n·p₀)/n_m`: past the start where the two have
        // one sign.
        let from_first = |i: usize| -> [HpBounded; 3] {
            std::array::from_fn(|k| corners[i][k].sub(&corners[0][k], prec))
        };
        (1..corners.len())
            .flat_map(|i| (i + 1..corners.len()).map(move |j| (i, j)))
            .find_map(|(i, j)| {
                let n = cross3_hp(&from_first(i), &from_first(j), prec);
                let way = n[2].sign()?;
                Some((n, way))
            })
            .and_then(|(n, way)| Some(dot3_hp(&n, &corners[0], prec).sign()? == way))
    }
}

/// Whether the outline through these corners goes round the origin, in their first two coordinates —
/// the parity of its crossings of the first axis' positive half. `None` where a sign that is needed
/// is not proved: an edge wholly on the negative side is passed unasked.
fn round_origin(at: &[[HpBounded; 3]], prec: usize) -> Option<bool> {
    let mut inside = false;
    for (s, a) in at.iter().enumerate() {
        let b = &at[(s + 1) % at.len()];
        if a[0].sign() == Some(false) && b[0].sign() == Some(false) {
            continue;
        }
        let (from, to) = (a[1].sign()?, b[1].sign()?);
        if from != to {
            let turn = a[0].mul(&b[1], prec).sub(&a[1].mul(&b[0], prec), prec);
            inside ^= turn.sign()? == to;
        }
    }
    Some(inside)
}
