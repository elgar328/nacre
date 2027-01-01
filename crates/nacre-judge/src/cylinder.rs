//! **Where a point on a cylinder is, and which side of a plane it lies on** — the pierce point
//! `p ∩ q ∩ cylinder` and the questions asked of it, beside the plane predicates of
//! [`crate::predicate`]. The questions about a meet line's stored direction live here too
//! ([`Judge::stored_line_along`], [`Judge::line_pair_dir_sign`]), on the stored facings the pierce
//! names are ordered along.
//!
//! A cylinder that reaches a judgement is always stated in the world, in the number the boolean
//! counts in (`nacre-ops`' gate refuses one that is not before the arrangement starts), so what can
//! have no world statement is a plane, known by its witness triangle alone. A pierce point of two
//! stated planes is the exact `a + b√c` pair; one of a plane with no statement is an interval box,
//! solved from the witness's realization ([`nacre_exact::quad::plane_plane_cylinder_hp`]).
//!
//! The plane rows are read through the same ports as every other predicate
//! ([`PlaneWitness`]): the world name's narrow coefficients, its sense, the witness triangle and
//! `frame_sign`. Nothing here reads a cached coordinate.

use crate::kernel::frame3::{lines_agree_judge, meet_hp, plane_hp};
use crate::predicate::{Judge, PlaneWitness, Site};
use nacre_exact::quad::{MeetLine, QuadRoot, QuadVal};
use nacre_exact::{Cylinder, HpBounded, Num, Orient, Rat};

/// **Where a pierce point is** — what [`Judge::pierce`] solves a pierce name to, and the one vessel
/// every question about the point reads.
///
/// The questions are this type's methods, so a caller asks *what it wants to know* (a side, an
/// interval) and never which number answers it. A caller that needs the exact pair itself — an
/// `a + b√c` comparison, a rational root — takes [`PiercePoint::into_exact`] or
/// [`PiercePoint::exact`] and declines where there is none.
// The exact arm is the wide one and the common one; its holders already box the whole point, so
// boxing the arm again would buy nothing.
#[allow(clippy::large_enum_variant)]
#[derive(Clone)]
pub enum PiercePoint<N: Num = Rat> {
    /// The meet line of the name's two planes and the root along it: `base + s·dir` with
    /// `s = a + b√c`, both planes stated in the world.
    Exact(MeetLine<N>, QuadVal<N>),
    /// A point one of whose planes has no world statement: its definition — the name's two planes,
    /// its root and its cylinder — and the interval box that holds it at the operation's precision.
    /// The definition is what the questions below answer **by name** where an interval cannot (a
    /// point on one of its own planes; two points of one ruling), and what realizes the point
    /// deeper.
    Bounded {
        at: Box<[HpBounded; 3]>,
        planes: [usize; 2],
        root: QuadRoot,
        cyl: usize,
        def: Box<Cylinder<N>>,
    },
}

#[cfg(all(test, debug_assertions))]
thread_local! {
    /// How many pierce names this thread compared between the two roads.
    static COMPARISONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

impl<W: PlaneWitness> Judge<'_, W> {
    /// **Solve the pierce name `(planes, cyl, root)`** on cylinder `def`.
    ///
    /// Both planes stated in the world: the exact meet ([`nacre_exact::quad::plane_plane_cylinder`])
    /// and the root by name ([`QuadRoot::crossing`]). Otherwise the interval meet at this
    /// operation's precision, which holds a crossing only where it proves two roots apart.
    ///
    /// `None` for:
    /// * **a stated pair the exact solve cannot carry** — a plane with no narrow rational
    ///   description (a `Wide` name), or the checked arithmetic leaving `Rat`;
    /// * **a meet without the name's root** — the name was minted from this same meet, so only a
    ///   naming defect produces it;
    /// * on the interval road, **a root the box cannot form**: a tangency (an interval proves two
    ///   roots apart, never one double root), a line not proved off the axis direction (`|ℓ × m|²`
    ///   on zero), or a discriminant not proved positive — on zero, or negative (the line misses).
    pub fn pierce(
        &self,
        planes: [usize; 2],
        cyl: usize,
        def: &Cylinder<W::N>,
        root: QuadRoot,
    ) -> Option<PiercePoint<W::N>> {
        let (o, m, r2) = (def.origin(), def.dir(), def.r2());
        // **The interval road is for a plane with no world statement, and only for it.** A named
        // pair whose exact solve fails (a wide name, an overflow) keeps declining here under its
        // own name: answering it by intervals would put a second number on a population the exact
        // road owns.
        if planes
            .iter()
            .any(|&c| self.planes[c].world_name().is_none())
        {
            let at = self.pierce_box(planes, def, root, self.standard.prec)?;
            return Some(PiercePoint::Bounded {
                at: Box::new(at),
                planes,
                root,
                cyl,
                def: Box::new(def.clone()),
            });
        }
        let (p1, p2) = (self.world_rat(planes[0])?, self.world_rat(planes[1])?);
        let (line, s) = root.crossing(&nacre_exact::quad::plane_plane_cylinder(
            &p1, &p2, &o, &m, r2,
        )?)?;
        #[cfg(debug_assertions)]
        {
            let name = (planes, cyl, root);
            if self.with_compared(|c| !c.get(&name).is_some_and(|d| d.same_numbers(def))) {
                self.debug_assert_bounded_holds_exact(planes, def, root, &line, &s);
                self.with_compared(|c| c.insert(name, def.clone()));
            }
        }
        Some(PiercePoint::Exact(line, s))
    }

    /// **The pierce name `(planes, root)` on cylinder `def` as an interval box at `prec`** — the
    /// interval meet ([`nacre_exact::quad::plane_plane_cylinder_hp`]) of the two planes as the name
    /// orders them ([`Self::canon_hp`]). `None` for a tangency (an interval proves two roots apart,
    /// never one double root) or a discriminant it cannot separate from zero.
    fn pierce_box(
        &self,
        planes: [usize; 2],
        def: &Cylinder<W::N>,
        root: QuadRoot,
        prec: usize,
    ) -> Option<[HpBounded; 3]> {
        let line = nacre_exact::quad::plane_plane_cylinder_hp(
            &self.canon_hp(planes[0], prec),
            &self.canon_hp(planes[1], prec),
            &def.origin(),
            &def.dir(),
            def.r2(),
            prec,
        )?;
        match root {
            QuadRoot::Lo => line.root(false, prec),
            QuadRoot::Hi => line.root(true, prec),
            QuadRoot::Double => None,
        }
    }

    /// **The interval road answers for the named population too, where it can be checked.** Every
    /// exact pierce point is also solved the interval way, once per name on a judge
    /// ([`nacre_exact::quad::plane_plane_cylinder_hp`] on the same coefficients, the same root by
    /// name), and the two boxes must overlap — both hold the true point. A convention that
    /// differed between the roads (a root order, a line direction) would put the interval point on
    /// the other ruling and fail here on the first named crossing.
    #[cfg(debug_assertions)]
    fn debug_assert_bounded_holds_exact(
        &self,
        planes: [usize; 2],
        def: &Cylinder<W::N>,
        root: QuadRoot,
        line: &MeetLine<W::N>,
        s: &QuadVal<W::N>,
    ) {
        #[cfg(test)]
        COMPARISONS.with(|n| n.set(n.get() + 1));
        let prec = self.standard.prec;
        let Some(at) = self.pierce_box(planes, def, root, prec) else {
            return;
        };
        let Some(ex) = PiercePoint::Exact(line.clone(), s.clone()).point_hp(self) else {
            return;
        };
        debug_assert!(
            (0..3).all(|k| ex[k].sub(&at[k], prec).sign().is_none()),
            "the interval road put a named pierce point somewhere the exact road does not"
        );
    }

    /// Plane `k`'s world name as narrow rational coefficients — the one description the cylinder
    /// roads compare against a world axis. `None` with no world statement, or a `Wide` one.
    pub fn world_rat(&self, k: usize) -> Option<[W::N; 4]> {
        W::N::name_row(self.planes[k].world_name()?).cloned()
    }

    /// The same coefficients **turned to face the way the plane does** — the name's normal times
    /// its sense ([`PlaneWitness::world_sense`]): the frame every direction sign and cell label
    /// («above») is written in.
    ///
    /// The name is canonical — first nonzero component positive — and points the **other way**
    /// from the plane on half the planes, so a rule spelled against it reads backwards on exactly
    /// those. The turn is the truth's (the world name's sense), never a comparison with a plane
    /// cache: that cache is a rounded image, and the name needs no second description to say
    /// which way it faces.
    pub fn stored_world_rat(&self, k: usize) -> Option<[W::N; 4]> {
        let c = self.world_rat(k)?;
        if self.planes[k].world_sense()? > 0 {
            return Some(c);
        }
        nacre_exact::vec_neg(&c)
    }

    /// **Canonical → outward**: the sign that carries plane `k`'s world name ([`Self::world_rat`])
    /// to the frame `orient3d` answers in — `κ · frame_sign`.
    ///
    /// **The name is the plane's *name*, not an oriented normal.** `orient3d` answers against the
    /// plane's **outward** normal, and the name may point either way along the plane's facing. The
    /// world name's sense (`κ`, [`PlaneWitness::world_sense`]) relates the two — read off the
    /// truth, never off a plane cache — and `frame_sign` carries the plane's facing to the root
    /// face's outward. `None` with no world statement.
    pub fn outward_fix(&self, k: usize) -> Option<i8> {
        let w = &self.planes[k];
        Some(w.world_sense()? * w.frame_sign())
    }

    /// **Plane `k` facing the way it is stored, as an interval** — the world statement turned by its
    /// sense exactly where there is one, else the witness triangle's plane turned by `frame_sign`:
    /// the triangle runs outward (`n_out = frame_sign · n_P`), so `frame_sign` carries it back to
    /// the stored normal.
    ///
    /// For a plane with no world statement this **is** its canonical direction too: such a plane
    /// has no name whose sign could disagree, so the one direction it has — the stored one — is the
    /// one a pierce name's roots are ordered along (`n₁ × n₂`).
    pub(crate) fn stored_hp(&self, k: usize, prec: usize) -> [HpBounded; 4] {
        if let Some(w) = self.stored_world_rat(k) {
            return w.map(|x| x.near(prec));
        }
        self.witness_hp(k, prec).map(|x| {
            if self.planes[k].frame_sign() < 0 {
                negate(&x, prec)
            } else {
                x
            }
        })
    }

    /// The side of plane `q` the stated point `at` lies on, in the convention of
    /// [`Self::orient3d`], as a pierce point is read ([`PiercePoint::side`]): exactly from `q`'s
    /// narrow world statement, off interval boxes where `q` has no world name, and `None` where the
    /// boxes do not part the two or the name is wide.
    pub fn stated_side(&self, q: usize, at: &[nacre_exact::NumDef; 3]) -> Option<i8> {
        if let Some(w) = self.world_rat(q) {
            let side = nacre_exact::plane_side_stated(&w, at);
            return Some(self.outward_fix(q)? * side.signum());
        }
        if self.planes[q].world_name().is_some() {
            return None;
        }
        let prec = self.standard.prec;
        let at = nacre_exact::NumDef::hp_all(at, prec)?;
        let [n @ .., d] = &self.outward_hp(q, prec);
        sign_i8(&nacre_exact::dot3_hp(n, at.first_chunk()?, prec).add(d, prec))
    }

    /// Plane `k` facing **outward** (`n_out = frame_sign · n_P`, the frame `orient3d` answers in)
    /// as an interval — exactly from the world statement where there is one, else the witness
    /// triangle, which runs outward by construction.
    pub(crate) fn outward_hp(&self, k: usize, prec: usize) -> [HpBounded; 4] {
        if self.planes[k].world_name().is_some() {
            return self.stored_hp(k, prec).map(|x| {
                if self.planes[k].frame_sign() < 0 {
                    negate(&x, prec)
                } else {
                    x
                }
            });
        }
        self.witness_hp(k, prec)
    }

    /// **Which way plane `k`'s canonical direction faces against its stored one** — the world
    /// name's sense where there is one ([`PlaneWitness::world_sense`]), else `+1`: a plane with no
    /// world name has no name whose sign could disagree, so its canonical direction **is** the
    /// stored one. The one statement of that rule; every reader of a canonical direction reads it
    /// here.
    pub fn canon_sense(&self, k: usize) -> i8 {
        self.planes[k].world_sense().unwrap_or(1)
    }

    /// The coefficients a pierce name's roots are ordered by — the world name exactly where it
    /// has a narrow one (what the exact solve reads), else the stored facing ([`Self::stored_hp`])
    /// turned to the canonical direction ([`Self::canon_sense`]).
    pub(crate) fn canon_hp(&self, k: usize, prec: usize) -> [HpBounded; 4] {
        if let Some(w) = self.world_rat(k) {
            return w.map(|x| x.near(prec));
        }
        let stored = self.stored_hp(k, prec);
        if self.canon_sense(k) < 0 {
            stored.map(|x| negate(&x, prec))
        } else {
            stored
        }
    }

    /// Whether the witness triangle and the world statement agree in sign on every component the
    /// interval decides — the premise [`Self::stored_hp`] stands on for a plane with no world
    /// statement: the triangle turned by `frame_sign` faces the way the stored normal does. Checked
    /// where both exist (the two arms of [`Self::stored_hp`] side by side); `true` when there is no
    /// world statement to check.
    #[cfg(debug_assertions)]
    pub fn witness_agrees_with_world(&self, k: usize) -> bool {
        let Some(w) = self.stored_world_rat(k) else {
            return true;
        };
        let prec = self.standard.prec;
        let t = self.witness_hp(k, prec);
        (0..3).all(|i| {
            let stored = if self.planes[k].frame_sign() < 0 {
                negate(&t[i], prec)
            } else {
                t[i].clone()
            };
            w[i].is_nought()
                || stored
                    .sign()
                    .is_none_or(|pos| pos == (w[i].orient() == Orient::Positive))
        })
    }

    /// The witness triangle's plane ([`plane_hp`]) — outward.
    fn witness_hp(&self, k: usize, prec: usize) -> [HpBounded; 4] {
        let t = self.planes[k].tri_pt3();
        plane_hp(&t[0], &t[1], &t[2], prec)
    }
}

/// **A point a cylinder question orders** — the meet of three planes, a pierce point,
/// or a point by its coordinates.
pub enum CylPoint<'p, N: Num = Rat> {
    /// The three planes' meet, by their table indices.
    Three([usize; 3]),
    /// A pierce point.
    Pierce(&'p PiercePoint<N>),
    /// A point stated by its coordinates.
    Stated(&'p [nacre_exact::NumDef; 3]),
}

impl<N: Num> Clone for CylPoint<'_, N> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<N: Num> Copy for CylPoint<'_, N> {}

/// **A line along a cylinder's axis, as the caller holds it** — what
/// [`Judge::axis_line_off_arcs`] reads.
pub enum AxisLine<'p, N: Num = Rat> {
    /// The line through a point, whose interval box gives its direction off the axis.
    Through(CylPoint<'p, N>),
    /// The meet of two plane classes, both along the axis — stated by the caller, as
    /// [`Judge::parallel_line_off`] asks.
    Meet(usize, usize),
}

impl<N: Num> Clone for AxisLine<'_, N> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<N: Num> Copy for AxisLine<'_, N> {}

/// **A coordinate along a cylinder's axis** (`m · x`) — stated exactly (`a + b√c`, for a point
/// with exact coordinates, an exact meet or on a plane across the axis), or the point whose
/// interval box gives it.
pub enum AxisValue<'p, N: Num = Rat> {
    /// The coordinate, exact.
    Stated(&'p QuadVal<N>),
    /// A point with no exact statement of the coordinate — three planes' meet or a pierce point.
    Point(CylPoint<'p, N>),
}

impl<N: Num> Clone for AxisValue<'_, N> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<N: Num> Copy for AxisValue<'_, N> {}

impl<W: PlaneWitness> Judge<'_, W> {
    /// **A three-plane point as an interval** — its three planes' witness triangles ([`plane_hp`])
    /// met at `prec` ([`meet_hp`]): a box that holds the true point whether or not the planes have
    /// a world statement. `None` for a meet the precision could not separate.
    pub fn three_hp(&self, t: [usize; 3], prec: usize) -> Option<[HpBounded; 3]> {
        meet_hp(&t.map(|k| self.witness_hp(k, prec)), prec)
    }

    /// Either kind of point as an interval at `prec`.
    fn point_box(&self, p: CylPoint<'_, W::N>, prec: usize) -> Option<[HpBounded; 3]> {
        match p {
            CylPoint::Three(t) => self.three_hp(t, prec),
            CylPoint::Pierce(m) => m.point_hp_at(self, prec),
            CylPoint::Stated(at) => nacre_exact::NumDef::hp_all(at, prec)?.try_into().ok(),
        }
    }

    /// **Which of two points has the larger coordinate on world axis `axis`** — `+1` for `a`, read
    /// off their interval boxes. `None` where a box cannot be formed or the two cannot be told
    /// apart: these are two distinct names, so an unseparated pair is never read as a tie.
    pub fn world_order(
        &self,
        a: CylPoint<'_, W::N>,
        b: CylPoint<'_, W::N>,
        axis: usize,
    ) -> Option<i8> {
        sign_i8(&self.world_diff(a, b, axis, self.standard.prec)?)
    }

    /// `x_a − x_b` on world axis `axis`, at `prec`.
    fn world_diff(
        &self,
        a: CylPoint<'_, W::N>,
        b: CylPoint<'_, W::N>,
        axis: usize,
        prec: usize,
    ) -> Option<HpBounded> {
        let (x, y) = (self.point_box(a, prec)?, self.point_box(b, prec)?);
        Some(x[axis].sub(&y[axis], prec))
    }

    /// **`sign((a − b) · d)` for two points on the line `p ∩ q`**, `d` its stored direction
    /// (`n_p × n_q`, [`Self::stored_hp`]) — read off interval boxes. `None` where they cannot
    /// separate the two: distinct names, so never a tie.
    pub fn line_order(
        &self,
        p: usize,
        q: usize,
        a: &PiercePoint<W::N>,
        b: &PiercePoint<W::N>,
    ) -> Option<i8> {
        sign_i8(&self.line_diff(p, q, a, b, self.standard.prec)?)
    }

    /// `(a − b) · (n_p × n_q)` at `prec`.
    fn line_diff(
        &self,
        p: usize,
        q: usize,
        a: &PiercePoint<W::N>,
        b: &PiercePoint<W::N>,
        prec: usize,
    ) -> Option<HpBounded> {
        let (x, y) = (a.point_hp_at(self, prec)?, b.point_hp_at(self, prec)?);
        let d = self.stored_cross_hp(p, q, prec);
        let diff: [HpBounded; 3] = core::array::from_fn(|k| x[k].sub(&y[k], prec));
        Some(nacre_exact::dot3_hp(&diff, &d, prec))
    }

    /// **Which way the line `p ∩ q` runs along the direction `m`** — the sign of
    /// `(n_p × n_q) · m` over the stored facings ([`Self::stored_hp`]), the direction a pierce
    /// name's roots are ordered along, at the standard precision. `None` where the interval
    /// straddles zero; a line along a cylinder's axis `m` keeps it away from zero.
    pub fn stored_line_along(&self, p: usize, q: usize, m: &[W::N; 3]) -> Option<i8> {
        let prec = self.standard.prec;
        let d = self.stored_cross_hp(p, q, prec);
        let m = m.each_ref().map(|x| x.near(prec));
        sign_i8(&nacre_exact::dot3_hp(&d, &m, prec))
    }

    /// **Do the lines `p ∩ q` and `a ∩ b` run the same way?** — the sign of
    /// `(n_p × n_q) · (n_a × n_b)` over the stored facings ([`Self::stored_hp`]): `+1` the same
    /// way, `-1` the other way, and `0` where it is not proved, recorded in [`Judge::notes`] as
    /// [`Site::LinePairDir`].
    ///
    /// Asked of **two plane pairs that hold one line**, `p` not parallel to `q` — the planes a
    /// line's faces lie on. The two directions are then parallel and neither is zero, so the sign
    /// exists ([`lines_agree_judge`]). The pairs answer with no arithmetic where they are one pair:
    /// `(p, q)` runs the way it runs, `(q, p)` the other way, and a pair of one plane twice has no
    /// direction (`0`).
    pub fn line_pair_dir_sign(&self, p: usize, q: usize, a: usize, b: usize) -> i8 {
        if p == q || a == b {
            return 0;
        }
        if (a, b) == (p, q) {
            return 1;
        }
        if (a, b) == (q, p) {
            return -1;
        }
        self.record(
            Site::LinePairDir { p, q, a, b },
            lines_agree_judge(
                |prec| {
                    (
                        self.stored_cross_hp(p, q, prec),
                        self.stored_cross_hp(a, b, prec),
                    )
                },
                self.standard,
            ),
        )
    }

    /// `n_p × n_q` over the stored facings at `prec` — the stored direction of the line `p ∩ q`.
    fn stored_cross_hp(&self, p: usize, q: usize, prec: usize) -> [HpBounded; 3] {
        let (np, nq) = (self.stored_hp(p, prec), self.stored_hp(q, prec));
        let ([np @ .., _], [nq @ .., _]) = (&np, &nq);
        nacre_exact::cross3_hp(np, nq, prec)
    }

    /// **The order of two coordinates along cylinder `def`'s axis.** Two stated ones compare
    /// exactly ([`QuadVal::cmp_value`]); a pair with a point compares by intervals — the point's
    /// box dotted with the axis, a stated value realized — and is never a tie: `None` where they
    /// cannot be separated.
    pub fn axis_order(
        &self,
        def: &Cylinder<W::N>,
        a: AxisValue<'_, W::N>,
        b: AxisValue<'_, W::N>,
    ) -> Option<core::cmp::Ordering> {
        if let (AxisValue::Stated(x), AxisValue::Stated(y)) = (a, b) {
            return x.cmp_value(y);
        }
        let positive = self.axis_diff(def, a, b, self.standard.prec)?.sign()?;
        Some(Orient::from_positive(positive).into())
    }

    /// `m · (x_a − x_b)` at `prec`, a stated value realized.
    fn axis_diff(
        &self,
        def: &Cylinder<W::N>,
        a: AxisValue<'_, W::N>,
        b: AxisValue<'_, W::N>,
        prec: usize,
    ) -> Option<HpBounded> {
        let m = def.dir().map(|x| x.near(prec));
        let hp = |v: AxisValue<'_, W::N>| match v {
            AxisValue::Stated(q) => nacre_exact::quad_hp(q, prec),
            AxisValue::Point(p) => {
                let at = self.point_box(p, prec)?;
                Some(nacre_exact::dot3_hp(&at, &m, prec))
            }
        };
        Some(hp(a)?.sub(&hp(b)?, prec))
    }
}

impl<W: PlaneWitness> Judge<'_, W> {
    /// The line `p ∩ q` against cylinder `def`, as intervals at this operation's precision — the
    /// two planes as a pierce name orders them ([`Self::canon_hp`]).
    fn meet_line_hp(
        &self,
        p: usize,
        q: usize,
        def: &Cylinder<W::N>,
        prec: usize,
    ) -> Option<nacre_exact::quad::LineQuadHp> {
        nacre_exact::quad::plane_plane_cylinder_hp(
            &self.canon_hp(p, prec),
            &self.canon_hp(q, prec),
            &def.origin(),
            &def.dir(),
            def.r2(),
            prec,
        )
    }

    /// **Does the line `p ∩ q` cross cylinder `def` in two points?** — `Some(true)` two crossings,
    /// `Some(false)` a miss, both read off the discriminant's sign once the line is proved not
    /// parallel to the axis (`A > 0`). `None` where the intervals cannot say: a tangency or an
    /// axis-parallel line is a statement an interval cannot make.
    pub(crate) fn line_crosses(&self, p: usize, q: usize, def: &Cylinder<W::N>) -> Option<bool> {
        let line = self.meet_line_hp(p, q, def, self.standard.prec)?;
        if line.a.sign() != Some(true) {
            return None;
        }
        line.disc(self.standard.prec).sign()
    }

    /// **Is the line `p ∩ q`, exactly parallel to the axis, off cylinder `def`'s surface?** — its
    /// constant term `C ≠ 0` proved (inside the solid or outside it, never on the surface). `false`
    /// where it is not proved; the caller states the parallelism.
    pub(crate) fn parallel_line_off(&self, p: usize, q: usize, def: &Cylinder<W::N>) -> bool {
        self.meet_line_hp(p, q, def, self.standard.prec)
            .is_some_and(|line| line.c.sign().is_some())
    }

    /// **Does plane `k`, along cylinder `def`'s axis, cut its lateral?** — the axis's offset from
    /// the plane `n·o + d`, squared, against `r²|n|²`, on the plane's outward interval
    /// ([`Self::outward_hp`]). `Some(true)` within the radius (two rulings), `Some(false)` beyond it
    /// (the whole cylinder on one side), `None` where the intervals cannot say.
    pub fn plane_cuts(&self, k: usize, def: &Cylinder<W::N>) -> Option<bool> {
        Some(!self.cut_value(k, def, self.standard.prec)?.sign()?)
    }

    /// `(n·o + d)² − r²|n|²` on plane `k`'s outward interval at `prec`.
    fn cut_value(&self, k: usize, def: &Cylinder<W::N>, prec: usize) -> Option<HpBounded> {
        let pl = self.outward_hp(k, prec);
        let o = def.origin().map(|x| x.near(prec));
        let [n @ .., d] = &pl;
        let off = nacre_exact::dot3_hp(n, &o, prec).add(d, prec);
        let nn = nacre_exact::dot3_hp(n, n, prec);
        let r2 = W::N::square_near(def.r2(), prec)?;
        Some(off.mul(&off, prec).sub(&r2.mul(&nn, prec), prec))
    }

    /// **Which of plane `wall`'s two rulings of `def` the line along the axis through the rational
    /// point `p` is** — [`PiercePoint::ruling_side`]'s sign, asked of a point given by value, at
    /// the standard precision; `None` where the interval straddles zero.
    pub fn ruling_side_at(&self, wall: usize, def: &Cylinder<W::N>, p: &[W::N; 3]) -> Option<i8> {
        let prec = self.standard.prec;
        sign_i8(&self.ruling_value(wall, def, &p.each_ref().map(|x| x.near(prec)), prec))
    }

    /// `(x − o) · (m × n_wall)` at `prec` — the side of the plane through the axis that tells
    /// `wall`'s two rulings apart.
    fn ruling_value(
        &self,
        wall: usize,
        def: &Cylinder<W::N>,
        at: &[HpBounded; 3],
        prec: usize,
    ) -> HpBounded {
        let n = self.canon_hp(wall, prec);
        let m = def.dir().map(|x| x.near(prec));
        let o = def.origin().map(|x| x.near(prec));
        let [n @ .., _] = &n;
        let c = nacre_exact::cross3_hp(&m, n, prec);
        let d = [
            at[0].sub(&o[0], prec),
            at[1].sub(&o[1], prec),
            at[2].sub(&o[2], prec),
        ];
        nacre_exact::dot3_hp(&d, &c, prec)
    }

    /// **Are two points proved apart?** — some coordinate of their interval boxes separated.
    /// `false` is «not shown» (a box that cannot be formed included), never «one point».
    pub fn points_apart(&self, a: CylPoint<'_, W::N>, b: CylPoint<'_, W::N>) -> bool {
        let prec = self.standard.prec;
        let (Some(x), Some(y)) = (self.point_box(a, prec), self.point_box(b, prec)) else {
            return false;
        };
        (0..3).any(|k| y[k].sub(&x[k], prec).sign().is_some())
    }

    /// **Which side of cylinder `def`'s lateral surface point `p` lies on** — [`Orient::Negative`]
    /// inside its radius, [`Orient::Zero`] on the surface, [`Orient::Positive`] outside. A point
    /// stated in the world is read exactly: three stated planes, and a pierce point at a rational
    /// root, by [`nacre_exact::cylinder_radial_side`] at the point; a pierce point at an irrational
    /// root by [`nacre_exact::quad::radial_side_signed`]. A point a plane of whose name has no world
    /// statement is read off its interval box at the operation's precision, which proves inside or
    /// outside and never «on». `None` where the box straddles the surface, and — as
    /// [`PiercePoint::ruling_side`] rules — for a name with no narrow rational description (a `Wide`
    /// name, the exact road's population) or an overflow.
    pub fn radial_side(&self, p: CylPoint<'_, W::N>, def: &Cylinder<W::N>) -> Option<Orient> {
        let (o, m, r2) = (def.origin(), def.dir(), def.r2());
        let side = match p {
            CylPoint::Three(t) => {
                if t.iter().any(|&k| self.planes[k].world_name().is_none()) {
                    return self.radial_box(p, def, self.standard.prec);
                }
                let x = W::N::meet([
                    self.world_rat(t[0])?,
                    self.world_rat(t[1])?,
                    self.world_rat(t[2])?,
                ])?;
                nacre_exact::cylinder_radial_side(&x, &o, &m, r2)
            }
            CylPoint::Stated(at) => nacre_exact::cylinder_radial_side_stated(at, &o, &m, r2),
            CylPoint::Pierce(pt) => {
                let Some((line, s)) = pt.exact() else {
                    return self.radial_box(p, def, self.standard.prec);
                };
                match W::N::quad_num(s) {
                    Some(r) => nacre_exact::cylinder_radial_side(&line.point_at(r)?, &o, &m, r2),
                    None => nacre_exact::quad::radial_side_signed(def, (line, s))?,
                }
            }
        };
        // The box reads the sign the exact road does, checked wherever it decides — as
        // [`PiercePoint::side`] checks its own.
        #[cfg(debug_assertions)]
        if let Some(iv) = self.radial_box(p, def, self.standard.prec) {
            debug_assert_eq!(
                iv, side,
                "the interval radial side disagrees with the exact one"
            );
        }
        Some(side)
    }

    /// `|w|²|m|² − (w·m)² − r²|m|²` at `p`'s interval box, `w` its offset from the axis origin and
    /// `m` the axis — negative inside the radius, positive outside — as a sign; `None` where it
    /// straddles zero or the box cannot be formed.
    fn radial_box(
        &self,
        p: CylPoint<'_, W::N>,
        def: &Cylinder<W::N>,
        prec: usize,
    ) -> Option<Orient> {
        let x = self.point_box(p, prec)?;
        let (o, m) = (def.origin(), def.dir());
        let w: [HpBounded; 3] = core::array::from_fn(|k| x[k].sub(&o[k].near(prec), prec));
        let mh: [HpBounded; 3] = core::array::from_fn(|k| m[k].near(prec));
        let mm = nacre_exact::dot3_hp(&mh, &mh, prec);
        let ww = nacre_exact::dot3_hp(&w, &w, prec);
        let wm = nacre_exact::dot3_hp(&w, &mh, prec);
        let r2 = W::N::square_near(def.r2(), prec)?;
        let v = ww
            .mul(&mm, prec)
            .sub(&wm.mul(&wm, prec), prec)
            .sub(&r2.mul(&mm, prec), prec);
        Some(Orient::from_positive(v.sign()?))
    }

    /// **Does the line along cylinder `def`'s axis miss every arc of `arcs`?** — each arc two radial
    /// directions `[from, to]`, counter-clockwise about the axis direction `m` (ends included in the
    /// arc; `from` and `to` pointing one way is the whole turn, whatever that one direction is). The
    /// arcs are the lateral faces', so an empty list is no face and the answer is `true`; a caller
    /// that could not state a face passes no list rather than an empty one.
    ///
    /// The test reads only the line's direction off the axis, so it holds whether the line lies on
    /// the cylinder or beside it, which an interval cannot tell apart. A line through a point
    /// ([`AxisLine::Through`]) is asked that alone. The meet of two planes ([`AxisLine::Meet`]) is
    /// also off when it is proved off the surface ([`Self::parallel_line_off`]) — a line inside the
    /// radius at a direction an arc holds misses the face, which its direction cannot say — and is
    /// read at the base point of its interval line; two parallel planes have none. `true` is a proof;
    /// `false` where an arc may hold the direction, the box cannot be formed, or the arithmetic
    /// overflows.
    pub fn axis_line_off_arcs(
        &self,
        def: &Cylinder<W::N>,
        line: AxisLine<'_, W::N>,
        arcs: &[[[W::N; 3]; 2]],
    ) -> bool {
        let prec = self.standard.prec;
        let b = match line {
            AxisLine::Through(at) => self.point_box(at, prec),
            AxisLine::Meet(p, q) => {
                if self.parallel_line_off(p, q, def) {
                    return true;
                }
                self.meet_line_hp(p, q, def, prec).map(|l| l.base)
            }
        };
        b.is_some_and(|b| self.box_off_arcs(def, &b, arcs))
    }

    /// [`Self::axis_line_off_arcs`] at a point's interval box.
    fn box_off_arcs(
        &self,
        def: &Cylinder<W::N>,
        b: &[HpBounded; 3],
        arcs: &[[[W::N; 3]; 2]],
    ) -> bool {
        let prec = self.standard.prec;
        let hp = |v: &[W::N; 3]| v.each_ref().map(|x| x.near(prec));
        let (o, m) = (hp(&def.origin()), hp(&def.dir()));
        // The point less the axis origin. Its axis component needs no removing: a turn about the
        // axis, `(x × v) · m`, does not change when `v` gains a multiple of `m`.
        let v: [HpBounded; 3] = std::array::from_fn(|k| b[k].sub(&o[k], prec));
        // The sign of `(x × y) · m`: `Some(true)` when `y` is counter-clockwise of `x` by less than
        // a half turn, `None` where the box straddles.
        let turn = |x: &[HpBounded; 3], y: &[HpBounded; 3]| {
            nacre_exact::dot3_hp(&nacre_exact::cross3_hp(x, y, prec), &m, prec).sign()
        };
        arcs.iter().all(|[from, to]| {
            let ft = nacre_exact::turn_sign(from, to, &def.dir());
            let (f, t) = (hp(from), hp(to));
            if ft == Orient::Positive {
                // Inside exactly when `v` is counter-clockwise of `from` and clockwise of `to`.
                turn(&f, &v) == Some(false) || turn(&v, &t) == Some(false)
            } else if ft == Orient::Negative {
                // The complement of the shorter way round from `to` to `from`.
                turn(&t, &v) == Some(true) && turn(&v, &f) == Some(true)
            } else {
                // `from` and `to` on one line: the dot product says which way.
                match nacre_exact::dot_sign(from, to) {
                    Orient::Negative => turn(&f, &v) == Some(false), // exactly a half turn
                    _ => false,                                      // the whole turn
                }
            }
        })
    }

    /// **Is `n` strictly inside the counter-clockwise arc `lo → hi`**, three points of cylinder
    /// `def`, read from their interval boxes: travelling counter-clockwise about the axis `m`,
    /// `(lo, n, hi)` is in that order exactly when `m · ((n − lo) × (hi − lo)) > 0` — the sign of the
    /// triangle's turn about the axis. A part of either difference along `m` drops out of that
    /// product, so it is the turn of the three points seen across the axis and they need not share a
    /// height. `None` where the boxes cannot say (two names for one point among them, a point at an
    /// end, or too little precision).
    pub fn circle_turn(
        &self,
        def: &Cylinder<W::N>,
        lo: CylPoint<'_, W::N>,
        n: CylPoint<'_, W::N>,
        hi: CylPoint<'_, W::N>,
    ) -> Option<bool> {
        self.turn_value(def, lo, n, hi, self.standard.prec)?.sign()
    }

    /// `m · ((n − lo) × (hi − lo))` at `prec`.
    fn turn_value(
        &self,
        def: &Cylinder<W::N>,
        lo: CylPoint<'_, W::N>,
        n: CylPoint<'_, W::N>,
        hi: CylPoint<'_, W::N>,
        prec: usize,
    ) -> Option<HpBounded> {
        let (a, b, c) = (
            self.point_box(lo, prec)?,
            self.point_box(n, prec)?,
            self.point_box(hi, prec)?,
        );
        let m = def.dir().map(|x| x.near(prec));
        let e1 = [
            b[0].sub(&a[0], prec),
            b[1].sub(&a[1], prec),
            b[2].sub(&a[2], prec),
        ];
        let e2 = [
            c[0].sub(&a[0], prec),
            c[1].sub(&a[1], prec),
            c[2].sub(&a[2], prec),
        ];
        let x = nacre_exact::cross3_hp(&e1, &e2, prec);
        Some(nacre_exact::dot3_hp(&m, &x, prec))
    }
}

/// **How the line of two planes meets a cylinder** — [`Judge::line_meet`]'s answer, one vocabulary
/// for both roads. The exact road names every shape [`nacre_exact::quad::CylinderMeet`] does; the
/// interval road can say only that the line crosses, misses or (where the caller knows it runs along
/// the axis) lies off the surface — the rest it cannot say ([`LineMeet::Undecided`]).
#[derive(Clone, Debug)]
pub enum LineMeet<N: Num = Rat> {
    /// The planes are one plane — exact road only.
    CoincidentPlanes,
    /// Parallel and distinct, no line — exact road only.
    ParallelPlanes,
    /// The line lies on the cylinder: a ruling — exact road only.
    OnRuling(MeetLine<N>),
    /// The line runs along the axis, off the surface (inside or outside).
    AxisParallelMiss,
    /// The line crosses the cylinder's quadric nowhere.
    Miss,
    /// Tangent: one double root, rational — exact road only.
    Tangent(MeetLine<N>, N),
    /// Two crossings, `Lo` then `Hi` ([`Roots::point`]).
    Pair(Roots<N>),
    /// The intervals cannot say: a tangency, an axis-parallel line, a discriminant on zero.
    Undecided,
    /// A stated plane with no narrow rational description (a `Wide` name). The interval road does
    /// not answer for it.
    Wide,
    /// The exact meet is a shape that carries values — a crossing pair, a tangency, a ruling — and
    /// its values left `Rat`. A shape that carries none is answered at any width.
    Overflow,
}

/// The two crossings of a [`LineMeet::Pair`], realized when a caller wants them.
// Returned by one answer and read once; boxing the exact arm would
// allocate per meet for nothing.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug)]
pub enum Roots<N: Num = Rat> {
    /// The exact meet line and the two roots along it, in the order of the planes the meet was
    /// asked for.
    Exact(MeetLine<N>, [QuadVal<N>; 2]),
    /// The interval road's: each solved from its name when asked ([`Judge::pierce`]), the planes in
    /// the order the meet was asked for.
    Boxes { planes: [usize; 2] },
}

impl<N: Num> Roots<N> {
    /// **Crossing `root` (`Lo` or `Hi`) of the meet's line** — `root` read along `ℓ = n_p × n_q` for
    /// the planes in the order the meet was asked for — as a point: the exact pair, or the interval
    /// box of the pierce name the pair and root canonicalize to ([`QuadRoot::canonical`], the order
    /// every pierce name is solved in).
    pub fn point<W: PlaneWitness<N = N>>(
        &self,
        jd: &Judge<'_, W>,
        cyl: usize,
        def: &Cylinder<N>,
        root: QuadRoot,
    ) -> Option<PiercePoint<N>> {
        match self {
            Roots::Exact(line, s) => {
                let i = match root {
                    QuadRoot::Lo => 0,
                    QuadRoot::Hi => 1,
                    QuadRoot::Double => return None,
                };
                Some(PiercePoint::Exact(line.clone(), s[i].clone()))
            }
            Roots::Boxes { planes } => {
                let (pair, r) = QuadRoot::canonical(*planes, root);
                jd.pierce(pair, cyl, def, r)
            }
        }
    }
}

impl<W: PlaneWitness> Judge<'_, W> {
    /// **How the line `p ∩ q` meets cylinder `def`.** Both planes stated in the world: the exact meet
    /// ([`nacre_exact::quad::line_meet_exact`] on their narrow coefficients — [`LineMeet::Wide`]
    /// where they have none), which reads every shape itself and ignores `along_axis`. A shape is a
    /// sign question and is answered at any width; [`LineMeet::Overflow`] is a shape whose values
    /// `Rat` cannot carry. A plane with no world statement: the interval road, which cannot see from the
    /// planes alone that their line runs along the axis — `along_axis` is the caller stating that
    /// it does (both normals perpendicular to the axis: stated exactly, or for a plane with no world
    /// statement proved by the gate's section), and then the line is off the surface or not said;
    /// otherwise the discriminant's sign once the line is proved off the axis direction. Both roads
    /// check the statement in debug builds.
    pub fn line_meet(
        &self,
        p: usize,
        q: usize,
        def: &Cylinder<W::N>,
        along_axis: bool,
    ) -> LineMeet<W::N> {
        use nacre_exact::quad::CylinderMeet;
        if self.planes[p].world_name().is_none() || self.planes[q].world_name().is_none() {
            // A false `along_axis` would read a line crossing the cylinder as a miss: the line runs
            // along the axis exactly when `A = |ℓ × m|²` is zero, which an interval never proves
            // positive for a true statement.
            debug_assert!(
                !along_axis
                    || self
                        .meet_line_hp(p, q, def, self.standard.prec)
                        .is_none_or(|line| line.a.sign() != Some(true)),
                "a line stated along the axis is proved off it"
            );
            if along_axis {
                return if self.parallel_line_off(p, q, def) {
                    LineMeet::AxisParallelMiss
                } else {
                    LineMeet::Undecided
                };
            }
            return match self.line_crosses(p, q, def) {
                Some(true) => LineMeet::Pair(Roots::Boxes { planes: [p, q] }),
                Some(false) => LineMeet::Miss,
                None => LineMeet::Undecided,
            };
        }
        let (Some(w), Some(v)) = (self.world_rat(p), self.world_rat(q)) else {
            return LineMeet::Wide;
        };
        use nacre_exact::quad::LineShape;
        let exact = nacre_exact::quad::line_meet_exact(&w, &v, def);
        debug_assert!(
            !along_axis
                || matches!(
                    exact.as_ref().map_or_else(|s| *s, LineShape::of),
                    LineShape::OnRuling
                        | LineShape::AxisParallelMiss
                        | LineShape::ParallelPlanes
                        | LineShape::CoincidentPlanes
                ),
            "a line stated along the axis does not run along it"
        );
        let meet = match exact {
            Ok(meet) => meet,
            Err(shape) => {
                return match shape {
                    LineShape::CoincidentPlanes => LineMeet::CoincidentPlanes,
                    LineShape::ParallelPlanes => LineMeet::ParallelPlanes,
                    LineShape::AxisParallelMiss => LineMeet::AxisParallelMiss,
                    LineShape::Miss => LineMeet::Miss,
                    LineShape::OnRuling | LineShape::Tangent | LineShape::Pair => {
                        LineMeet::Overflow
                    }
                };
            }
        };
        // **The interval road reads the shape the exact road does**, checked wherever both answer:
        // a convention that differed (a line direction, a root order) would show here on the first
        // named crossing.
        #[cfg(debug_assertions)]
        {
            let hp = self.line_crosses(p, q, def);
            match &meet {
                CylinderMeet::Pair { .. } => debug_assert!(
                    hp != Some(false),
                    "the interval road misses a line the exact road crosses"
                ),
                CylinderMeet::Miss(_) => debug_assert!(
                    hp != Some(true),
                    "the interval road crosses a line the exact road misses"
                ),
                _ => {}
            }
        }
        match meet {
            CylinderMeet::CoincidentPlanes => LineMeet::CoincidentPlanes,
            CylinderMeet::ParallelPlanes => LineMeet::ParallelPlanes,
            CylinderMeet::OnRuling(line) => LineMeet::OnRuling(line),
            CylinderMeet::AxisParallelMiss(_) => LineMeet::AxisParallelMiss,
            CylinderMeet::Miss(_) => LineMeet::Miss,
            CylinderMeet::Tangent { line, s } => LineMeet::Tangent(line, s),
            CylinderMeet::Pair { line, s } => LineMeet::Pair(Roots::Exact(line, s)),
        }
    }
}

/// An interval's sign as `±1`, `None` where it straddles zero.
fn sign_i8(v: &HpBounded) -> Option<i8> {
    v.sign().map(|pos| Orient::from_positive(pos).signum())
}

fn negate(x: &HpBounded, prec: usize) -> HpBounded {
    HpBounded::of_rat(Rat::from_int(0), prec).sub(x, prec)
}

impl<N: Num> PiercePoint<N> {
    /// The exact pair, borrowed.
    pub fn exact(&self) -> Option<(&MeetLine<N>, &QuadVal<N>)> {
        match self {
            Self::Exact(line, s) => Some((line, s)),
            Self::Bounded { .. } => None,
        }
    }

    /// **The coordinate along cylinder `def`'s axis** (`m · x`) of a point with an exact meet,
    /// exactly — `m·base + s·(m·dir)`. `None` for a point with no exact meet, or on overflow.
    pub fn stated_axis(&self, def: &Cylinder<N>) -> Option<QuadVal<N>> {
        let (line, s) = self.exact()?;
        let m = def.dir();
        QuadVal::plain(nacre_exact::dot(&line.base(), &m)?)
            .checked_add(&s.scaled(&nacre_exact::dot(&line.dir(), &m)?)?)
    }

    /// The exact pair, moved out.
    pub fn into_exact(self) -> Option<(MeetLine<N>, QuadVal<N>)> {
        match self {
            Self::Exact(line, s) => Some((line, s)),
            Self::Bounded { .. } => None,
        }
    }

    /// **The side of plane `q` this point lies on, from `q`'s statement** — one `a + b√c` sign
    /// ([`nacre_exact::quad::plane_side`]) against `q`'s world coefficients, bridged from the name's
    /// facing to the outward one ([`Judge::outward_fix`]), so it answers in the outward convention
    /// `Judge::orient3d` gives a three-plane point. `None` for a named plane with no narrow
    /// rational description. Where the point or `q` has no world statement the sign is read off
    /// interval boxes — `q`'s outward plane ([`Judge::outward_hp`]) at the point's box, `None` where
    /// the box straddles `q` — and a bounded point is on its own two planes by name.
    pub fn side<W: PlaneWitness<N = N>>(&self, jd: &Judge<'_, W>, q: usize) -> Option<i8> {
        match self {
            Self::Bounded { planes, .. } if planes.contains(&q) => Some(0),
            // A plane with no world statement has no coefficients for the exact sign; the point's
            // own box is read against its interval plane instead.
            Self::Bounded { .. } => sign_i8(&self.side_value(jd, q, jd.standard.prec)?),
            Self::Exact(..) if jd.planes[q].world_name().is_none() => {
                sign_i8(&self.side_value(jd, q, jd.standard.prec)?)
            }
            Self::Exact(line, s) => {
                let co = jd.world_rat(q)?;
                let fix = jd.outward_fix(q)?;
                let side = fix * nacre_exact::quad::plane_side(&co, line, s).signum();
                // **The interval body reads the sign the exact one does**, checked wherever it
                // decides: both read `q`'s name turned by `κ · frame_sign`, so a convention that
                // differed (a facing, a sign) would show on the first named point.
                #[cfg(debug_assertions)]
                if let Some(iv) = self
                    .side_value(jd, q, jd.standard.prec)
                    .and_then(|v| sign_i8(&v))
                {
                    debug_assert_eq!(iv, side, "the interval side disagrees with the exact one");
                }
                Some(side)
            }
        }
    }

    /// `n_q · x + d_q` on `q`'s outward interval plane at `prec`.
    fn side_value<W: PlaneWitness<N = N>>(
        &self,
        jd: &Judge<'_, W>,
        q: usize,
        prec: usize,
    ) -> Option<HpBounded> {
        let at = self.point_hp_at(jd, prec)?;
        let pl = jd.outward_hp(q, prec);
        let [n @ .., d] = &pl;
        Some(nacre_exact::dot3_hp(n, &at, prec).add(d, prec))
    }

    /// **This point as an interval** at the operation's precision ([`Self::point_hp_at`]).
    pub fn point_hp<W: PlaneWitness<N = N>>(&self, jd: &Judge<'_, W>) -> Option<[HpBounded; 3]> {
        self.point_hp_at(jd, jd.standard.prec)
    }

    /// **This point as an interval at `prec`** — `base + s·dir` along its exact meet line, the root
    /// realized at `prec` ([`nacre_exact::quad_hp`]); a point with no exact meet re-solved from its
    /// definition, its box at the operation's precision kept from its solve.
    pub fn point_hp_at<W: PlaneWitness<N = N>>(
        &self,
        jd: &Judge<'_, W>,
        prec: usize,
    ) -> Option<[HpBounded; 3]> {
        match self {
            Self::Bounded { at, .. } if prec == jd.standard.prec => Some((**at).clone()),
            Self::Bounded {
                planes, root, def, ..
            } => jd.pierce_box(*planes, def, *root, prec),
            Self::Exact(line, s) => {
                let sb = nacre_exact::quad_hp(s, prec)?;
                let (b, d) = (line.base(), line.dir());
                let at = |k: usize| nacre_exact::affine_hp(&b[k], &d[k], &sb, prec);
                Some([at(0)?, at(1)?, at(2)?])
            }
        }
    }

    /// The name's two planes and its cylinder, for a point with no exact meet — what the by-name
    /// rules read.
    pub fn name_planes_and_cyl(&self) -> Option<([usize; 2], usize)> {
        match self {
            Self::Exact(..) => None,
            Self::Bounded { planes, cyl, .. } => Some((*planes, *cyl)),
        }
    }

    /// The name's two planes, for a point with no exact meet.
    pub fn name_planes(&self) -> Option<[usize; 2]> {
        self.name_planes_and_cyl().map(|(p, _)| p)
    }

    /// **Which of wall `wall`'s two rulings of `def` this point lies on** — the sign of
    /// `(x − o) · (m × n_wall)` with `n_wall` the wall's coefficients as a pierce name orders them
    /// ([`Judge::canon_hp`]). Exact for an exact point against a named wall
    /// ([`nacre_exact::quad::ruling_side_signed`]), `None` there for a wall with no narrow
    /// rational description (a `Wide` name — the exact road's population, which the interval road
    /// does not answer for, as [`Judge::pierce`] and [`Self::side`] rule); otherwise read off the
    /// interval box, `None` where it straddles the plane through the axis.
    pub fn ruling_side<W: PlaneWitness<N = N>>(
        &self,
        jd: &Judge<'_, W>,
        wall: usize,
        def: &Cylinder<N>,
    ) -> Option<i8> {
        if let Some((line, s)) = self.exact()
            && jd.planes[wall].world_name().is_some()
        {
            let side = nacre_exact::quad::ruling_side_signed(&jd.world_rat(wall)?, def, (line, s))?;
            // The interval body reads the same name ([`Judge::canon_hp`]) — checked wherever it
            // decides, as [`Self::side`] checks its own.
            #[cfg(debug_assertions)]
            if let Some(iv) = self
                .ruling_value(jd, wall, def, jd.standard.prec)
                .and_then(|v| sign_i8(&v))
            {
                debug_assert_eq!(iv, side, "the interval ruling disagrees with the exact one");
            }
            return Some(side);
        }
        sign_i8(&self.ruling_value(jd, wall, def, jd.standard.prec)?)
    }

    /// `(x − o) · (m × n_wall)` at `prec` ([`Judge::ruling_value`]).
    fn ruling_value<W: PlaneWitness<N = N>>(
        &self,
        jd: &Judge<'_, W>,
        wall: usize,
        def: &Cylinder<N>,
        prec: usize,
    ) -> Option<HpBounded> {
        Some(jd.ruling_value(wall, def, &self.point_hp_at(jd, prec)?, prec))
    }
}

#[cfg(test)]
#[path = "tests/cylinder.rs"]
mod tests;
