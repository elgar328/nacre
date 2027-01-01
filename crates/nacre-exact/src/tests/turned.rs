//! **One question, two kinds of number.** Every kernel over [`Num`] is asked of an arrangement
//! written in rationals and of the same arrangement turned, whose numbers hold the angle's cosine.
//!
//! The two share the kernel's body, so a mistake in the body is not seen here: the tests over
//! `Rat` hold that. What is held here is the **kind of number** — what [`Num`] and [`Whole`] say of
//! a [`NumDef`], and that no kernel leaves the number it was given.

use super::*;
use crate::cylinder::*;
use crate::meet::three_planes;
use crate::quad::*;
use crate::{Angle, Cylinder};
use std::cell::{Cell, RefCell};
use std::collections::{BTreeMap, BTreeSet};

type V<N> = [N; 3];

pub(crate) fn r(n: i128, d: i128) -> Rat {
    Rat::new(n, d).expect("a nonzero denominator")
}

pub(crate) fn n(x: i128) -> NumDef {
    Num::int(x)
}

pub(crate) fn leaves<const K: usize>(v: [Rat; K]) -> [NumDef; K] {
    v.map(NumDef::from)
}

pub(crate) fn same_point(a: &V<NumDef>, b: &V<NumDef>) -> bool {
    a.iter().zip(b).all(|(a, b)| Num::same(a, b))
}

// ---------------------------------------------------------------- what was asked, and the answers

thread_local! {
    /// How often each door was asked over [`NumDef`], inside [`listening`].
    static ASKED: RefCell<Option<BTreeMap<String, usize>>> = const { RefCell::new(None) };
}

pub(crate) fn asked(door: impl Into<String>) {
    ASKED.with_borrow_mut(|a| {
        if let Some(a) = a {
            *a.entry(door.into()).or_default() += 1;
        }
    });
}

/// Runs `f` and gives back the doors it asked.
pub(crate) fn listening(f: impl FnOnce()) -> BTreeMap<String, usize> {
    ASKED.set(Some(BTreeMap::new()));
    f();
    ASKED.take().expect("listening")
}

/// Calls a door by its name, so what is counted is the call and not the text.
macro_rules! ask {
    ($f:ident ( $($a:tt)* )) => {{
        $crate::scalar::turned::asked(stringify!($f));
        $f($($a)*)
    }};
    ($t:ident :: $f:ident ( $($a:tt)* )) => {{
        $crate::scalar::turned::asked(concat!(stringify!($t), "::", stringify!($f)));
        $t::$f($($a)*)
    }};
}

/// Asks a door and keeps its answer under the question's own text.
macro_rules! say {
    ($to:ident . $kind:ident : $($call:tt)*) => {
        $to.$kind(stringify!($($call)*), ask!($($call)*))
    };
}

pub(crate) use {ask, say};

/// An answer, kept so that a turn can be read into it.
#[derive(Clone, Debug)]
enum Said {
    /// A sign, a shape, a count: a turn leaves it.
    Word(String),
    /// A number a turn leaves.
    Value(NumDef),
    /// A point: a turn carries it.
    Point(V<NumDef>),
    /// A direction: a turn carries it, whatever it turns about.
    Dir(V<NumDef>),
}

impl Said {
    fn numbers(&self) -> &[NumDef] {
        match self {
            Said::Word(_) => &[],
            Said::Value(x) => core::slice::from_ref(x),
            Said::Point(x) | Said::Dir(x) => x,
        }
    }
}

#[derive(Default)]
pub(crate) struct Answers(Vec<(&'static str, Said)>);

impl Answers {
    pub(crate) fn word(&mut self, tag: &'static str, x: impl core::fmt::Debug) {
        self.0.push((tag, Said::Word(format!("{x:?}"))));
    }
    pub(crate) fn value<N: Num>(&mut self, tag: &'static str, x: Option<N>) {
        match x {
            Some(x) => self.0.push((tag, Said::Value(x.stated()))),
            None => self.word(tag, "none"),
        }
    }
    pub(crate) fn point<N: Num>(&mut self, tag: &'static str, x: Option<V<N>>) {
        match x {
            Some(x) => self.0.push((tag, Said::Point(x.map(|x| x.stated())))),
            None => self.word(tag, "none"),
        }
    }
    pub(crate) fn dir<N: Num>(&mut self, tag: &'static str, x: Option<V<N>>) {
        match x {
            Some(x) => self.0.push((tag, Said::Dir(x.map(|x| x.stated())))),
            None => self.word(tag, "none"),
        }
    }

    /// These answers, asked of an arrangement, against `got`, asked of its turned image.
    pub(crate) fn hold_under(&self, turn: &Turn, got: &Answers, scene: &str) {
        assert_eq!(self.0.len(), got.0.len(), "{scene}: the questions differ");
        for ((tag, want), (tag_got, got)) in self.0.iter().zip(&got.0) {
            assert_eq!(tag, tag_got, "{scene}");
            let same = match (want, got) {
                (Said::Word(w), Said::Word(g)) => w == g,
                (Said::Value(w), Said::Value(g)) => Num::same(w, g),
                (Said::Point(w), Said::Point(g)) => same_point(&turn.point(w), g),
                (Said::Dir(w), Said::Dir(g)) => same_point(&turn.dir(w), g),
                _ => false,
            };
            assert!(
                same,
                "{scene}: {tag}\n  as it was {want:?}\n  turned {got:?}"
            );
        }
    }

    /// These answers, asked of the exact arrangement, against two near it in rationals, one to
    /// either side: where the two answer in kind, the exact answer is of that kind; where they
    /// agree on a word, it is theirs; and a number is no further off than they are apart, a
    /// thousand times over. Gives the number of words held.
    pub(crate) fn hold_near(&self, near: [&Answers; 2], scene: &str) -> usize {
        let [a, b] = near;
        if a.0.len() != b.0.len() {
            return 0;
        }
        assert_eq!(self.0.len(), a.0.len(), "{scene}: the questions differ");
        let mut held = 0;
        let kind = core::mem::discriminant::<Said>;
        for (((tag, e), (_, a)), (_, b)) in self.0.iter().zip(&a.0).zip(&b.0) {
            if kind(a) != kind(b) {
                continue;
            }
            assert_eq!(kind(e), kind(a), "{scene}: {tag}: {e:?}");
            if let (Said::Word(e), Said::Word(a), Said::Word(b)) = (e, a, b) {
                if a == b {
                    assert_eq!(e, a, "{scene}: {tag}");
                    held += 1;
                }
                continue;
            }
            for ((e, a), b) in e.numbers().iter().zip(a.numbers()).zip(b.numbers()) {
                let size = |x: &NumDef| x.hp(100).and_then(|x| x.abs_upper_f64()).expect("read");
                let apart = size(&a.sub(b)) + 1e-12 * (1.0 + size(a));
                let off = size(&e.sub(a));
                assert!(
                    off <= 1e3 * apart,
                    "{scene}: {tag}: off by {off:e} of {apart:e}"
                );
            }
        }
        held
    }

    /// How many answers name a boundary: a sign of zero, a meeting, a tangency.
    pub(crate) fn ties(&self) -> usize {
        let tie = |w: &str| {
            ["Zero", "Equal", "Tangent", "Touch"]
                .iter()
                .any(|t| w.contains(t))
        };
        (self.0.iter())
            .filter(|(_, s)| matches!(s, Said::Word(w) if tie(w)))
            .count()
    }
    pub(crate) fn len(&self) -> usize {
        self.0.len()
    }
}

// ---------------------------------------------------------------- turns

pub(crate) type Matrix = [[NumDef; 3]; 3];

pub(crate) fn about(axis: usize, (c, s): &(NumDef, NumDef)) -> Matrix {
    let (i, j) = ((axis + 1) % 3, (axis + 2) % 3);
    let mut m = [0, 1, 2].map(|k| [0, 1, 2].map(|l| n((k == l) as i128)));
    (m[i][i], m[j][j]) = (c.clone(), c.clone());
    (m[i][j], m[j][i]) = (s.neg(), s.clone());
    m
}

/// `cos` and `sin` of `num/den` degrees.
pub(crate) fn degrees(num: i128, den: i128) -> (NumDef, NumDef) {
    NumDef::cos_sin(Angle::from_deg(r(num, den)).expect("an angle"))
        .expect("an angle the door takes")
}

/// The turn by the sum of two angles, written with their four numbers.
pub(crate) fn sum((c, s): (NumDef, NumDef), (d, t): (NumDef, NumDef)) -> (NumDef, NumDef) {
    (c.mul(&d).sub(&s.mul(&t)), s.mul(&d).add(&c.mul(&t)))
}

/// 30°, spelled three ways.
pub(crate) fn thirty() -> [(NumDef, NumDef); 3] {
    let half = NumDef::from(r(1, 2));
    [
        degrees(30, 1),
        (n(3).sqrt().expect("not negative").mul(&half), half),
        sum(degrees(123, 10), degrees(177, 10)),
    ]
}

/// A turn about a point, written one or several ways: each vector it carries takes the next one.
pub(crate) struct Turn {
    ways: Vec<Matrix>,
    next: Cell<usize>,
    about: V<NumDef>,
}

impl Turn {
    pub(crate) fn new(ways: Vec<Matrix>, about: V<NumDef>) -> Self {
        Turn {
            ways,
            next: Cell::new(0),
            about,
        }
    }
    pub(crate) fn dir(&self, v: &V<NumDef>) -> V<NumDef> {
        let k = self.next.get();
        self.next.set((k + 1) % self.ways.len());
        [0, 1, 2].map(|i| dot(&self.ways[k][i], v).expect("any width"))
    }
    pub(crate) fn point(&self, p: &V<NumDef>) -> V<NumDef> {
        let arm = self.dir(&vec_sub(p, &self.about).expect("any width"));
        vec_add(&self.about, &arm).expect("any width")
    }
    pub(crate) fn plane(&self, p: &[NumDef; 4]) -> [NumDef; 4] {
        let v = normal(p);
        let moved = self.dir(v);
        let at = |v: &V<NumDef>| dot(v, &self.about).expect("any width");
        let d = p[3].add(&at(v)).sub(&at(&moved));
        let [a, b, c] = moved;
        [a, b, c, d]
    }
    pub(crate) fn cylinder(&self, c: &Cylinder<NumDef>) -> Cylinder<NumDef> {
        ask!(Cylinder::stated_in(
            self.point(&c.origin()),
            self.dir(&c.dir()),
            self.dir(&c.ref_dir()),
            c.r2().clone(),
        ))
        .expect("a turn of a cylinder")
    }
    /// A cylinder this turn's axis is the axis of: the same surface, its seam alone turned.
    pub(crate) fn seam_of(&self, c: &Cylinder<NumDef>) -> Cylinder<NumDef> {
        let seam = self.dir(&c.ref_dir());
        Cylinder::stated_in(c.origin(), c.dir(), seam, c.r2().clone()).expect("the same surface")
    }
}

// ---------------------------------------------------------------- arrangements

/// Two cylinders, three planes, three points.
#[derive(Clone)]
pub(crate) struct Scene<N: Num> {
    pub(crate) cylinders: [Cylinder<N>; 2],
    pub(crate) planes: [[N; 4]; 3],
    pub(crate) points: [V<N>; 3],
}

impl Scene<Rat> {
    pub(crate) fn stated(&self) -> Scene<NumDef> {
        Scene {
            cylinders: self.cylinders.each_ref().map(stated),
            planes: self.planes.map(leaves),
            points: self.points.map(leaves),
        }
    }
}

pub(crate) fn stated(c: &Cylinder<Rat>) -> Cylinder<NumDef> {
    let (o, m, e) = (c.origin(), c.dir(), c.ref_dir());
    Cylinder::stated_in(leaves(o), leaves(m), leaves(e), NumDef::rat(c.r2().clone()))
        .expect("the same statement")
}

impl Scene<NumDef> {
    /// Everything carried by the turn.
    fn turned(&self, t: &Turn) -> Self {
        Scene {
            cylinders: self.cylinders.each_ref().map(|c| t.cylinder(c)),
            planes: self.planes.each_ref().map(|p| t.plane(p)),
            points: self.points.each_ref().map(|p| t.point(p)),
        }
    }
    /// The turn is about the first cylinder's axis: that cylinder stays, its seam alone moves.
    fn turned_about_the_first(&self, t: &Turn) -> Self {
        let mut out = self.turned(t);
        out.cylinders[0] = t.seam_of(&self.cylinders[0]);
        out
    }
}

pub(crate) fn cylinder(o: V<Rat>, m: [i128; 3], e: [i128; 3], r2: i128) -> Option<Cylinder<Rat>> {
    let int = |v: [i128; 3]| v.map(Rat::from_int);
    Cylinder::new(o, int(m), int(e), BigRat::from_rat(Rat::from_int(r2)))
}

/// `±10^-k` and zero, as far from a tie as an arrangement is put.
pub(crate) fn beside(ks: &[u32]) -> Vec<Rat> {
    let near = |&k: &u32| [r(1, 10i128.pow(k)), r(-1, 10i128.pow(k))];
    [r(0, 1)]
        .into_iter()
        .chain(ks.iter().flat_map(near))
        .collect()
}

/// The first cylinder of every built arrangement: radius 5 about the vertical through `(1, 2, 0)`.
pub(crate) fn upright() -> Cylinder<Rat> {
    cylinder([1, 2, 0].map(Rat::from_int), [0, 0, 1], [1, 0, 0], 25).expect("a cylinder")
}

/// Second cylinders at a tie with [`upright`], moved off it by `e` along `x`.
pub(crate) fn second_cylinders(e: Rat) -> Vec<(&'static str, Cylinder<Rat>)> {
    [
        ("skew, touching outside", [8, 2, 0], [0, 1, 1], 4),
        ("skew, through, touching inside", [4, 2, 0], [0, 3, 4], 4),
        ("equal radii crossing", [1, 2, 3], [0, 1, 0], 25),
        ("equal radii, oblique", [1, 2, 3], [0, 3, 4], 25),
        ("parallel, touching outside", [8, 2, 1], [0, 0, 2], 4),
        ("parallel, touching inside", [4, 2, 1], [0, 0, -1], 4),
        ("one surface", [1, 2, 9], [0, 0, 3], 25),
        ("square, touching outside", [8, 2, 0], [0, 1, 0], 4),
        ("square, touching inside", [3, 2, 0], [0, 1, 0], 9),
        ("square, through", [3, 2, 0], [0, 1, 0], 4),
    ]
    .into_iter()
    .map(|(name, [x, y, z], m, r2)| {
        let x = Rat::from_int(x).checked_add(e).expect("narrow");
        let o = [x, Rat::from_int(y), Rat::from_int(z)];
        (name, cylinder(o, m, [1, 0, 0], r2).expect("a cylinder"))
    })
    .collect()
}

/// Arrangements at a tie and `e` off it.
fn built(e: Rat) -> Vec<(String, Scene<Rat>)> {
    let off = |v: [i128; 4], sign: i128| {
        let mut p = v.map(Rat::from_int);
        let e = Rat::checked_mul(e, Rat::from_int(sign)).expect("narrow");
        p[3] = p[3].checked_add(e).expect("narrow");
        p
    };
    let points = [[4, 6, 3], [1, 2, 7], [-2, 6, 0]].map(|p| p.map(Rat::from_int));
    let at = |name: &str, second: Cylinder<Rat>, planes: [[Rat; 4]; 3]| {
        let cylinders = [upright(), second];
        let name = format!("{name}, off by {:.0e}", e.to_f64());
        (
            name,
            Scene {
                cylinders,
                planes,
                points,
            },
        )
    };
    // A wall against the first cylinder, a wall through its axis, an oblique cut.
    let walls = [
        off([1, 0, 0, -6], -1),
        off([0, 1, 0, -2], 0),
        off([1, 1, 2, -8], 0),
    ];
    let mut out: Vec<_> = (second_cylinders(e).into_iter())
        .map(|(name, b)| at(name, b, walls))
        .collect();
    let b = second_cylinders(r(0, 1)).remove(0).1;
    let planes = [
        (
            "one plane",
            [
                off([1, 2, 2, -5], 0),
                off([3, 6, 6, -15], 1),
                off([-1, -2, -2, 9], 0),
            ],
        ),
        (
            "a ruling",
            [
                off([1, 0, 0, -4], 0),
                off([0, 1, 0, -6], 1),
                off([3, 4, 0, -36], 0),
            ],
        ),
        (
            "a touching line",
            [
                off([3, 4, 1, -39], 0),
                off([3, 4, -2, -30], 1),
                off([3, 4, 0, -36], 0),
            ],
        ),
    ];
    out.extend(planes.map(|(name, p)| at(name, b.clone(), p)));
    out
}

/// A deterministic run of small integers.
pub(crate) struct Draw(pub(crate) u64);

impl Draw {
    /// One of `-m ..= m`.
    pub(crate) fn int(&mut self, m: i128) -> i128 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % (2 * m as u64 + 1)) as i128 - m
    }
    pub(crate) fn vector(&mut self, m: i128) -> [i128; 3] {
        loop {
            let v = [self.int(m), self.int(m), self.int(m)];
            if v != [0; 3] {
                return v;
            }
        }
    }
    pub(crate) fn cylinder(&mut self, dir: Option<[i128; 3]>, m: i128) -> Cylinder<Rat> {
        loop {
            let dir = dir.unwrap_or_else(|| self.vector(m));
            let (o, e) = (self.vector(3), self.vector(2));
            if let Some(c) = cylinder(o.map(Rat::from_int), dir, e, 1 + self.int(12).abs()) {
                return c;
            }
        }
    }
    /// Numbers with room between them, so that no two parts of it meet by chance: no plane holds a
    /// whole point.
    fn scattered(&mut self) -> Scene<Rat> {
        let cylinders = [self.cylinder(None, 7), self.cylinder(None, 7)];
        let o = cylinders[0].origin();
        let planes = [(); 3].map(|()| {
            let [a, b, c] = self.vector(17);
            let d = r(self.int(30) * 7 + 1, 7);
            let [a, b, c] = [a, b, c].map(Rat::from_int);
            [a, b, c, d]
        });
        let points = [
            self.vector(5).map(Rat::from_int),
            self.vector(5).map(Rat::from_int),
            o,
        ];
        Scene {
            cylinders,
            planes,
            points,
        }
    }
    /// Small numbers, so ties happen; the axes are parallel, and a plane runs along one, about
    /// half the time.
    fn scene(&mut self) -> Scene<Rat> {
        let dir = [self.vector(2), [0, 0, 1]][(self.int(1) == 0) as usize];
        let second = (self.int(1) == 0).then_some(dir);
        let cylinders = [self.cylinder(Some(dir), 2), self.cylinder(second, 2)];
        let mut planes = [(); 3].map(|()| {
            let [a, b, c] = self.vector(2);
            [a, b, c, self.int(4)]
        });
        match self.int(3) {
            0 => planes[2] = core::array::from_fn(|k| planes[0][k] + planes[1][k]),
            1 if dir[0] != 0 || dir[1] != 0 => planes[1] = [dir[1], -dir[0], 0, self.int(3)],
            _ => {}
        }
        if planes[2][..3] == [0; 3] {
            planes[2] = [1, 0, 0, 0];
        }
        let o = cylinders[0].origin();
        Scene {
            cylinders,
            planes: planes.map(|p| p.map(Rat::from_int)),
            points: [
                self.vector(3).map(Rat::from_int),
                self.vector(3).map(Rat::from_int),
                o,
            ],
        }
    }
}

// ---------------------------------------------------------------- the questions

fn read<N: Num>(s: &Scene<N>) -> Answers {
    let mut to = Answers::default();
    numbers(s, &mut to);
    vectors(s, &mut to);
    one_cylinder(s, &mut to);
    two_cylinders(s, &mut to);
    lines(s, &mut to);
    to
}

/// Numbers a turn leaves: products of directions, a length twice over.
fn numbers<N: Num>(s: &Scene<N>, to: &mut Answers) {
    let [p, q, w] = s.planes.each_ref().map(normal);
    let by = |x: &V<N>, y: &V<N>| ask!(dot(x, y)).expect("narrow");
    let (a, b, c) = (by(p, q), by(q, w), by(p, p));
    // The same radicand again, by another road: `|p|² = |p + q|² − 2p·q − |q|²`.
    let pq = ask!(vec_add(&p, &q)).expect("narrow");
    let c_again = (by(&pq, &pq).checked_sub(&a).expect("narrow"))
        .checked_sub(&by(&pq, q))
        .expect("narrow");
    let x = ask!(QuadVal::new(a.clone(), b.clone(), c.clone())).expect("a square is not negative");
    let y = ask!(QuadVal::new(b.clone(), a.clone(), c_again)).expect("a square is not negative");
    let other = QuadVal::new(a.clone(), N::int(1), by(q, q)).expect("a square is not negative");
    let plain = ask!(QuadVal::plain(b.clone()));
    let parts = [
        ask!(QuadVal::a(&x)),
        ask!(QuadVal::b(&x)),
        ask!(QuadVal::c(&x)),
    ];
    for part in parts {
        to.value("a part of a + b√c", Some(part));
    }
    say!(to.word: QuadVal::sign(&x));
    for y in [&y, &plain] {
        let whole = |v: Option<QuadVal<N>>| v.map(|v| NumDef::from(&v));
        to.value("x + y", whole(ask!(QuadVal::checked_add(&x, y))));
        to.value("x - y", whole(ask!(QuadVal::checked_sub(&x, y))));
        to.value("x * y", whole(ask!(QuadVal::checked_mul(&x, y))));
        to.value("-y", whole(ask!(QuadVal::checked_neg(y))));
        to.value("a * y", whole(ask!(QuadVal::scaled(y, &a))));
    }
    for y in [&y, &plain, &other, &x] {
        say!(to.word: QuadVal::cmp_value(&x, y));
    }
    let (u, v) = (c, by(q, q));
    say!(to.word: biquad_sign(a.clone(), b.clone(), N::int(-1), N::int(1), u.clone(), v.clone()));
    say!(to.word: biquad_sign(N::int(0), N::int(1), N::int(-1), N::int(0), u.clone(), v.clone()));
    // `3u` against `√(u²) + √(4u²)`, then `|p + q|²` against `|p| + |q|`.
    let times = |x: &N, y: &N| x.checked_mul(y).expect("narrow");
    let (uu, three) = (times(&u, &u), times(&u, &N::int(3)));
    say!(to.word: exceeds_root_sum(three, uu.clone(), times(&uu, &N::int(4))));
    say!(to.word: exceeds_root_sum(by(&pq, &pq), u.clone(), v.clone()));
}

fn vectors<N: Num>(s: &Scene<N>, to: &mut Answers) {
    let [p, q, w] = s.planes.each_ref().map(normal);
    let m = s.cylinders[0].dir();
    let k = ask!(dot(&p, &m)).expect("narrow");
    say!(to.value: dot(&p, &q));
    say!(to.word: dot_sign(&p, &m));
    say!(to.word: parallel(&p, &q));
    say!(to.word: turn_sign(&p, &q, &w));
    say!(to.word: turn_sign(&p, &q, &m));
    say!(to.dir: cross3(&p, &m));
    say!(to.dir: vec_scale(&q, &k));
    say!(to.dir: vec_neg(&w));
    say!(to.dir: vec_sub(&s.points[0], &s.points[1]));
    say!(to.point: vec_add(&s.points[0], &q));
    // Lengths along two directions are a turn's to keep, so they are a plane's two coordinates here.
    let [x, y, z] = s.points.each_ref().map(|x| {
        let arm = vec_sub(x, &s.points[0]).expect("narrow");
        [p, &m].map(|v| dot(&arm, v).expect("narrow"))
    });
    say!(to.word: orient2d(&x, &y, &z));
    for y in &s.points {
        say!(to.word: same_all(&s.points[0], y));
    }
    for x in &s.points {
        let c = ask!(plane_through(&q, x)).expect("narrow");
        to.word(
            "the plane through a point",
            (point_side(&c, x), parallel(normal(&c), q)),
        );
        let c = ask!(plane_coeffs_at(&q, x)).expect("narrow");
        to.dir("the normal through a point", Some(normal(&c).clone()));
        for y in &s.points {
            say!(to.word: point_side(&c, y));
        }
        for p in &s.planes {
            say!(to.word: point_side(p, x));
        }
    }
}

/// `x ↦ −x`, which no turn commutes with: what is mirrored is held to what it was.
fn across<N: Num>([x, y, z]: &V<N>) -> V<N> {
    [x.negated().expect("narrow"), y.clone(), z.clone()]
}

fn one_cylinder<N: Num>(s: &Scene<N>, to: &mut Answers) {
    let [a, _] = &s.cylinders;
    let at = three_planes_of(s, to);
    to.point("an origin", Some(ask!(Cylinder::origin(a))));
    to.dir("a ref_dir", Some(ask!(Cylinder::ref_dir(a))));
    for c in &s.cylinders {
        let (o, m) = (ask!(Cylinder::origin(c)), ask!(Cylinder::dir(c)));
        let r2 = ask!(Cylinder::r2(c));
        // Each answers where the number holds the answer, which is not at every turn.
        if let Some(c) = ask!(Cylinder::rational(c)) {
            assert!(
                same_all(&c.origin().map(N::of_rat), &o) && same_all(&c.dir().map(N::of_rat), &m)
            );
        }
        if let Some((u, v)) = ask!(cyl_unit_frame(&m, &c.ref_dir())) {
            let by = |x: &V<N>, y: &V<N>| dot(x, y).expect("narrow");
            assert!(
                [&u, &v]
                    .iter()
                    .all(|x| by(x, x).same(&N::int(1)) && by(x, &m).is_nought())
            );
            assert!(by(&u, &v).is_nought() && turn_sign(&u, &v, &m) == Orient::Positive);
        }
        let image = ask!(Cylinder::mirrored_x(c));
        assert!(image.mirrored_x().same_numbers(c) && image.origin()[1].same(&o[1]));
        for x in &s.points {
            say!(to.word: cylinder_radial_side(x, &o, &m, r2));
            let there = [image.origin(), image.dir()];
            let there = cylinder_radial_side(&across(x), &there[0], &there[1], r2);
            assert_eq!(there, cylinder_radial_side(x, &o, &m, r2));
            let arm = vec_sub(x, &o).expect("narrow");
            say!(to.dir: off_axis(&arm, &m));
            say!(to.dir: off_axis_scaled(&arm, &m));
            for p in &s.planes {
                say!(to.word: point_plane_clearance(p, x, r2));
            }
        }
        for (x, y) in [(0, 1), (1, 2)] {
            let [x, y] = [x, y].map(|k| &s.points[k]);
            let along = off_axis_scaled(&vec_sub(x, y).expect("narrow"), &m).expect("narrow");
            if !along.iter().all(N::is_nought) {
                let end = vec_add(x, &along).expect("narrow");
                say!(to.word: segment_meets_cylinder(x, &end, &o, &m, r2));
                let meet = ask!(line_cylinder(x, &along, (&o, &m, r2)));
                to.word("a line's meet", meet.as_ref().map(LineShape::of));
            }
        }
        for p in &s.planes {
            say!(to.value: axis_param_of_plane(p, &o, &m));
            say!(to.point: axis_plane_meet(p, &o, &m));
        }
        let Some(at) = &at else { continue };
        for t in [0, 2] {
            say!(to.word: point_axis_side(at, &o, &m, N::int(t)));
        }
        for p in &s.planes {
            if dot_sign(normal(p), &m) != Orient::Zero {
                continue;
            }
            say!(to.word: cylinder_strip_side(p, at, &o, &m, r2));
            say!(to.word: cylinder_strip_side_margin(p, at, r2, &o, &m, r2));
            let foot = foot_on::<N>(p, &o);
            for hi in [None, Some((&foot, r2))] {
                let ends = ["one end", "two ends"][hi.is_some() as usize];
                asked(format!("cylinder_strip_side_extent, {ends}"));
                let reach = StripReach { lo: (at, r2), hi };
                say!(to.word: cylinder_strip_side_extent(p, &reach, &o, &m, r2));
            }
        }
    }
}

/// The point of the plane nearest `o`.
fn foot_on<N: Num>(p: &[N; 4], o: &V<N>) -> N::Point {
    let v = normal(p);
    let (at, across) = (dot(v, o).expect("narrow"), dot(v, v).expect("narrow"));
    let k = at
        .checked_add(&p[3])
        .expect("narrow")
        .negated()
        .expect("narrow");
    let foot: [N; 3] = core::array::from_fn(|i| {
        let o = o[i].checked_mul(&across).expect("narrow");
        o.checked_add(&k.checked_mul(&v[i]).expect("narrow"))
            .expect("narrow")
    });
    let (num, d) = N::lift(&foot);
    let (dn, dd) = across.ratio();
    N::point(num.map(|x| x * &dd), d * dn)
}

fn three_planes_of<N: Num>(s: &Scene<N>, to: &mut Answers) -> Option<N::Point> {
    let [p, q, w] = &s.planes;
    let at = ask!(three_planes([p, q, w]));
    to.point(
        "three planes' point",
        at.as_ref().map(|at| N::point_nums(at).expect("narrow")),
    );
    let at = at?;
    for p in &s.planes {
        say!(to.word: point_on_plane_exact(p, &at));
    }
    let elsewhere = plane_coeffs_at(normal(p), &s.points[0]).expect("narrow");
    say!(to.word: point_on_plane_exact(&elsewhere, &at));
    Some(at)
}

fn two_cylinders<N: Num>(s: &Scene<N>, to: &mut Answers) {
    let [a, b] = &s.cylinders;
    for (a, b) in [(a, b), (b, a), (a, a)] {
        let (oa, ma, ra) = (&a.origin(), &a.dir(), a.r2());
        let (ob, mb, rb) = (&b.origin(), &b.dir(), b.r2());
        say!(to.word: Cylinder::same_surface(a, b));
        say!(to.word: Cylinder::same_numbers(a, b));
        say!(to.word: cylinders_clear(oa, ma, ra, ob, mb, rb));
        if parallel(ma, mb) {
            say!(to.word: cylinders_nested(oa, ma, ra, ob, rb));
        }
    }
}

/// The lines two planes share, and where they cross the cylinders.
fn lines<N: Num>(s: &Scene<N>, to: &mut Answers) {
    let c = &s.cylinders[0];
    let (o, m, e, r2) = (c.origin(), c.dir(), c.ref_dir(), c.r2());
    let mut found: Vec<(MeetLine<N>, QuadVal<N>)> = vec![];
    for (i, j) in [(0, 1), (1, 2), (2, 0)] {
        let (p, q) = (&s.planes[i], &s.planes[j]);
        say!(to.word: line_meet_shape(p, q, c));
        say!(to.word: section_meet(p, q, c));
        asked("section_height_order, at no generator");
        say!(to.word: section_height_order(p, q, c, None, Toward::At));
        let meet = ask!(plane_plane_cylinder(p, q, &o, &m, r2)).expect("narrow");
        to.word("a pair of planes' meet", LineShape::of(&meet));
        let exact = ask!(line_meet_exact(p, q, c)).expect("narrow");
        to.word("the meet or its shape", LineShape::of(&exact));
        let near = |p: &[N; 4]| p.each_ref().map(|x| x.near(200));
        let hp = ask!(plane_plane_cylinder_hp(&near(p), &near(q), &o, &m, r2, 200));
        if let (Some(hp), CylinderMeet::Pair { .. }) = (&hp, &meet) {
            assert_ne!(
                hp.disc(200).sign(),
                Some(false),
                "two roots and no discriminant for them"
            );
        }
        for root in [QuadRoot::Lo, QuadRoot::Hi, QuadRoot::Double] {
            let at = ask!(QuadRoot::crossing(root, &meet));
            to.word("a root there", at.is_some());
            if let Some((l, s)) = at {
                asked(format!("QuadRoot::crossing, {root:?}"));
                to.point("a crossing", Some(ask!(MeetLine::stated_at(&l, &s))));
                to.dir("a line's direction", Some(ask!(MeetLine::dir(&l))));
                let on = [
                    ask!(MeetLine::base(&l)),
                    ask!(MeetLine::point_at(&l, N::int(2))).expect("narrow"),
                ];
                let image = ask!(MeetLine::mapped(&l, across));
                let there = image.point_at(N::int(2)).expect("narrow");
                assert!(same_all(&there, &across(&on[1])), "a line's image");
                for (on, p) in on.iter().flat_map(|on| [(on, p), (on, q)]) {
                    assert_eq!(point_side(p, on), Orient::Zero, "a line is on its planes");
                }
            }
        }
        let ranked = ask!(seam_ranked(meet, &o, &m, &e)).unwrap_or_default();
        to.word("crossings in seam order", ranked.len());
        found.extend(ranked);
    }
    let node = three_planes(s.planes.each_ref());
    for (l, t) in &found {
        let at = (l, t);
        let here = l.stated_at(t);
        let off = |x: f64, y: &NumDef| (x - Num::to_f64(y)).abs() / (1.0 + x.abs());
        assert!(off(ask!(QuadVal::to_f64_approx(t)), &NumDef::from(t)) < 1e-9);
        let near = ask!(branch_point_approx(l, t));
        assert!((0..3).all(|k| off(near[k], &here[k]) < 1e-9));
        for c in &s.cylinders {
            say!(to.word: radial_side_signed(c, at));
        }
        for p in &s.planes {
            let v = normal(p);
            let side = ask!(plane_side(p, l, t));
            to.word("a crossing's side of a plane", side);
            say!(to.word: ruling_side_signed(p, c, at));
            say!(to.word: axial_side(&v, &o, &m, at));
            say!(to.word: ccw_tangent_side(&v, &l.dir(), &o, &m, at));
            for c in &s.cylinders {
                let (o, m) = (c.origin(), c.dir());
                if side == Orient::Zero && dot_sign(v, &m) == Orient::Zero {
                    say!(to.word: cylinder_strip_side_branch(p, l, t, &o, &m, c.r2()));
                }
            }
            if let Some(k) = axis_param_of_plane(p, &o, &m) {
                say!(to.word: point_axis_side_branch(l, t, &o, &m, k));
            }
        }
        for (i, j) in [(0, 1), (1, 2)] {
            for toward in [Toward::Before, Toward::At, Toward::After] {
                asked(format!("section_height_order, {toward:?}"));
                let (p, q) = (&s.planes[i], &s.planes[j]);
                say!(to.word: section_height_order(p, q, c, Some(at), toward));
            }
        }
        // A coordinate is not a turn's to keep: the point the two are read off is the witness.
        for (l2, t2) in &found {
            let there = l2.stated_at(t2);
            for k in 0..3 {
                let order = ask!(cmp_coord_branch(at, (l2, t2), k));
                assert_eq!(order, Orient::from(here[k].cmp_value(&there[k])));
            }
            say!(to.word: circular_order_about_seam(&o, &m, &e, at, (l2, t2)));
        }
        if let Some(node) = &node {
            let there = N::point_nums(node).expect("narrow");
            for k in 0..3 {
                let order = ask!(cmp_coord_meet_branch(node, l, t, k));
                assert_eq!(order, Orient::from(there[k].stated().cmp_value(&here[k])));
            }
        }
    }
}

// ---------------------------------------------------------------- the tests

/// Rationals and the same rationals as statements answer alike: what the turned answers below are
/// held against is the rational arrangement's.
#[test]
fn a_statement_with_no_angle_answers_as_the_rational() {
    let still = Turn::new(vec![about(2, &(n(1), n(0)))], [n(0), n(0), n(0)]);
    let mut draw = Draw(0x9e37_79b9_7f4a_7c15);
    let drawn = (0..60).map(|k| (format!("drawn {k}"), draw.scene()));
    let built = beside(&[3]).into_iter().flat_map(built);
    let (mut answers, mut ties) = (0, 0);
    for (name, s) in drawn.chain(built) {
        let want = read(&s);
        want.hold_under(&still, &read(&s.stated()), &name);
        (answers, ties) = (answers + want.len(), ties + want.ties());
    }
    assert!(
        ties > 1000 && answers > 10 * ties / 2,
        "{ties} ties of {answers}"
    );
}

/// **Everything but one cylinder turned about that cylinder's axis.** The cylinder is the same
/// surface, so every answer stays, ties included — while the kernel compares numbers that hold the
/// angle with numbers that do not.
fn about_one_axis(ways: &[(NumDef, NumDef)], nudges: &[u32]) {
    let turn = Turn::new(
        ways.iter().map(|w| about(2, w)).collect(),
        leaves(upright().origin()),
    );
    for (name, s) in beside(nudges).into_iter().flat_map(built) {
        let s = s.stated();
        read(&s).hold_under(&turn, &read(&s.turned_about_the_first(&turn)), &name);
    }
}

#[test]
fn about_one_axis_by_30_degrees() {
    about_one_axis(&[degrees(30, 1)], &[6, 12, 20, 30]);
}

/// One arrangement written with 30° spelled three ways at once: whether two numbers are one is
/// asked of their values.
#[test]
fn about_one_axis_by_30_degrees_spelled_three_ways() {
    about_one_axis(&thirty(), &[20]);
}

#[test]
fn about_one_axis_by_12_3_degrees() {
    about_one_axis(&[degrees(123, 10)], &[20]);
}

#[test]
fn about_one_axis_by_37_1234_degrees() {
    about_one_axis(&[degrees(371_234, 10_000)], &[20]);
}

const SEED: u64 = 0x9e37_79b9_7f4a_7c15;

/// Everything turned, about axes of no cylinder.
fn as_a_whole(ways: Vec<Matrix>, seed: u64, rows: usize) {
    let turn = Turn::new(ways, leaves([r(1, 3), r(-7, 2), r(5, 1)]));
    let mut draw = Draw(seed);
    for k in 0..rows {
        let s = draw.scene().stated();
        read(&s).hold_under(&turn, &read(&s.turned(&turn)), &format!("drawn {k}"));
    }
}

/// The turn by `a` about `x`, then by `b` about `y`.
pub(crate) fn twice(a: &(NumDef, NumDef), b: &(NumDef, NumDef)) -> Matrix {
    let (first, then) = (about(0, a), about(1, b));
    [0, 1, 2].map(|i| {
        [0, 1, 2].map(|j| {
            let column = [0, 1, 2].map(|k| first[k][j].clone());
            dot(&then[i], &column).expect("any width")
        })
    })
}

#[test]
fn as_a_whole_by_30_degrees() {
    as_a_whole(vec![about(1, &degrees(30, 1))], SEED, 40);
}

#[test]
fn as_a_whole_by_12_3_degrees() {
    as_a_whole(vec![about(1, &degrees(123, 10))], SEED, 20);
}

#[test]
fn as_a_whole_by_30_and_45_degrees() {
    as_a_whole(vec![twice(&degrees(30, 1), &degrees(45, 1))], SEED, 15);
}

#[test]
fn as_a_whole_by_12_3_and_45_6_degrees() {
    as_a_whole(vec![twice(&degrees(123, 10), &degrees(456, 10))], SEED, 3);
}

/// A rational of `bits` bits past the point, near the number to either side: off by a part in
/// `2^(bits − 12)` above it, or half that below.
pub(crate) fn near(x: &NumDef, up: bool, bits: i32) -> NumDef {
    if let Some(q) = x.as_rat() {
        return NumDef::rat(q.clone());
    }
    let off = 2f64.powi(12 - bits);
    let f = x.nearest_f64().expect("in range") * if up { 1.0 + off } else { 1.0 - off / 2.0 };
    NumDef::from(r((f * 2f64.powi(bits)).round() as i128, 1 << bits))
}

pub(crate) fn near_cylinder(c: &Cylinder<NumDef>, up: bool, bits: i32) -> Cylinder<NumDef> {
    let near = |x: V<NumDef>| x.map(|x| near(&x, up, bits));
    let (o, m, e) = (near(c.origin()), near(c.dir()), near(c.ref_dir()));
    Cylinder::stated_in(o, m, e, c.r2().clone()).expect("a cylinder")
}

/// Whether an arrangement stands off every tie its numbers fall on easily, read in `f64` and not
/// by the kernels: no plane along an axis, no two planes or axes parallel, no point on a surface or
/// a radius off a plane, and nothing touching a cylinder: no line of two planes, no other cylinder,
/// and not another's seam ruling or the one opposite.
pub(crate) fn apart(
    planes: &[[NumDef; 4]],
    cylinders: &[Cylinder<NumDef>],
    points: &[V<NumDef>],
) -> bool {
    type F = [f64; 3];
    let read = |v: &V<NumDef>| v.each_ref().map(|x| x.nearest_f64().expect("in range"));
    let dot = |a: &F, b: &F| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: &F, b: &F| [(1, 2), (2, 0), (0, 1)].map(|(i, j)| a[i] * b[j] - a[j] * b[i]);
    let size = |a: &F| dot(a, a).sqrt();
    let by = |a: &F, k: f64| a.map(|x| x * k);
    let less = |a: &F, b: &F| core::array::from_fn(|k| a[k] - b[k]);
    let off = |x: f64| x.abs() > 1e-9;
    let planes: Vec<(F, f64)> = planes
        .iter()
        .map(|p| {
            let n = read(normal(p));
            let d = p[3].nearest_f64().expect("in range");
            (by(&n, size(&n).recip()), d / size(&n))
        })
        .collect();
    let rods: Vec<(F, F, f64)> = cylinders
        .iter()
        .map(|c| {
            let m = read(&c.dir());
            let r2 = c.r2().nearest_f64().expect("in range");
            (read(&c.origin()), by(&m, size(&m).recip()), r2.sqrt())
        })
        .collect();
    // How far apart two lines are that are not parallel.
    let between = |(o, u): (&F, &F), (p, v): (&F, &F)| {
        let w = cross(u, v);
        dot(&less(o, p), &w).abs() / size(&w)
    };
    let points: Vec<F> = points.iter().map(read).collect();
    let plane_apart = |k: usize, (n, d): &(F, f64)| {
        rods.iter().all(|(_, m, _)| off(dot(n, m)))
            && points.iter().all(|x| {
                let away = (dot(n, x) + d).abs();
                off(away) && rods.iter().all(|(_, _, r)| off(away - r))
            })
            && planes[..k].iter().all(|(n2, d2)| {
                let u = cross(n, n2);
                let across = cross(&less(&by(n2, *d), &by(n, *d2)), &u);
                let at = by(&across, -dot(&u, &u).recip());
                off(size(&u))
                    && rods
                        .iter()
                        .all(|(o, m, r)| off(between((&at, &u), (o, m)) - r))
            })
    };
    (planes.iter().enumerate()).all(|(k, p)| plane_apart(k, p))
        && rods.iter().enumerate().all(|(k, (o, m, r))| {
            let reach = |x: &F| size(&cross(&less(x, o), m));
            points.iter().all(|x| off(reach(x) - r))
                && rods[..k].iter().all(|(o2, m2, r2)| {
                    let d = between((o, m), (o2, m2));
                    off(size(&cross(m, m2))) && off(d - r - r2) && off(d - (r - r2).abs())
                })
        })
        && cylinders
            .iter()
            .zip(&rods)
            .enumerate()
            .all(|(k, (c, (o, m, r)))| {
                let e = read(&c.ref_dir());
                let e = less(&e, &by(m, dot(&e, m)));
                [*r, -r].iter().all(|r| {
                    let seam = less(o, &by(&e, r / size(&e)));
                    (rods.iter().enumerate())
                        .all(|(j, (o2, m2, r2))| j == k || off(between((&seam, m), (o2, m2)) - r2))
                })
            })
}

/// **Some of the arrangement turned about an axis of no cylinder in it, the rest not** — what no
/// rational arrangement is an image of. The witness is two rational arrangements beside it: what
/// both say, it says. A tie the exact arrangement alone answers is red, so an arrangement is drawn
/// again until it stands [`apart`] from one.
fn mixed(turned_by: &Matrix, seed: u64, rows: usize) -> usize {
    let turn = Turn::new(
        vec![turned_by.clone()],
        leaves([r(1, 3), r(-7, 2), r(5, 1)]),
    );
    let mut draw = Draw(seed);
    let mut held = 0;
    for k in 0..rows {
        let s = loop {
            let mut s = draw.scattered().stated();
            s.cylinders[1] = turn.cylinder(&s.cylinders[1]);
            s.planes[0] = turn.plane(&s.planes[0]);
            s.planes[2] = turn.plane(&s.planes[2]);
            s.points[0] = turn.point(&s.points[0]);
            if apart(&s.planes, &s.cylinders, &s.points) {
                break s;
            }
        };
        let beside = [false, true].map(|up| {
            read(&Scene {
                cylinders: s.cylinders.each_ref().map(|c| near_cylinder(c, up, 60)),
                planes: s
                    .planes
                    .each_ref()
                    .map(|p| p.each_ref().map(|x| near(x, up, 60))),
                points: s
                    .points
                    .each_ref()
                    .map(|p| p.each_ref().map(|x| near(x, up, 60))),
            })
        });
        held += read(&s).hold_near(beside.each_ref(), &format!("drawn {k}"));
    }
    held
}

#[test]
fn mixed_by_30_degrees() {
    let held = mixed(&about(1, &degrees(30, 1)), SEED, 30);
    assert!(held > 1000, "{held}");
}

#[test]
fn mixed_by_12_3_degrees() {
    let held = mixed(&about(0, &degrees(123, 10)), SEED, 8);
    assert!(held > 500, "{held}");
}

#[test]
fn mixed_by_30_and_45_degrees() {
    let held = mixed(&twice(&degrees(30, 1), &degrees(45, 1)), SEED, 10);
    assert!(held > 300, "{held}");
}

/// The same questions of other arrangements: `SEED` draws them, `ROWS` of each kind, and `ANGLE`
/// is the turn in hundredths of a degree.
#[test]
#[ignore = "a sample as long as it is asked to be"]
fn measure_a_turned_sample() {
    let read_env = |k: &str, or: u64| std::env::var(k).map_or(or, |v| v.parse().expect("a number"));
    let (seed, rows) = (read_env("SEED", 1), read_env("ROWS", 20) as usize);
    let by = degrees(read_env("ANGLE", 1230) as i128, 100);
    let ways = [about(1, &by), twice(&by, &degrees(30, 1))];
    let seed = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
    let mut held = 0;
    for way in &ways {
        as_a_whole(vec![way.clone()], seed, rows);
        held += mixed(way, seed, rows);
    }
    println!("{held} words of mixed arrangements held");
}

/// A number is zero, or negative, by its value and not by how it is written: `2·√2·√2 − 4` is no
/// axis, no radius and no radicand.
#[test]
fn a_zero_and_a_negative_are_read_off_the_value() {
    let two = n(2).sqrt().expect("not negative");
    let nought = two.mul(&two).mul(&n(2)).sub(&n(4));
    let below = nought.sub(&n(1));
    let z = || nought.clone();
    let states = |m, e, r2| Cylinder::stated_in([z(), z(), n(1)], m, e, r2).is_some();
    let (up, across) = (|| [z(), z(), n(1)], || [n(1), z(), z()]);
    assert!(states(up(), across(), n(1)));
    assert!(
        !states([z(), z(), z()], across(), n(1)),
        "an axis of no length"
    );
    assert!(
        !states(up(), [z(), z(), n(4)], n(1)),
        "a seam along the axis"
    );
    assert!(!states(up(), across(), z()), "no radius");
    assert!(
        !states(up(), across(), below.clone()),
        "a negative squared radius"
    );

    assert!(QuadVal::new(n(1), n(5), below.clone()).is_none());
    let plain = QuadVal::new(n(1), n(5), z()).expect("a radicand of zero");
    assert!(plain.b().as_rat().is_some(), "stored with no radical");
    assert_eq!(
        biquad_sign(n(1), n(1), n(1), n(1), n(1), below.clone()),
        None
    );
    assert_eq!(
        biquad_sign(n(-1), n(1), n(5), n(5), n(1), z()),
        Some(Orient::Zero)
    );
    assert_eq!(exceeds_root_sum(n(2), n(4), z()), Some(false));
    assert_eq!(exceeds_root_sum(n(2), n(4), below), None);

    // A line that never leaves the cylinder's axis direction, written so that it seems to.
    let c = Cylinder::stated_in([z(), z(), z()], up(), across(), n(9)).expect("a cylinder");
    let wall = |a, b, d| [a, b, z(), d];
    let ruling = line_meet_exact(&wall(n(1), z(), n(-3)), &wall(z(), n(1), z()), &c);
    assert!(
        matches!(ruling, Ok(CylinderMeet::OnRuling(_))),
        "{ruling:?}"
    );
    let one = [n(1), z(), n(2), n(-3)];
    let twice = [n(2), z(), n(4), n(-6).add(&z())];
    assert_eq!(
        line_meet_shape(&one, &twice, &c),
        LineShape::CoincidentPlanes
    );
    assert!(three_planes([&one, &twice, &wall(z(), n(1), z())]).is_none());
}

/// The generic doors of a source file: every `pub fn` over an `N: Num`, methods by their type's
/// name.
pub(crate) fn doors(source: &str) -> BTreeSet<String> {
    let mut out = BTreeSet::new();
    let (mut of, mut open) = (None, false);
    let lines = source.lines();
    for line in lines {
        if line == "}" {
            (of, open) = (None, false);
        }
        if line.starts_with("impl") && !line.contains(" for ") {
            open = line.starts_with("impl<N: Num>");
            let name = line
                .trim_start_matches("impl<N: Num>")
                .trim_start_matches("impl");
            of = name.trim().split(['<', ' ']).next();
        }
        let Some(rest) = line.trim_start().strip_prefix("pub fn ") else {
            continue;
        };
        if line.starts_with("     ") {
            continue;
        }
        let name = rest.split(['<', '(']).next().expect("a name");
        if open || rest[name.len()..].starts_with("<N: Num") {
            out.insert(of.map_or(name.to_owned(), |of| format!("{of}::{name}")));
        }
    }
    out
}

/// The reading asks every door over [`Num`] with turned numbers, and every arm of what it hands
/// in: a door nobody asks is one the tests above say nothing of.
#[test]
fn every_door_is_asked() {
    let turn = Turn::new(vec![about(2, &degrees(30, 1))], leaves(upright().origin()));
    let heard = listening(|| {
        for (_, s) in built(r(0, 1)) {
            read(&s.stated().turned_about_the_first(&turn));
        }
    });
    let mut want = BTreeSet::from(
        [
            "cylinder_strip_side_extent, one end",
            "cylinder_strip_side_extent, two ends",
            "section_height_order, at no generator",
            "section_height_order, Before",
            "section_height_order, At",
            "section_height_order, After",
            "QuadRoot::crossing, Lo",
            "QuadRoot::crossing, Hi",
            "QuadRoot::crossing, Double",
        ]
        .map(String::from),
    );
    for source in [
        include_str!("../scalar.rs"),
        include_str!("../quad.rs"),
        include_str!("../cylinder.rs"),
        include_str!("../meet.rs"),
    ] {
        let found = doors(source);
        assert!(!found.is_empty(), "the scan reads the file");
        want.extend(found);
    }
    let heard: BTreeSet<String> = heard.into_keys().collect();
    assert_eq!(heard, want);
}

/// [`apart`] sees each tie it names, and an arrangement with none.
#[test]
fn an_arrangement_at_a_tie_is_not_apart() {
    let rod =
        |o: [i128; 3], m| stated(&cylinder(o.map(Rat::from_int), m, [1, 0, 0], 25).expect("one"));
    let (a, b) = (rod([1, 2, 0], [0, 0, 1]), rod([12, 0, 1], [0, 1, 1]));
    let plane = |p: [i128; 4]| p.map(n);
    let [p, q] = [plane([1, 2, 3, 4]), plane([3, -1, 2, 1])];
    let x = [n(9), n(2), n(1)];
    let on = |p: &[[NumDef; 4]], c: &[Cylinder<NumDef>], x: &V<NumDef>| {
        apart(p, c, core::slice::from_ref(x))
    };
    assert!(on(&[p.clone(), q.clone()], &[a.clone(), b.clone()], &x));
    let planes = |q: [i128; 4]| on(&[p.clone(), plane(q)], &[a.clone(), b.clone()], &x);
    for (tie, q) in [
        ("along an axis", [1, 2, 0, 3]),
        ("parallel", [2, 4, 6, 1]),
        ("through the point", [1, 1, 1, -12]),
        ("a radius off the point", [2, 1, 2, -7]),
    ] {
        assert!(!planes(q), "{tie}");
    }
    // The line `x = 6, y + z = 1`, beside the first cylinder.
    let touching = [plane([1, 1, 1, -7]), plane([2, 1, 1, -13])];
    assert!(
        !on(&touching, core::slice::from_ref(&a), &x),
        "a touching line"
    );
    for (tie, c, x) in [
        ("parallel axes", rod([20, 2, 0], [0, 0, 2]), x.clone()),
        ("touching cylinders", rod([11, 2, 1], [0, 1, 1]), x.clone()),
        (
            "crossing axes, one radius",
            rod([1, 2, 1], [1, 0, 1]),
            x.clone(),
        ),
        ("a seam that touches", rod([5, 9, 0], [3, 4, 0]), x.clone()),
        ("a point on one", b.clone(), [n(4), n(6), n(1)]),
    ] {
        assert!(!on(&[], &[a.clone(), c], &x), "{tie}");
    }
}

/// **What a stated number says of its size errs to the safe side**: a root's bound is not under it,
/// and a number the interval arithmetic cannot follow tells no sign.
#[test]
fn a_stated_bound_is_on_its_own_side() {
    for k in 2..50 {
        let above = n(k).root_above().expect("a root");
        assert!(above.mul(&above).cmp_value(&n(k)).is_ge(), "{k}");
        // Of a number that is no rational itself.
        let root = n(k).sqrt().expect("a root");
        let above = root.root_above().expect("a root");
        assert!(above.mul(&above).cmp_value(&root).is_ge(), "{k}");
        assert!(above.upper_f64() - root.upper_f64().sqrt() < 1e-12, "{k}");
    }
    let half = NumDef::from(Rat::new(1, 2).expect("a half"));
    let mut small = n(2).sqrt().expect("a root");
    for _ in 0..300 {
        small = small.mul(&half);
    }
    assert_eq!(small.sign(), Orient::Positive);
    assert_eq!(small.bounded().sign(), None);
}
