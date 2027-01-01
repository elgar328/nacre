//! **Where a zero is looked at**: every conjugate of the angles, or, where that is too many, every
//! value of an angle left free.
//!
//! The conjugates of a statement are as many as its angles are finely written: `26.565051177°` has
//! tens of millions. But most zeros are so whatever the angle is, `cos² θ + sin² θ − 1` for one. So
//! an angle may be *free*: its turn is a variable `z`, and the statement a polynomial in `z` and
//! `1/z`, which is zero where it is zero at one more point than its powers span. Where the polynomial is
//! not zero the statement may be zero all the same, and the plan that leaves none free says.
//!
//! **Angles that go together are free together**: those that are a whole number of degrees past a
//! multiple of one of them, so that `θ`, `θ − 90°`, `2θ` and `θ/2` are powers of one `z`. Left apart,
//! a part turned by `θ` and then by `θ` would not be at `2θ` whatever `θ` is.

use super::field::{Circle, WIDEST};
use crate::Angle;
use num_integer::Integer;
use std::rc::Rc;

/// A part of a full turn, in lowest terms.
pub(super) type Part = (u64, u64);

/// How many angles may be free at once. The points of each multiply.
pub(super) const FREE: usize = 2;

/// The powers of a free angle's turn that are looked for, and so how often one may go into another.
const TIMES: i32 = 16;

/// The classes of angles a plan is chosen among.
const CHOICE: usize = 8;

/// The points a free angle is taken to need before its degree is known.
const GUESS: u128 = 128;

/// An angle's turn at a point: this many steps of the circle, and where the angle is free, times
/// a power of a free turn.
#[derive(Clone, Copy)]
pub(super) struct Turn {
    pub(super) at: u64,
    pub(super) free: Option<(usize, i32)>,
}

pub(super) struct Plan {
    pub(super) circle: Circle,
    /// Each angle of the statement and how it is read.
    pub(super) turns: Rc<[(Part, Turn)]>,
    /// How many free turns there are.
    pub(super) free: usize,
}

impl Plan {
    /// The values each free turn is asked at where a polynomial is of these degrees: one is enough
    /// of a turn that is not there.
    pub(super) fn values(degrees: [u32; FREE]) -> [u64; FREE] {
        degrees.map(|d| 2 * u64::from(d) + 1)
    }
}

pub(super) fn part(angle: Angle) -> Option<Part> {
    let deg = angle.deg();
    let d = deg.denom().checked_mul(360)?;
    let g = deg.numer().gcd(&d);
    let narrow = |x: i128| u64::try_from(x / g).ok();
    narrow(deg.numer()).zip(narrow(d))
}

/// Angles that are free together: one turn, and for each angle which it is, what is left over, and
/// the power of the turn it is.
pub(super) struct Class {
    turn: (i128, i128),
    angles: Vec<(usize, Part, i32)>,
}

/// `t − k·turn` where that is a whole number of degrees.
fn left_over((a, d): Part, (b, e): (i128, i128), k: i32) -> Option<Part> {
    let (a, d) = (i128::from(a), i128::from(d));
    let l = (d / d.gcd(&e)).checked_mul(e)?;
    let off = (b * (l / e)).checked_mul(k.into())?;
    // Each is at least zero and less than `l`, so their difference is inside too.
    let r = (a * (l / d) - off.mod_floor(&l)).mod_floor(&l);
    let g = r.gcd(&l);
    (360 % (l / g) == 0).then_some(((r / g) as u64, (l / g) as u64))
}

impl Class {
    /// Is the angle a power of this class's turn, or of a part of it?
    fn takes(&mut self, i: usize, t: Part) -> bool {
        let widest = self.angles.iter().map(|x| x.2.abs()).max().unwrap_or(1);
        for parts in 1..=TIMES / widest {
            let Some(e) = self.turn.1.checked_mul(parts.into()) else {
                break;
            };
            let turn = (self.turn.0, e);
            let found = (1..=TIMES)
                .flat_map(|k| [k, -k])
                .find_map(|k| Some((i, left_over(t, turn, k)?, k)));
            if let Some(angle) = found {
                self.turn = turn;
                self.angles.iter_mut().for_each(|x| x.2 *= parts);
                self.angles.push(angle);
                return true;
            }
        }
        false
    }
}

pub(super) fn classes(turns: &[Part]) -> Vec<Class> {
    let mut classes: Vec<Class> = vec![];
    for (i, &t) in turns.iter().enumerate() {
        // A whole number of degrees is a short circle as it is.
        if 360 % t.1 != 0 && !classes.iter_mut().any(|c| c.takes(i, t)) {
            classes.push(Class {
                turn: (t.0.into(), t.1.into()),
                angles: vec![(i, (0, 1), 1)],
            });
        }
    }
    classes.truncate(CHOICE);
    classes
}

/// The plan that leaves these classes free, where the circle of the rest is not too long.
pub(super) fn freeing<'a>(turns: &[Part], free: impl Iterator<Item = &'a Class>) -> Option<Plan> {
    let mut places: Vec<(Part, Option<(usize, i32)>)> = turns.iter().map(|&t| (t, None)).collect();
    let mut count = 0;
    for (generator, class) in free.enumerate() {
        count += 1;
        for &(i, left, power) in &class.angles {
            places[i] = (left, Some((generator, power)));
        }
    }
    let n = places.iter().try_fold(1u64, |n, ((_, d), _)| {
        (n / n.gcd(d)).checked_mul(*d).filter(|n| *n <= WIDEST)
    })?;
    let turn = |&((a, d), free): &(Part, _)| Turn {
        at: a * (n / d),
        free,
    };
    Some(Plan {
        circle: Circle::of(n),
        turns: turns.iter().copied().zip(places.iter().map(turn)).collect(),
        free: count,
    })
}

/// The plan that looks to have the fewest points and, where that one leaves an angle free, the plan
/// that leaves none. Either may not be there: the circle would be too long.
pub(super) fn plans(turns: &[Part]) -> Vec<Plan> {
    let classes = classes(turns);
    let plan = |free: u32| {
        let some = (classes.iter().enumerate()).filter(|(k, _)| free >> k & 1 == 1);
        freeing(turns, some.map(|(_, class)| class))
    };
    let points = |p: &Plan| u128::from(p.circle.half()) * GUESS.pow(p.free as u32);
    let some = (1..1 << classes.len()).filter(|free: &u32| free.count_ones() as usize <= FREE);
    let best = some.filter_map(plan).min_by_key(points);
    let every = plan(0);
    let (best, every) = match (best, every) {
        (Some(best), Some(every)) if points(&every) <= points(&best) => (None, Some(every)),
        both => both,
    };
    best.into_iter().chain(every).collect()
}
