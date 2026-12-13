//! `Line` — an unbounded analytic curve: a point and a unit direction.

use nacre_math::{Point3, Vector3};

/// An unbounded line, stored as an origin point and a **unit** direction.
///
/// Invariant: `direction` is unit length (to machine precision) — constructors
/// normalize and reject a zero direction. `origin` is any point on the line and
/// is not canonicalized. Same `PartialEq` / no-`Eq` / no-`Hash` rationale as
/// [`Plane`](crate::Plane): exact `==` is for tests only; on-line queries use
/// [`Line::distance`] / [`Line::contains`] with a caller-supplied tolerance.
///
/// A `Line` is the *unbounded* curve. An edge trims it to a segment via its
/// endpoint vertices — the bounds live on the edge, not here.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line {
    origin: Point3,
    direction: Vector3,
}

impl Line {
    /// From an origin and a direction of any nonzero length. Normalizes;
    /// returns `None` iff `direction` is the zero vector.
    #[inline]
    pub fn from_point_direction(origin: Point3, direction: Vector3) -> Option<Line> {
        direction
            .normalize()
            .map(|direction| Line { origin, direction })
    }

    /// From an origin and a direction that **is already** the unit direction, stored bit for bit —
    /// [`Plane::from_point_unit_normal`](crate::Plane::from_point_unit_normal)'s twin: normalizing
    /// a unit `f64` vector again rounds twice, and a caller holding a correctly rounded direction
    /// wants it kept.
    #[inline]
    #[doc(hidden)]
    pub fn from_point_unit_direction(origin: Point3, direction: Vector3) -> Line {
        debug_assert!(
            (direction.dot(direction) - 1.0).abs() < 1e-12,
            "a unit direction: {direction:?}"
        );
        Line { origin, direction }
    }

    /// The line through two points: `direction = (b − a)` normalized,
    /// `origin = a`. Returns `None` if `a == b` (coincident).
    #[inline]
    pub fn through_points(a: Point3, b: Point3) -> Option<Line> {
        Self::from_point_direction(a, b - a)
    }

    /// A point on the line (the stored origin).
    #[inline]
    pub fn origin(&self) -> Point3 {
        self.origin
    }

    /// The line translated by `offset` — the origin shifts, the direction is
    /// unchanged (a rigid translation does not rotate a line).
    #[inline]
    pub fn translated(self, offset: Vector3) -> Line {
        Line {
            origin: self.origin + offset,
            direction: self.direction,
        }
    }

    /// The line reflected in `m`.
    ///
    /// The direction is mirrored component-wise rather than rebuilt through
    /// [`Line::from_point_direction`]: a reflection only flips one component's sign, so the
    /// mirrored direction is still exactly unit, and re-normalising an already-unit vector would
    /// only round it.
    #[inline]
    pub fn mirrored(self, m: crate::AxisMirror) -> Line {
        Line {
            origin: m.point(self.origin),
            direction: m.dir(self.direction),
        }
    }

    /// The unit direction.
    #[inline]
    pub fn direction(&self) -> Vector3 {
        self.direction
    }

    /// The point at parameter `t`: `origin + t · direction`. Exact at `t == 0.0`
    /// (returns `origin`); `t` is unclamped.
    #[inline]
    pub fn point_at(self, t: f64) -> Point3 {
        self.origin + t * self.direction
    }

    /// Perpendicular distance from `p` to the line, `‖(p − origin) × direction‖`
    /// (`direction` is unit). The tolerance-free residual (the primitive).
    ///
    /// The cross form avoids the catastrophic cancellation that the projection
    /// form `‖w − (w·d)d‖` suffers when `p` is nearly on the line.
    #[inline]
    pub fn distance(self, p: Point3) -> f64 {
        (p - self.origin).cross(self.direction).norm()
    }

    /// **What `|distance(p) − radius|` can report for a point exactly `radius` from the line** — the
    /// rounding of [`Cylinder::distance`](crate::Cylinder::distance) about this line as its axis,
    /// and of [`distance`](Line::distance) itself at `radius = 0`; see `Plane::distance_eps` for why
    /// the term exists at all.
    ///
    /// The operations, each rounding by at most `u = ε/2` of its own result: `w = p − o`, the cross
    /// product `w × d` (two products and a difference per component), its norm (three squares, two
    /// sums, a root) and the subtraction of the radius. A component of the cross product errs by at
    /// most `3u` of the two products it subtracts, so the whole vector by `3u·‖w‖₁‖d‖₁` — the
    /// products are as large as the offset from the origin, not the distance from the line, and
    /// cancel to the radius far along a tilted line. The norm adds `2.5u` of itself and the
    /// subtraction `u` of its operands: `u(3‖w‖₁‖d‖₁ + 3.5|w × d| + r)` to first order, held here at
    /// `2ε` of each term — loose, the safe direction.
    ///
    /// Assumes the values and their products stay in `f64`'s normal range: below it a rounding errs
    /// by a fixed half step, not a fraction of its result, and no term here charges that.
    #[inline]
    #[doc(hidden)]
    pub fn offset_distance_eps(self, p: Point3, radius: f64) -> f64 {
        let w = p - self.origin;
        let d = self.direction;
        let w1: f64 = (0..3).map(|i| w[i].abs()).sum();
        let d1: f64 = (0..3).map(|i| d[i].abs()).sum();
        2.0 * f64::EPSILON * (w1 * d1 + self.distance(p).abs() + radius.abs())
    }

    /// Whether `p` lies on the line within `tol` (a caller-supplied epsilon).
    #[inline]
    pub fn contains(self, p: Point3, tol: f64) -> bool {
        self.distance(p) <= tol
    }
}

#[cfg(test)]
#[path = "tests/line.rs"]
mod tests;
