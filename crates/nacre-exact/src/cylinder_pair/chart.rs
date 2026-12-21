//! The first cylinder's chart: its rulings ([`Ruling`]).

use crate::NumDef;

/// **A ruling of the first cylinder**, by the place it crosses the frame's `z = 0`: the point
/// `O + a·e₁ + b·e₂`, with `E₁a² + E₂b² = r²`.
#[derive(Clone, Debug)]
pub struct Ruling {
    a: NumDef,
    b: NumDef,
}

impl Ruling {
    pub(super) fn new(a: NumDef, b: NumDef) -> Ruling {
        Ruling { a, b }
    }

    pub fn a(&self) -> &NumDef {
        &self.a
    }

    pub fn b(&self) -> &NumDef {
        &self.b
    }
}
