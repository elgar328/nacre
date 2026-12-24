//! The quadrature rule the curves sum their steps with.

/// The 20-point Gauss–Legendre rule on `[−1, 1]`: each positive node and its weight; the rule is
/// even.
const GAUSS: [[f64; 2]; 10] = [
    [0.9931285991850949, 0.017614007139152118],
    [0.9639719272779138, 0.04060142980038694],
    [0.912234428251326, 0.06267204833410907],
    [0.8391169718222188, 0.08327674157670475],
    [0.7463319064601508, 0.10193011981724044],
    [0.636053680726515, 0.11819453196151841],
    [0.5108670019508271, 0.13168863844917664],
    [0.37370608871541955, 0.14209610931838204],
    [0.22778585114164507, 0.14917298647260374],
    [0.07652652113349734, 0.15275338713072584],
];

/// The rule on `[a, b]`: `Σ w·f(t)` over the pairs `(t, w)` is `∫ f` up to degree 39, and to the
/// rounding for an `f` whose nearest singular place is the panel's length or more from it.
pub(crate) fn gauss(a: f64, b: f64) -> impl Iterator<Item = (f64, f64)> {
    let half = (b - a) / 2.0;
    GAUSS
        .into_iter()
        .flat_map(move |[x, w]| [-x, x].map(|x| (a + (1.0 + x) * half, w * half)))
}

#[cfg(test)]
#[path = "tests/gauss.rs"]
mod tests;
