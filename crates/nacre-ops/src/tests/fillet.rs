use super::*;
use crate::ops::fixtures::cuboid;

fn q(n: i128) -> Rat {
    Rat::from_int(n)
}

#[test]
fn an_orthonormal_frame_is_proved_not_assumed() {
    let (o, x, y) = ([q(0); 3], [q(1), q(0), q(0)], [q(0), q(1), q(0)]);
    let f = RatFrame::orthonormal(o, x, y).expect("the world basis");
    assert_eq!(f.normal(), Some([q(0), q(0), q(1)]));
    // Pythagorean: unit and square, none on an axis.
    let (a, b) = (Rat::new(3, 5).unwrap(), Rat::new(4, 5).unwrap());
    assert!(
        RatFrame::orthonormal(o, [a, b, q(0)], [q(0).checked_sub(b).unwrap(), a, q(0)]).is_some()
    );
    assert!(
        RatFrame::orthonormal(o, [q(2), q(0), q(0)], y).is_none(),
        "not unit"
    );
    assert!(
        RatFrame::orthonormal(o, x, [a, b, q(0)]).is_none(),
        "not square"
    );
}

/// The edge of `s` between two points, either way round.
fn edge_at(m: &Model, s: Handle<Solid>, a: [f64; 3], b: [f64; 3]) -> Handle<Edge> {
    let near = |p: Point3, q: [f64; 3]| (0..3).all(|k| (p.as_array()[k] - q[k]).abs() < 1e-9);
    solid_faces(m, s)
        .into_iter()
        .flat_map(|f| half_edges(m.face(f)).map(|he| he.edge).collect::<Vec<_>>())
        .find(|&e| {
            let [u, v] = m.edge(e).vertices.map(|v| m.vertex_point(v));
            (near(u, a) && near(v, b)) || (near(u, b) && near(v, a))
        })
        .expect("the edge")
}

/// The wedge read off `e`: its side, and its two in-face directions as a set.
fn read(m: &Model, s: Handle<Solid>, a: [f64; 3], b: [f64; 3], convex: bool, into: [[i128; 3]; 2]) {
    let w = wedge(m, s, edge_at(m, s, a, b), 0).unwrap();
    assert_eq!(w.convex, convex, "{a:?}–{b:?}: the side");
    let (d1, d2) = (w.d1, w.d2);
    let into = into.map(|d| d.map(q));
    assert!(
        (d1 == into[0] && d2 == into[1]) || (d1 == into[1] && d2 == into[0]),
        "{a:?}–{b:?}: d₁ {d1:?}, d₂ {d2:?}"
    );
    // `dᵢ` runs into face `i`: the face's plane holds the edge and `dᵢ`, so its normal is square to
    // `dᵢ`; and the sweep runs from the origin to the other end, the length's own way.
    for (f, d) in w.faces.iter().zip([w.d1, w.d2]) {
        let c = crate::planes::world_narrow::<nacre_exact::Rat>(m, m.face(*f).surface).unwrap();
        assert_eq!(nacre_exact::dot_rat(&[c[0], c[1], c[2]], &d), Some(q(0)));
    }
    let ends = [a, b].map(|p| p.map(|x| Rat::from_decimal(x).unwrap()));
    let other = if ends[0] == w.origin {
        ends[1]
    } else {
        ends[0]
    };
    assert!(ends.contains(&w.origin), "the origin is an end");
    let ww = nacre_exact::cross3_rat(&w.d1, &w.d2).unwrap();
    let run = vec_sub_rat(&other, &w.origin).unwrap();
    assert_eq!(nacre_exact::dot_rat(&run, &ww), Some(w.length));
    // The edges here run along an axis: the length is the one coordinate that differs.
    let length: f64 = (0..3).map(|k| (a[k] - b[k]).abs()).sum();
    assert_eq!(w.length, Rat::from_decimal(length).unwrap());
}

/// Convex and concave, along each axis: the side, the in-face directions and the sweep's origin.
/// A box's far corner edges have both directions negative; the L's inner edge both positive.
#[test]
fn a_wedge_reads_its_side_and_directions_along_every_axis() {
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let (x, y, z) = ([-1, 0, 0], [0, -1, 0], [0, 0, -1]);
    read(&m, bx, [10.0, 10.0, 0.0], [10.0, 10.0, 10.0], true, [x, y]);
    read(&m, bx, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0], true, [y, z]);
    read(&m, bx, [10.0, 0.0, 10.0], [10.0, 10.0, 10.0], true, [x, z]);
    // The near corner: both directions positive.
    read(
        &m,
        bx,
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 10.0],
        true,
        [[1, 0, 0], [0, 1, 0]],
    );

    // Concave: an L along each axis, its inner edge at 2, 2 of the other two.
    let l = |m: &mut Model, lo: [f64; 3], hi: [f64; 3], cut_lo: [f64; 3]| {
        let bx = cuboid(m, lo, hi);
        let notch = cuboid(m, cut_lo, hi);
        let out = crate::boolean::boolean(m, BoolKind::Cut, bx, notch).unwrap();
        out[0]
    };
    let mut m = Model::new();
    let s = l(&mut m, [0.0; 3], [10.0; 3], [2.0, 2.0, 0.0]);
    read(
        &m,
        s,
        [2.0, 2.0, 0.0],
        [2.0, 2.0, 10.0],
        false,
        [[1, 0, 0], [0, 1, 0]],
    );
    let mut m = Model::new();
    let s = l(&mut m, [0.0; 3], [10.0; 3], [0.0, 2.0, 2.0]);
    read(
        &m,
        s,
        [0.0, 2.0, 2.0],
        [10.0, 2.0, 2.0],
        false,
        [[0, 1, 0], [0, 0, 1]],
    );
    let mut m = Model::new();
    let s = l(&mut m, [0.0; 3], [10.0; 3], [2.0, 0.0, 2.0]);
    read(
        &m,
        s,
        [2.0, 0.0, 2.0],
        [2.0, 10.0, 2.0],
        false,
        [[1, 0, 0], [0, 0, 1]],
    );
}

/// On a world-stated body the tool's walls and caps intern onto the body's own planes: building the
/// tool adds one surface, its cylinder, and every plane face of it is on a plane of the box.
#[test]
fn the_tools_planes_are_the_bodys() {
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let body: Vec<Handle<Surface>> = solid_faces(&m, bx)
        .into_iter()
        .map(|f| m.face(f).surface)
        .collect();
    let w = wedge(
        &m,
        bx,
        edge_at(&m, bx, [10.0, 10.0, 0.0], [10.0, 10.0, 10.0]),
        0,
    )
    .unwrap();
    let r = q(2);
    let before = m.surface_count();
    let t = prism(&mut m, &w, &tool(r, r.checked_mul(r).unwrap())).unwrap();
    assert_eq!(
        m.surface_count() - before,
        1,
        "one new surface: the cylinder"
    );
    for f in solid_faces(&m, t) {
        let s = m.face(f).surface;
        if matches!(m.surface(s), Surface::Plane { .. }) {
            assert!(body.contains(&s), "a tool plane on a new handle");
        }
    }
}

/// A refused probe says its own line and hands the boolean's refusal on as the source, through
/// `OpError::Fillet` too — not the inner line twice.
#[test]
fn a_refused_probe_chains_the_booleans_refusal() {
    use std::error::Error;
    let inner = BoolError::Rejected {
        reason: crate::RejectReason::CylinderPairContact,
        at: None,
    };
    let refusal = FilletRefusal::ProbeUndecided(inner);
    let wrapped = OpError::Fillet(refusal.clone());
    for (e, line) in [
        (&refusal as &dyn Error, refusal.to_string()),
        (&wrapped as &dyn Error, wrapped.to_string()),
    ] {
        assert_eq!(line, "a probe of the fillet was refused");
        assert_eq!(e.source().map(|s| s.to_string()), Some(inner.to_string()));
    }
}
