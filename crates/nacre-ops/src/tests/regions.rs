//! The region walk's own rules, asked of hand-built charts.

use super::*;

/// Two lines crossing at event `1`: line `0` below line `1` in slab `0`, above it in slab `1`.
fn crossing() -> Chart {
    Chart {
        lines: vec![
            super::super::Line::Section(7),
            super::super::Line::Section(9),
        ],
        slabs: vec![vec![0, 1], vec![1, 0]],
        ..Chart::default()
    }
}

fn arc(line: usize, unit: usize, ccw: bool) -> Edge {
    Edge::Line { line, unit, ccw }
}

/// Which of `outs` the walk leaves by, arriving by `came` — the cycle loop's own reading.
fn first(chart: &Chart, came: Edge, outs: &[Edge]) -> Edge {
    outs[way_out(chart, came, outs.iter().copied()).expect("a way out")]
}

/// Whether the walk arriving by `came` takes `a` before `b`.
fn before(chart: &Chart, came: Edge, a: Edge, b: Edge) -> bool {
    first(chart, came, &[a, b]) == a && first(chart, came, &[b, a]) == a
}

fn ruling(up: bool) -> Edge {
    Edge::Ruling {
        station: 1,
        lo: 0,
        hi: 1,
        up,
    }
}

/// **With one way out in each direction the order is left, straight, right, back** — the grid's
/// rule, which the corner's angular order reduces to. Arriving `+θ` along line `0` over slab `0`:
/// up the ruling, on along line `0`, down the ruling, back along line `0`.
#[test]
fn one_way_each_direction_is_left_straight_right_back() {
    let chart = crossing();
    let came = arc(0, 0, true);
    let (up, on, down, back) = (
        ruling(true),
        arc(0, 1, true),
        ruling(false),
        arc(0, 0, false),
    );
    let b = |x, y| before(&chart, came, x, y);
    assert!(b(up, on) && b(on, down) && b(down, back));
    assert_eq!(first(&chart, came, &[back, down, on, up]), up);
}

/// **Two lines leaving one way: the more left goes first.** Leaving event `1` `+θ` (into slab `1`)
/// the higher line, `0`, is the more left; leaving it `−θ` (into slab `0`) the lower one, `0`
/// again — read against an arrival up the ruling, which turns left to `−θ` and right to `+θ`.
#[test]
fn two_lines_leaving_one_way_go_by_the_slab_they_enter() {
    let chart = crossing();
    let came = ruling(false); // arrived going down: back is up, left is `+θ`
    assert!(
        before(&chart, came, arc(0, 1, true), arc(1, 1, true)),
        "the higher line leaving +θ"
    );
    let came = ruling(true); // arrived going up: left is `−θ`
    assert!(
        before(&chart, came, arc(0, 0, false), arc(1, 0, false)),
        "the lower line leaving −θ"
    );
}

/// **A wedge closing at a crossing turns back along the other line.** Line `1` lies above line `0`
/// west of the crossing (slab `0`), and the region between them pinches to it. Arriving there
/// `+θ` along line `0` with the region above, the boundary goes on `−θ` along line `1` — the
/// sharpest left, ahead of the ruling up and of going straight on along either line.
#[test]
fn a_wedge_closing_at_a_crossing_turns_back_along_the_other_line() {
    let chart = crossing();
    let came = arc(0, 0, true);
    let back_along_1 = arc(1, 0, false);
    assert!(
        before(&chart, came, back_along_1, ruling(true)),
        "back into the wedge before the ruling up"
    );
    assert!(
        before(&chart, came, back_along_1, arc(0, 1, true)),
        "before going on along line 0"
    );
    assert!(
        before(&chart, came, back_along_1, arc(1, 1, true)),
        "before going on along line 1"
    );
}

/// **A walk along another cylinder's curve is its pieces, each from end to end.** A thin bar through a post: each
/// of its two pieces is a branch over an arc of the post, up one end and down the other. The walk
/// round one is that piece; short of any one of its edges, or with one more that is not on the
/// curve, it is nothing the curve has, and the stages disagree.
#[test]
fn a_walk_short_of_a_whole_piece_is_refused() {
    use nacre_exact::cylinder_pair::{Pair, PairCurve};
    use nacre_exact::{CylinderRat, Rat};
    let rod = |axis: [i128; 3], seam: [i128; 3], r2: i128| {
        let of = |v: [i128; 3]| v.map(Rat::from_int);
        CylinderRat::new(of([0; 3]), of(axis), of(seam), Rat::from_int(r2).into())
            .expect("a cylinder")
    };
    let pair = Pair::new(&rod([0, 0, 1], [0, 1, 0], 4), &rod([1, 0, 0], [0, 0, 1], 1));
    let curve = pair.curve();
    let PairCurve::Curve { pieces, .. } = &curve else {
        panic!("a curve")
    };
    assert_eq!(pieces.len(), 2);
    let of_piece = |local| crate::arrangement::pair_contact::whole_piece(&pair, &curve, local);
    let x = LateralCrossing {
        other: 1,
        own: Default::default(),
        named: Default::default(),
        points: Vec::new(),
        pieces: vec![of_piece(0), of_piece(1)],
        sheets: vec![Default::default(); 2],
        pair,
        curve,
    };
    for local in [0, 1] {
        // Its branches as the chart's lines, over the two slabs of its arc.
        let run = &x.piece(local).branches;
        let line = |leg| super::super::Line::Branch {
            crossing: 0,
            piece: local,
            leg,
        };
        let chart = Chart {
            lines: (0..run.len()).map(line).collect(),
            slabs: vec![(0..run.len()).collect(); 2],
            ..Chart::default()
        };
        let walk: Vec<Edge> = (0..run.len())
            .flat_map(|l| [0, 1].map(|unit| arc(l, unit, run[l].1)))
            .collect();
        let crossings = std::slice::from_ref(&x);
        let read = |cyc: &[Edge]| along_stretch(0, &chart, crossings, cyc);
        assert!(matches!(
            read(&walk),
            Ok((name, true)) if name.place() == local
        ));
        for skip in 0..walk.len() {
            let mut short = walk.clone();
            short.remove(skip);
            assert_eq!(
                read(&short).err(),
                Some(split_disagrees()),
                "{local} {skip}"
            );
        }
        let joined = [&walk[..], &[ruling(true)]].concat();
        assert_eq!(read(&joined).err(), Some(split_disagrees()), "{local}");
    }
}
