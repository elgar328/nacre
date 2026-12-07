use super::*;

/// Keys with many ties, each tagged by where it started — the tag is what shows stability.
fn tagged(keys: &[u8]) -> Vec<(u8, usize)> {
    keys.iter().copied().zip(0..).collect()
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]
    /// On a comparison that never fails, `try_sort_by` is the standard stable sort — ties in the
    /// order they came, on random, already sorted and reversed input, short and past the
    /// insertion length.
    #[test]
    fn a_sort_that_cannot_fail_is_the_standard_stable_sort(
        keys in proptest::collection::vec(0u8..6, 0..90),
        shape in 0u8..3,
    ) {
        let mut keys = keys;
        match shape {
            1 => keys.sort_unstable(),
            2 => keys.sort_unstable_by(|a, b| b.cmp(a)),
            _ => {}
        }
        let mut want = tagged(&keys);
        want.sort_by_key(|a| a.0);
        let mut got = tagged(&keys);
        try_sort_by(&mut got, |a, b| Ok::<_, ()>(a.0.cmp(&b.0))).unwrap();
        proptest::prop_assert_eq!(got, want);
    }
}

/// A comparison that fails for every pair one element takes part in — the shape a
/// cylinder-pinned point with no readable side has — reads as `Equal` nowhere: the sort stops
/// with the failure, does not panic, and leaves the slice a permutation of its input (a caller
/// names the failure from what the slice holds).
#[test]
fn a_failing_comparison_stops_the_sort_and_keeps_every_element() {
    for seed in 0..200u64 {
        let mut s = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        let mut next = || {
            s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            s >> 33
        };
        let v: Vec<(u64, bool)> = (0..40).map(|_| (next() % 1000, next() % 10 == 0)).collect();
        if !v.iter().any(|x| x.1) {
            continue;
        }
        let mut got = v.clone();
        let out = try_sort_by(&mut got, |a, b| {
            if a.1 || b.1 {
                Err(())
            } else {
                Ok(a.0.cmp(&b.0))
            }
        });
        assert_eq!(
            out,
            Err(()),
            "seed {seed}: a failed comparison must come back"
        );
        let (mut a, mut b) = (v, got);
        a.sort_unstable();
        b.sort_unstable();
        assert_eq!(a, b, "seed {seed}: the slice must still hold its input");
    }
}

/// The same, failing **inside a merge**: each half holds one marked element and the comparison
/// fails only where two marked ones meet, so both halves sort and the merge is what stops. (With
/// failures spread as above, the insertions of the halves meet them first and no merge is ever
/// interrupted — a merge written straight into the slice would pass that test.)
#[test]
fn a_comparison_failing_mid_merge_keeps_every_element() {
    // Evens then odds, `20` and `21` marked: the halves sort without meeting a second mark, and
    // the merge, walking both, reaches the two marks together.
    let v: Vec<(u32, bool)> = (0..20)
        .map(|k| (2 * k, 2 * k == 20))
        .chain((0..20).map(|k| (2 * k + 1, 2 * k + 1 == 21)))
        .collect();
    let mut got = v.clone();
    let out = try_sort_by(&mut got, |a, b| {
        if a.1 && b.1 {
            Err(())
        } else {
            Ok(a.0.cmp(&b.0))
        }
    });
    assert_eq!(out, Err(()), "the two marks meet only in the merge");
    let (mut a, mut b) = (v, got);
    a.sort_unstable();
    b.sort_unstable();
    assert_eq!(
        a, b,
        "a merge that stops must leave the slice holding its input"
    );
}

/// The order round a ruling, written out: from the outward radial counter-clockwise about the axis.
const ROUND_A_RULING: [RulingSlot; 6] = [
    RulingSlot::TangentPlus,
    RulingSlot::LateralPlus,
    RulingSlot::Inward,
    RulingSlot::LateralMinus,
    RulingSlot::TangentMinus,
    RulingSlot::Outward,
];

/// Every slot comes out in its place and the chords of a slot by the caller's comparison — the
/// outer halves in the chords' own order — however the spokes went in.
#[test]
fn the_spokes_round_a_ruling_come_out_counter_clockwise() {
    // Three chords whose order is `7, 2, 5`, so neither the key's own order nor the way in gives it.
    let chords = [7usize, 2, 5];
    let place = |key: usize| chords.iter().position(|&c| c == key).unwrap();
    let want: Vec<(RulingSlot, usize, ())> = ROUND_A_RULING
        .into_iter()
        .flat_map(|slot| match slot {
            RulingSlot::Inward | RulingSlot::Outward => chords.map(|c| (slot, c, ())).to_vec(),
            _ => vec![(slot, usize::MAX, ())],
        })
        .collect();
    for stride in [1, 3, 7, 9] {
        let n = want.len();
        let mut got: Vec<_> = (0..n).map(|i| want[(i * stride + 4) % n]).collect();
        ruling_order(&mut got, |a, b| Ok(place(a) < place(b))).unwrap();
        assert_eq!(got, want, "fed in by strides of {stride}");
    }
}

/// Two spokes on one half-face have no order, wherever they stand among the others: one slot that
/// is no chord's twice, or one chord twice in one slot. A chord's two halves are two slots. Past the
/// insertion length the sort merges, and the comparison that says «before» to everything would
/// order the twins silently — the check stands before the sort.
#[test]
fn two_spokes_on_one_half_face_have_no_order() {
    let unordered = Err(RejectReason::UnorderedEdges);
    for slot in ROUND_A_RULING {
        let mut twins = [(slot, 3, ()), (RulingSlot::Inward, 8, ()), (slot, 3, ())];
        assert_eq!(
            ruling_order(&mut twins, |a, b| Ok(a < b)),
            unordered,
            "{slot:?}"
        );
    }
    let mut halves = [(RulingSlot::Outward, 3, ()), (RulingSlot::Inward, 3, ())];
    assert_eq!(ruling_order(&mut halves, |a, b| Ok(a < b)), Ok(()));
    let mut many: Vec<_> = (0..40).map(|c| (RulingSlot::Inward, c % 39, ())).collect();
    assert_eq!(ruling_order(&mut many, |_, _| Ok(true)), unordered);
}

/// A chord comparison that cannot answer is the order's refusal, by its own name, and is asked only
/// of two chords of one slot.
#[test]
fn a_chord_comparison_that_cannot_answer_stops_the_order() {
    let width = Err(RejectReason::WitnessNotRational);
    let mut two = [(RulingSlot::Inward, 1, ()), (RulingSlot::Inward, 2, ())];
    assert_eq!(
        ruling_order(&mut two, |_, _| Err(RejectReason::WitnessNotRational)),
        width
    );
    let mut apart = ROUND_A_RULING.map(|slot| (slot, 1, ()));
    apart.reverse();
    let asked = ruling_order(&mut apart, |_, _| Err(RejectReason::WitnessNotRational));
    assert_eq!(
        asked,
        Ok(()),
        "one chord in each slot is compared with nothing"
    );
}
