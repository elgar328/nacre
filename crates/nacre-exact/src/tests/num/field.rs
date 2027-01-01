use super::*;
use num_bigint::BigInt;

/// The plain integer a number stands for.
fn plain(field: &Field, a: u64) -> u64 {
    // A product with one is divided by 2^64, which is how a number is written.
    field.mul(a, 1) % field.p
}

#[test]
fn the_arithmetic_is_that_of_remainders() {
    for split in Circle::of(360).splits().take(3) {
        let field = split.field;
        let p = BigInt::from(field.p);
        let words = [0, 1, 2, 12345, 1 << 60, field.p - 1];
        let wide = BigInt::from(-7) * BigInt::from(field.p).pow(3) + 5;
        assert_eq!(plain(&field, field.of(&wide)), 5);
        for a in words {
            for b in words {
                // Each residue as it may also stand, `p` above.
                let (x, y) = (field.small(a), field.small(b));
                let twice = |x: u64| [x % field.p, x % field.p + field.p];
                let (wa, wb) = (BigInt::from(a), BigInt::from(b));
                for (x, y) in twice(x).into_iter().flat_map(|x| twice(y).map(|y| (x, y))) {
                    for (got, want) in [
                        (field.mul(x, y), &wa * &wb),
                        (field.add(x, y), &wa + &wb),
                        (field.sub(x, y), &wa - &wb),
                    ] {
                        assert!(got < 2 * field.p, "{a} and {b}");
                        let want = want.mod_floor(&p).to_u64();
                        assert_eq!(Some(plain(&field, got)), want, "{a} and {b}");
                        assert_eq!(field.is_zero(got), want == Some(0), "{a} and {b}");
                    }
                }
            }
            if a > 0 {
                let x = field.small(a);
                assert_eq!(plain(&field, field.mul(x, field.inverse(x))), 1, "{a}");
            }
        }
        let places = [1, 2, 3, 7, 12, 1, 5, 5];
        let base = field.small(3);
        let want = places.map(|k| 3u64.pow(k as u32));
        let got = field.powers(base, &places);
        assert_eq!(
            got.iter().map(|x| plain(&field, *x)).collect::<Vec<_>>(),
            want
        );
    }
}

#[test]
fn a_circle_has_its_places_and_its_primes() {
    for n in [1u64, 2, 3, 4, 7, 12, 31, 360, 1369, 7200, 360_000] {
        let circle = Circle::of(n);
        let coprime = |j: &u64| j.gcd(&n) == 1;
        // Half of the places that are prime to it, and where a place is its own inverse, that one.
        let want: Vec<u64> = (1..=(n / 2).max(1)).filter(coprime).collect();
        assert_eq!(circle.half(), want.len() as u64, "{n}");
        assert_eq!(circle.places().collect::<Vec<_>>(), want, "{n}");
        let mut last = u64::MAX;
        for Split { field, step, .. } in circle.splits().take(4) {
            assert!(
                field.p < last && field.p > 1 << BITS && field.p % n == 1 % n,
                "{n}"
            );
            last = field.p;
            // No divisor of n but n itself takes the step once round.
            for d in (1..=n).filter(|d| n.is_multiple_of(*d)) {
                let round = plain(&field, field.pow(step, d)) == 1;
                assert_eq!(round, d == n, "{n}: {d}");
            }
        }
    }
}

#[test]
fn a_product_of_two_primes_is_not_taken_for_one() {
    // 2^61 + 15 is a prime. The last passes the test to the bases 2, 3, 5, 7 and 11.
    for (p, prime) in [
        ((1u64 << 61) + 15, true),
        (1_518_500_213 * 1_518_500_249, false),
        (759_396_751 * 3_037_587_001, false),
    ] {
        assert_eq!(Field::new(p).is_of_a_prime(), prime, "{p}");
    }
}
