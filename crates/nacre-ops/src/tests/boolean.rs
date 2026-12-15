//! Tests for how `BoolReport` reads the evidence a boolean noted.

use super::*;

fn coincident(site: Site, within: f64) -> Evidence {
    Evidence {
        site,
        outcome: Decision::Coincident {
            within: Mag::of(within),
        },
    }
}

/// **`loosest` is the widest bound by `Mag`'s order, the first in site order on a tie.** The two
/// bounds share an exponent, so a reading of the exponent alone ties them; the wider stands at the
/// smaller site, so a tie that keeps the last picks the narrower.
#[test]
fn the_loosest_coincidence_is_the_widest_bound_and_the_first_on_a_tie() {
    let early = Site::Orient3d {
        p: 0,
        q: 1,
        r: 2,
        j: 3,
    };
    let late = Site::Orient3d {
        p: 0,
        q: 1,
        r: 2,
        j: 4,
    };
    assert!(early < late);
    assert_eq!(Mag::of(0.9).exp2(), Mag::of(0.6).exp2());

    let notes = Notes::new();
    notes.push(coincident(late, 0.6));
    notes.push(coincident(early, 0.9));
    let loosest = BoolReport::of(&notes).loosest.expect("two coincidences");
    assert_eq!(loosest.site, early, "the wider bound, by mantissa");

    let notes = Notes::new();
    notes.push(coincident(late, 0.75));
    notes.push(coincident(early, 0.75));
    let loosest = BoolReport::of(&notes).loosest.expect("two coincidences");
    assert_eq!(
        loosest.site, early,
        "equal bounds keep the first in site order"
    );
}
