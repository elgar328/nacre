"""The five checks of `public_api.py`, one `unittest` test each, on one build of every published library.

Run through `python3 tools/public_api.py --check`, or as a plant's command from the repository root:
    python3 -B -m unittest -v tools.public_api_checks
The module builds once (`setUpModule`), with cargo's lines on stderr so a plant sees each crate it
rebuilt. The name keeps it out of the gate's `unittest discover` line, which runs in seconds.
"""
import difflib
import sys
import unittest
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import public_api as api  # noqa: E402

B = None


def setUpModule():
    global B
    B = api.Build(log=sys.stderr)


class PublicApi(unittest.TestCase):
    maxDiff = None

    def test_the_visible_surface_is_the_declared_promise(self):
        diffs = []
        declaration = B.shown.declaration()
        for name in sorted(api.declared_files() | set(declaration)):
            f = api.promise_file(name)
            declared = f.read_text(encoding="utf-8").splitlines() if f.exists() else []
            shown = declaration.get(name, [])
            if declared != shown:
                diffs += difflib.unified_diff(declared, shown, f"{f.name} (declared)", f"{f.name} (visible)", lineterm="", n=0)
        self.assertFalse(
            diffs,
            "the visible surface is not the declared promise -- hide the new item, or write the promise "
            "with `python3 tools/public_api.py --update`:\n" + "\n".join(diffs),
        )

    def test_no_visible_item_names_what_the_facade_does_not_show(self):
        all_bad = api.closure_violations(B.shown)
        bad = [(w, n) for w, n in all_bad if api.unexported_crate(n) not in api.CRATES_NOT_YET_REEXPORTED]
        self.assertFalse(bad, "visible items naming what a caller cannot see:\n" + "\n".join(f"  {w}: {n}" for w, n in bad))
        used = {api.unexported_crate(n) for _w, n in all_bad}
        stale = sorted(api.CRATES_NOT_YET_REEXPORTED - used)
        self.assertFalse(stale, f"CRATES_NOT_YET_REEXPORTED holds crates no visible item names any more: {stale}")

    def test_every_visible_doors_error_is_in_the_facade_error_list(self):
        listed = api.facade_error_list(B.shown)
        unknown = sorted(p for c, p in listed if c == "?")
        self.assertFalse(unknown, f"facade.rs lists paths the facade does not show: {unknown}")
        missing = {k: v for k, v in api.door_errors(B.shown).items() if k not in listed and k not in api.ERRORS_NOT_YET_LISTED}
        self.assertFalse(
            missing,
            "doors whose `Err` type is not in `every_error_type_is_a_std_error`:\n"
            + "\n".join(f"  {c}::{n} -- returned by {sorted(w)[0]}" for (c, n), w in sorted(missing.items())),
        )
        stale = sorted(k for k in api.ERRORS_NOT_YET_LISTED if k in listed or k not in api.door_errors(B.shown))
        self.assertFalse(stale, f"ERRORS_NOT_YET_LISTED holds types that no longer need it: {stale}")

    def test_hidden_items_docs_build_without_warnings(self):
        warned = {c: n for c, n in B.hidden_warnings.items() if n}
        self.assertFalse(warned, f"warnings in the build with hidden items (its output is above): {warned}")

    def test_the_changelog_names_no_hidden_item_outside_a_withdrawal(self):
        named = api.changelog_hidden_names(B.shown, B.hidden, api.CHANGELOG.read_text(encoding="utf-8"))
        self.assertFalse(
            named,
            f"CHANGELOG's Unreleased names hidden items outside a `Hidden:` list: {named} -- name what the "
            "facade shows, or list the withdrawn name after `Hidden:` in the entry that withdraws it",
        )


if __name__ == "__main__":
    unittest.main()
