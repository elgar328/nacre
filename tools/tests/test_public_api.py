"""`public_api.py`'s reader on hand-written rustdoc JSON: the walk, the declaration, the closure, the
reach, one path, the errors, the prelude, the changelog, the docs and the tests they may not name."""
import types
import unittest

import public_api as api


def crate(name, items, root, paths=None, external=None):
    """A rustdoc JSON document in the layout `api.FORMAT_VERSION` names."""
    return api.Crate(name, {
        "format_version": api.FORMAT_VERSION,
        "root": root,
        "index": {str(k): v for k, v in items.items()},
        "paths": {str(k): v for k, v in (paths or {}).items()},
        "external_crates": {str(k): {"name": v} for k, v in (external or {}).items()},
    })


def module(name, items):
    return {"name": name, "inner": {"module": {"items": items}}}


def use(source, name, id_, glob=False):
    return {"name": None, "inner": {"use": {"source": source, "name": name, "id": id_, "is_glob": glob}}}


def ty(id_, path, args=None):
    return {"resolved_path": {"path": path, "id": id_, "args": args}}


def trait_path(id_, path, args=None):
    return {"path": path, "id": id_, "args": args}


def function(name, output=None, inputs=(), generics=None):
    return {"name": name, "inner": {"function": {"sig": {"inputs": list(inputs), "output": output},
                                                 "generics": generics or {"params": [], "where_predicates": []}}}}


def bounded_by(trait):
    """Generics with one type parameter `T: trait`."""
    return {"params": [{"name": "T", "kind": {"type": {"bounds": [{"trait_bound": {
        "trait": trait, "generic_params": [], "modifier": "none"}}], "default": None, "is_synthetic": False}}}],
        "where_predicates": []}


def struct(name, impls=(), fields=()):
    return {"name": name, "inner": {"struct": {"kind": {"plain": {"fields": list(fields)}}, "impls": list(impls)}}}


def field(name, type_):
    return {"name": name, "inner": {"struct_field": type_}}


def impl(items, trait=None, for_=None, synthetic=False, blanket=None):
    return {"name": None, "inner": {"impl": {"items": list(items), "trait": trait, "for": for_ or {"generic": "T"},
                                             "generics": {}, "is_synthetic": synthetic, "blanket_impl": blanket}}}


def result_of(err):
    return {"resolved_path": {"path": "Result", "id": 900, "args": {"angle_bracketed": {"args": [
        {"type": {"tuple": []}}, {"type": err}]}}}}


STD_PATHS = {900: {"crate_id": 1, "path": ["core", "result", "Result"], "kind": "enum"}}
CLONE = {950: {"crate_id": 1, "path": ["core", "clone", "Clone"], "kind": "trait"},
         951: {"crate_id": 1, "path": ["core", "marker", "Send"], "kind": "trait"},
         952: {"crate_id": 1, "path": ["core", "convert", "From"], "kind": "trait"},
         953: {"crate_id": 1, "path": ["core", "ops", "arith", "Mul"], "kind": "trait"}}


def facade_surface(crates, shown):
    """A surface over a facade whose root re-exports each crate `shown` names (`pub use nacre_exact as
    exact`) and then holds `root_items`' ids `root_ids`."""
    def make(root_items=None, root_ids=(), root_paths=None, root_external=None):
        items = {0: module("nacre", [])}
        paths, external = {}, {}
        for i, name in enumerate(shown, start=1):
            items[0]["inner"]["module"]["items"].append(i)
            items[i] = use(name, name.removeprefix("nacre_"), 100 + i)
            paths[100 + i] = {"crate_id": 10 + i, "path": [name], "kind": "module"}
            external[10 + i] = name
        items.update(root_items or {})
        items[0]["inner"]["module"]["items"] += list(root_ids)
        paths.update(root_paths or {})
        external.update(root_external or {})
        return api.Surface({**crates, "nacre": crate("nacre", items, 0, paths=paths, external=external)})
    return make


def surface(exact, **root):
    """A surface over a facade that shows `exact` alone (its crate id in the facade is 11)."""
    return facade_surface({"nacre_exact": exact}, ["nacre_exact"])(**root)


class Walk(unittest.TestCase):
    def test_globs_modules_methods_and_variants_are_reached_and_hidden_ones_are_not(self):
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [1, 2, 3]),
            1: use("inner", "inner", 10, glob=True),
            10: module("inner", [11]),
            11: struct("Rat", impls=[12]),
            12: impl([13]),
            13: function("as_f64"),
            2: {"name": "quad", "inner": {"module": {"items": [20]}}},
            20: {"name": "QuadRoot", "inner": {"enum": {"variants": [21], "impls": []}}},
            21: {"name": "Lo", "inner": {"variant": {"kind": "plain"}}},
            # A use whose target the build left out (a hidden item): nothing is reached.
            3: use("inner::Hidden", "Hidden", 99),
        }, 0)
        s = surface(exact)
        self.assertEqual(s.lines("exact"), [
            "enum exact::quad::QuadRoot", "function exact::Rat::as_f64", "module exact::quad",
            "struct exact::Rat", "variant exact::quad::QuadRoot::Lo",
        ])
        self.assertEqual(s.lines("root"), ["module exact"])

    def test_a_sibling_layers_item_is_reached_through_its_reexport(self):
        judge = crate("nacre_judge", {0: module("nacre_judge", []), 5: struct("Decision")}, 0,
                      paths={5: {"crate_id": 0, "path": ["nacre_judge", "kernel", "Decision"], "kind": "struct"}})
        ops = crate("nacre_ops", {0: module("nacre_ops", [1]), 1: use("nacre_judge::Decision", "Decision", 77)}, 0,
                    paths={77: {"crate_id": 3, "path": ["nacre_judge", "kernel", "Decision"], "kind": "struct"}},
                    external={3: "nacre_judge"})
        s = facade_surface({"nacre_ops": ops, "nacre_judge": judge}, ["nacre_ops"])()
        # The facade has no module for judge: the item's home is the one path that reaches it.
        self.assertEqual(s.lines("ops"), ["struct ops::Decision"])
        self.assertEqual(s.owners[("nacre_judge", "5")], "ops::Decision")


class Declaration(unittest.TestCase):
    def test_an_item_is_declared_at_its_home_and_every_other_path_is_a_use_line(self):
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [1, 3]),
            1: module("mag", [2]),
            2: struct("Mag", impls=[4]),
            3: use("mag::Mag", "Mag", 2),
            4: impl([5]),
            5: function("upper_f64"),
        }, 0)
        self.assertEqual(surface(exact).lines("exact"), [
            "function exact::Mag::upper_f64", "module exact::mag", "struct exact::Mag",
            "use exact::mag::Mag = exact::Mag",
        ])

    def test_the_home_is_under_the_defining_crates_module_and_the_prelude_and_root_names_are_use_lines(self):
        exact = crate("nacre_exact", {0: module("nacre_exact", [1]), 1: struct("Rat")}, 0,
                      paths={1: {"crate_id": 0, "path": ["nacre_exact", "Rat"], "kind": "struct"}})
        rat = {"crate_id": 11, "path": ["nacre_exact", "Rat"], "kind": "struct"}
        s = surface(exact, root_items={
            50: module("prelude", [51]),
            51: use("nacre_exact::Rat", "Rat", 60),
            # A flat re-export at the root: design's 「파사드」 has none, and a root name is declared.
            52: use("nacre_exact::Rat", "Rat", 60),
        }, root_ids=[50, 52], root_paths={60: rat})
        self.assertEqual(s.lines("exact"), ["struct exact::Rat"])
        self.assertEqual(s.lines("prelude"), ["use prelude::Rat = exact::Rat"])
        self.assertEqual(s.lines("root"), ["module exact", "module prelude", "use Rat = exact::Rat"])

    def test_fields_are_members(self):
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [1, 4]),
            1: struct("P", fields=[2, 3]),
            2: field("x", {"primitive": "f64"}),
            3: field("y", {"primitive": "f64"}),
            4: {"name": "Shape", "inner": {"enum": {"variants": [5], "impls": []}}},
            5: {"name": "Disk", "inner": {"variant": {"kind": {"struct": {"fields": [6]}}}}},
            6: field("r", {"primitive": "f64"}),
        }, 0)
        self.assertEqual(surface(exact).lines("exact"), [
            "enum exact::Shape", "struct exact::P", "struct_field exact::P::x", "struct_field exact::P::y",
            "struct_field exact::Shape::Disk::r", "variant exact::Shape::Disk",
        ])

    def test_a_written_trait_impl_is_declared_once_with_the_type_it_is_for(self):
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [1, 2]),
            1: struct("Rat", impls=[3, 4, 5, 6, 7]),
            2: struct("BigRat", impls=[6]),
            3: impl([], trait=trait_path(950, "Clone"), for_=ty(1, "Rat")),
            # An auto trait and a blanket impl follow from types: not declared.
            4: impl([], trait=trait_path(951, "Send"), for_=ty(1, "Rat"), synthetic=True),
            5: impl([], trait=trait_path(952, "From"), for_=ty(1, "Rat"), blanket={"generic": "T"}),
            # Listed under `Rat` too (it names it), declared with `BigRat`.
            6: impl([], trait=trait_path(952, "From", {"angle_bracketed": {"args": [{"type": ty(1, "Rat")}]}}),
                    for_=ty(2, "BigRat")),
            # Its `for` is no facade item: declared with the item that lists it.
            7: impl([], trait=trait_path(953, "Mul", {"angle_bracketed": {"args": [{"type": ty(1, "Rat")}]}}),
                    for_={"primitive": "f64"}),
        }, 0, paths=CLONE, external={1: "core"})
        self.assertEqual(surface(exact).lines("exact"), [
            "impl Clone for exact::Rat", "impl From<exact::Rat> for exact::BigRat",
            "impl Mul<exact::Rat> for f64", "struct exact::BigRat", "struct exact::Rat",
        ])

    def test_an_impl_goes_to_the_file_of_the_type_it_is_for_when_its_listers_live_apart(self):
        # judge has no facade module: `A` is reached as `ops::A`, `B` only as `prelude::B`, and
        # both list `impl From<A> for B`.
        judge = crate("nacre_judge", {
            0: module("nacre_judge", []),
            5: struct("A", impls=[7]),
            6: struct("B", impls=[7]),
            7: impl([], trait=trait_path(952, "From", {"angle_bracketed": {"args": [{"type": ty(5, "A")}]}}),
                    for_=ty(6, "B")),
        }, 0, paths={5: {"crate_id": 0, "path": ["nacre_judge", "A"], "kind": "struct"},
                     6: {"crate_id": 0, "path": ["nacre_judge", "B"], "kind": "struct"}, **CLONE},
            external={1: "core"})
        ops = crate("nacre_ops", {0: module("nacre_ops", [1]), 1: use("nacre_judge::A", "A", 77)}, 0,
                    paths={77: {"crate_id": 3, "path": ["nacre_judge", "A"], "kind": "struct"}},
                    external={3: "nacre_judge"})
        s = facade_surface({"nacre_ops": ops, "nacre_judge": judge}, ["nacre_ops"])(
            root_items={50: module("prelude", [51]), 51: use("nacre_judge::B", "B", 60)}, root_ids=[50],
            root_paths={60: {"crate_id": 3, "path": ["nacre_judge", "B"], "kind": "struct"}},
            root_external={3: "nacre_judge"})
        self.assertEqual(s.lines("ops"), ["struct ops::A"])
        self.assertEqual(s.lines("prelude"), ["impl From<ops::A> for prelude::B", "struct prelude::B"])

    def test_another_crates_item_crate_and_glob_are_declared_and_count_as_shown(self):
        paths = {60: {"crate_id": 4, "path": ["num_integer", "Integer"], "kind": "trait"},
                 61: {"crate_id": 5, "path": ["num_bigint"], "kind": "module"},
                 62: {"crate_id": 6, "path": ["extra"], "kind": "module"},
                 63: {"crate_id": 6, "path": ["extra", "Thing"], "kind": "struct"}}
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [1, 2, 3, 4]),
            1: use("num_integer::Integer", "Integer", 60),
            2: use("num_bigint", "num_bigint", 61),
            3: use("extra", "extra", 62, glob=True),
            4: function("door", output=ty(60, "Integer"), inputs=[["t", ty(63, "Thing")]]),
        }, 0, paths=paths, external={4: "num_integer", 5: "num_bigint", 6: "extra"})
        s = surface(exact)
        self.assertEqual(s.lines("exact"), [
            "function exact::door", "use exact::* = extra::*", "use exact::Integer = num_integer::Integer",
            "use exact::num_bigint = num_bigint",
        ])
        self.assertEqual(api.closure_violations(s), [])


class Closure(unittest.TestCase):
    def exact(self, output, paths=None, external=None):
        return crate("nacre_exact", {
            0: module("nacre_exact", [1, 2]),
            1: function("door", output=output),
            2: struct("Rat"),
        }, 0, paths=paths, external=external)

    def test_a_visible_type_and_a_std_type_are_fine(self):
        self.assertEqual(api.closure_violations(surface(self.exact(ty(2, "Rat")))), [])
        self.assertEqual(api.closure_violations(surface(self.exact(result_of(ty(2, "Rat")), paths=STD_PATHS,
                                                                   external={1: "core"}))), [])

    def test_a_hidden_type_in_a_visible_signature_is_named(self):
        self.assertEqual(api.closure_violations(surface(self.exact(ty(55, "Hidden")))),
                         [("exact::door", "Hidden (hidden or private)")])

    def test_a_crate_no_layer_reexports_is_named_and_a_reexported_one_is_not(self):
        paths = {60: {"crate_id": 4, "path": ["num_bigint", "BigInt"], "kind": "struct"},
                 61: {"crate_id": 4, "path": ["num_bigint"], "kind": "module"}}
        bad = api.closure_violations(surface(self.exact(ty(60, "BigInt"), paths=paths, external={4: "num_bigint"})))
        self.assertEqual(bad, [("exact::door", "BigInt (crate `num_bigint` is not re-exported)")])
        exact = self.exact(ty(60, "BigInt"), paths=paths, external={4: "num_bigint"})
        exact.index["0"]["inner"]["module"]["items"].append(3)
        exact.index["3"] = use("num_bigint", "num_bigint", 61)
        reexported = surface(exact)
        self.assertEqual(api.closure_violations(reexported), [])
        self.assertIn("use exact::num_bigint = num_bigint", reexported.lines("exact"))

    def test_a_trait_impl_of_a_visible_type_is_read_and_a_synthetic_one_is_not(self):
        # rustdoc leaves out an impl that names a hidden item; one naming another crate's type stays.
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [2]),
            2: struct("WorldFail", impls=[3, 4]),
            3: impl([], trait=trait_path(952, "From", {"angle_bracketed": {"args": [{"type": ty(60, "BigInt")}]}})),
            4: impl([], trait=trait_path(951, "Send"), synthetic=True),
        }, 0, paths={**CLONE, 60: {"crate_id": 4, "path": ["num_bigint", "BigInt"], "kind": "struct"}},
            external={1: "core", 4: "num_bigint"})
        self.assertEqual(api.closure_violations(surface(exact)),
                         [("exact::WorldFail", "BigInt (crate `num_bigint` is not re-exported)")])

    def test_a_hidden_trait_a_visible_signature_is_bounded_by_is_named(self):
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [1]),
            1: function("door", generics=bounded_by(trait_path(55, "Hidden"))),
        }, 0)
        self.assertEqual(api.closure_violations(surface(exact)), [("exact::door", "Hidden (hidden or private)")])

    def test_an_impl_of_a_trait_of_a_crate_no_layer_reexports_is_named(self):
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [2]),
            2: struct("Rat", impls=[3]),
            3: impl([], trait=trait_path(70, "Zero"), for_=ty(2, "Rat")),
        }, 0, paths={70: {"crate_id": 5, "path": ["num_traits", "Zero"], "kind": "trait"}}, external={5: "num_traits"})
        self.assertEqual(api.closure_violations(surface(exact)),
                         [("exact::Rat", "Zero (crate `num_traits` is not re-exported)")])


def exact_with(top, items, paths=None, external=None):
    """`nacre_exact` whose root module holds `top` (the visible items) over `items`."""
    return crate("nacre_exact", {0: module("nacre_exact", list(top)), **items}, 0, paths=paths, external=external)


class Reach(unittest.TestCase):
    def test_what_a_door_names_and_its_fields_name_is_reached_and_what_only_a_hidden_door_names_is_not(self):
        exact = exact_with([1, 2, 4, 5], {
            1: function("door", output=ty(2, "Rat")),
            2: struct("Rat", fields=[3]),
            3: field("den", ty(5, "Den")),
            4: struct("Orphan"),
            5: struct("Den"),
            6: function("hidden", output=ty(4, "Orphan")),
        })
        self.assertEqual(api.unreached(surface(exact)), ["exact::Orphan"])

    def test_a_type_only_its_own_associated_function_names_is_not_reached(self):
        exact = exact_with([2], {
            2: struct("Made", impls=[3]),
            3: impl([4], for_=ty(2, "Made")),
            4: function("new", output=ty(2, "Made")),
        })
        self.assertEqual(api.unreached(surface(exact)), ["exact", "exact::Made"])

    def test_an_alias_is_reached_with_the_item_its_type_heads(self):
        alias = {"name": "Short", "inner": {"type_alias": {"type": ty(2, "Rat"), "generics": {}}}}
        named = exact_with([1, 2, 3], {1: function("door", output=ty(2, "Rat")), 2: struct("Rat"), 3: alias})
        self.assertEqual(api.unreached(surface(named)), [])
        unnamed = exact_with([2, 3], {2: struct("Rat"), 3: alias})
        self.assertEqual(api.unreached(surface(unnamed)), ["exact", "exact::Rat", "exact::Short"])

    def test_another_crates_reexport_is_reached_when_a_reached_item_names_something_under_it(self):
        paths = {60: {"crate_id": 4, "path": ["num_bigint", "BigInt"], "kind": "struct"},
                 61: {"crate_id": 4, "path": ["num_bigint"], "kind": "module"}}
        named = exact_with([1, 3], {
            1: function("door", output=ty(60, "BigInt")),
            3: use("num_bigint", "num_bigint", 61),
        }, paths=paths, external={4: "num_bigint"})
        self.assertEqual(api.unreached(surface(named)), [])
        unnamed = exact_with([1, 2, 3], {
            1: function("door", output=ty(2, "Rat")),
            2: struct("Rat"),
            3: use("num_bigint", "num_bigint", 61),
        }, paths=paths, external={4: "num_bigint"})
        self.assertEqual(api.unreached(surface(unnamed)), ["exact::num_bigint"])

    def test_a_module_is_reached_when_a_path_of_something_reached_lies_under_it(self):
        paths = {60: {"crate_id": 4, "path": ["num_bigint", "BigInt"], "kind": "struct"},
                 61: {"crate_id": 4, "path": ["num_bigint"], "kind": "module"}}
        exact = exact_with([1, 2, 3, 4, 5, 6, 10], {
            1: function("door", output=ty(2, "Rat")),
            2: struct("Rat"),
            3: module("empty", []),
            4: module("again", [7]),
            5: module("big", [8]),
            6: module("outer", [9]),
            7: use("Rat", "Rat", 2),
            8: use("num_bigint", "num_bigint", 61),
            9: module("inner", []),
            10: function("big_door", output=ty(60, "BigInt")),
        }, paths=paths, external={4: "num_bigint"})
        self.assertEqual(api.unreached(surface(exact)), ["exact::empty", "exact::outer", "exact::outer::inner"])


class OnePath(unittest.TestCase):
    def test_a_public_module_that_repeats_its_parents_reexport_is_one_finding(self):
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [1, 3]),
            1: module("mag", [2]),
            2: struct("Mag", impls=[4]),
            3: use("mag::Mag", "Mag", 2),
            4: impl([5]),
            5: function("upper_f64"),
        }, 0)
        # `upper_f64` has two paths too: its parent's second path is the one finding.
        self.assertEqual(api.second_paths(surface(exact)), [["exact::Mag", "exact::mag::Mag"]])

    def test_a_glob_of_an_enums_variants_beside_the_enum_is_a_second_path(self):
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [1, 3]),
            1: {"name": "Shape", "inner": {"enum": {"variants": [2], "impls": []}}},
            2: {"name": "Disk", "inner": {"variant": {"kind": "plain"}}},
            3: use("Shape", "Shape", 1, glob=True),
        }, 0)
        self.assertEqual(api.second_paths(surface(exact)), [["exact::Disk", "exact::Shape::Disk"]])

    def test_a_crate_reexported_twice_in_one_module_is_a_second_path(self):
        paths = {61: {"crate_id": 4, "path": ["num_bigint"], "kind": "module"}}
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [1, 2]),
            1: use("num_bigint", "num_bigint", 61),
            2: use("num_bigint", "bigint", 61),
        }, 0, paths=paths, external={4: "num_bigint"})
        self.assertEqual(api.second_paths(surface(exact)), [["exact::bigint", "exact::num_bigint"]])

    def test_the_prelude_and_a_root_name_are_paths_in_other_modules(self):
        exact = crate("nacre_exact", {0: module("nacre_exact", [1]), 1: struct("Rat")}, 0,
                      paths={1: {"crate_id": 0, "path": ["nacre_exact", "Rat"], "kind": "struct"}})
        rat = {"crate_id": 11, "path": ["nacre_exact", "Rat"], "kind": "struct"}
        s = surface(exact, root_items={
            50: module("prelude", [51]),
            51: use("nacre_exact::Rat", "Rat", 60),
            52: use("nacre_exact::Rat", "Rat", 60),
        }, root_ids=[50, 52], root_paths={60: rat})
        self.assertEqual(api.second_paths(s), [])

    def test_a_layer_reexporting_a_lower_layers_item_is_a_path_in_another_module(self):
        exact = crate("nacre_exact", {0: module("nacre_exact", [1]), 1: struct("Rat")}, 0,
                      paths={1: {"crate_id": 0, "path": ["nacre_exact", "Rat"], "kind": "struct"}})
        topo = crate("nacre_topo", {0: module("nacre_topo", [1]), 1: use("nacre_exact::Rat", "Rat", 77)}, 0,
                     paths={77: {"crate_id": 3, "path": ["nacre_exact", "Rat"], "kind": "struct"}},
                     external={3: "nacre_exact"})
        s = facade_surface({"nacre_exact": exact, "nacre_topo": topo}, ["nacre_exact", "nacre_topo"])()
        self.assertEqual(sorted(s.reached[("nacre_exact", "1")]), ["exact::Rat", "topo::Rat"])
        self.assertEqual(api.second_paths(s), [])


class Errors(unittest.TestCase):
    def test_a_doors_err_type_is_found_by_identity(self):
        exact = crate("nacre_exact", {
            0: module("nacre_exact", [1, 2]),
            1: function("door", output=result_of(ty(2, "Carry"))),
            2: struct("Carry"),
        }, 0, paths=STD_PATHS, external={1: "core"})
        self.assertEqual(api.door_errors(surface(exact)), {("nacre_exact", "Carry"): ["exact::door"]})

    def test_a_commented_out_check_is_not_in_the_error_list(self):
        text = ("fn every_error_type_is_a_std_error() {\n"
                "    is_error::<nacre::ops::OpError>();\n"
                "    // is_error::<nacre::ops::BoolError>();\n"
                "    /* is_error::<nacre::topo::WorldFail>();\n"
                "       is_error::<nacre::step::StepError>(); */\n"
                "}\n"
                "fn after() { is_error::<nacre::store::Gone>(); }\n")
        self.assertEqual(api.error_list_paths(text), ["ops::OpError"])


class Docs(unittest.TestCase):
    @staticmethod
    def exact(private):
        """`door` links the hidden `sqrt_rat`, the visible `visible_fn`, the method `Model::cache` (a
        private field shares its path), the private `sample_curve`, judge's `coincidence_for` and the private module `boolean`, and
        names a hidden member, a private function, module and path, a judge path, a test and the
        visible function `boolean`. The private module `boolean` and the private field `cache` share
        a visible path and name `sample_curve` in their own docs, which are not read.
        `visible_fn` names `sqrt_rat`, the hidden member's bare name `n` and the private type `Chart`."""
        door = function("door")
        door["docs"] = ("Calls [`helper`](sqrt_rat), [`visible_fn`], [`Model::cache`] and [`sample_curve`], "
                        "see `Mag::n`, `model`, `polygon::pinch`, `nacre_judge::WideFrame`, `a_test_name` "
                        "and `boolean`; [`coincidence_for`](nacre_judge::coincidence_for), [the module](self::boolean).")
        door["links"] = {"sqrt_rat": 2, "`visible_fn`": 4, "`Model::cache`": 13, "`sample_curve`": 9,
                         "nacre_judge::coincidence_for": 50, "self::boolean": 7}
        visible_fn = function("visible_fn")
        visible_fn["docs"] = "Faster than `sqrt_rat`, for any `n`; see `Chart`."
        boolean_mod = module("boolean", [])
        boolean_mod["docs"] = "Runs `sample_curve`."
        cache_field = field("cache", {"primitive": "u32"})
        cache_field["docs"] = "Filled by `sample_curve`."
        items = {0: module("nacre_exact", [1, 3, 4, 8, 20] + ([2, 7, 9, 10, 14, 15] if private else [])),
                 1: door, 3: struct("Mag", impls=[5]), 5: impl([6] if private else []), 4: visible_fn,
                 8: function("boolean"), 20: struct("Model", impls=[12], fields=[11] if private else []),
                 12: impl([13]), 13: function("cache")}
        if private:
            items.update({2: function("sqrt_rat"), 6: function("n"), 7: boolean_mod, 9: function("sample_curve"),
                          10: module("model", []), 11: cache_field, 14: struct("Chart"),
                          15: module("polygon", [16]), 16: function("pinch")})
        return crate("nacre_exact", items, 0,
                     paths={50: {"crate_id": 3, "path": ["nacre_judge", "coincidence_for"], "kind": "function"}},
                     external={3: "nacre_judge"})

    @staticmethod
    def surfaces(exact_shown, exact_private):
        judge = crate("nacre_judge", {0: module("nacre_judge", [5]), 5: function("coincidence_for")}, 0,
                      paths={5: {"crate_id": 0, "path": ["nacre_judge", "coincidence_for"], "kind": "function"}})
        make = lambda exact: facade_surface({"nacre_exact": exact, "nacre_judge": judge}, ["nacre_exact"])()
        return make(exact_shown), make(exact_private)

    def test_what_the_facade_does_not_show_is_named_and_words_members_and_shown_names_are_not(self):
        shown, private = self.surfaces(self.exact(False), self.exact(True))
        named, read, unread = api.doc_unshown_names(shown, private, {"a_test_name"})
        self.assertEqual(named, [
            ("exact::door", "Mag::n"), ("exact::door", "a_test_name"), ("exact::door", "nacre_judge::WideFrame"),
            ("exact::door", "nacre_judge::coincidence_for"), ("exact::door", "polygon::pinch"),
            ("exact::door", "sample_curve"), ("exact::door", "self::boolean"), ("exact::door", "sqrt_rat"),
            ("exact::visible_fn", "Chart"), ("exact::visible_fn", "sqrt_rat"),
        ])
        self.assertEqual(unread, [])

    def test_a_crate_in_either_spelling_and_paths_inside_a_span_are_read(self):
        exact = self.exact(True)
        exact.index["1"]["docs"] = ("Judged in `nacre-judge` (`nacre-judge::coincidence_for`), built on `nacre-exact` "
                                    "and `nacre_exact::visible_fn`, along the `x-axis`; returns "
                                    "`Result<(), polygon::pinch>`; see `tests/a.rs`, `crates/x/src/b.rs` and "
                                    "design 「파사드」, not `Cargo.toml` or `examples/plate.rs`.")
        exact.index["1"]["links"] = {}
        named, _read, _unread = api.doc_unshown_names(*self.surfaces(self.exact(False), exact))
        self.assertEqual([n for w, n in named if w == "exact::door"], [
            "crates/x/src/b.rs", "nacre-judge", "nacre-judge::coincidence_for", "nacre_exact::visible_fn",
            "polygon::pinch", "tests/a.rs", "「파사드」",
        ])

    def test_a_displayed_path_is_one_a_facade_user_can_write(self):
        exact = self.exact(True)
        exact.index["1"]["docs"] = ("See [`nacre::exact::visible_fn`](nacre_exact::visible_fn), "
                                    "`exact::visible_fn`, `crate::visible_fn`, `super::visible_fn`, "
                                    "`Self::visible_fn`, `self` and `nacre-exact`.")
        exact.index["1"]["links"] = {}
        named, _read, _unread = api.doc_unshown_names(*self.surfaces(self.exact(False), exact))
        self.assertEqual([n for w, n in named if w == "exact::door"],
                         ["crate::visible_fn", "super::visible_fn"])

    def test_a_visible_item_the_private_build_lacks_is_unread(self):
        shown = self.exact(False)
        shown.index["17"] = {**function("only_shown"), "docs": "A door."}
        shown.index["0"]["inner"]["module"]["items"].append(17)
        self.assertEqual(api.doc_unshown_names(*self.surfaces(shown, self.exact(True)))[2], ["exact::only_shown"])

    def test_a_test_is_a_function_under_test_and_a_helper_beside_it_is_not(self):
        text = ('#[test]\n#[ignore = "slow [x]"]\nfn a_slow_test() {}\n\nfn d(x: f64) -> f64 { x }\n'
                '#[test]\npub fn second() {}\n')
        self.assertEqual(api.test_fn_names([text]), {"a_slow_test", "second"})


def entries(*paths):
    return types.SimpleNamespace(entries={p: ("function", "c", "0") for p in paths})


class Changelog(unittest.TestCase):
    SHOWN = entries("exact", "exact::Rat", "exact::Rat::as_f64", "topo", "topo::Model", "topo::Model::vertex",
                    "topo::Vertex", "topo::Vertex::Pierce", "geom", "geom::Ellipse", "geom::Ellipse::area")
    HIDDEN = entries(*SHOWN.entries, "exact::sqrt_rat", "topo::Model::push_vertex", "topo::EdgeDecline",
                     "topo::EdgeDecline::Degenerate", "geom::Ellipse::pace_over", "exact::quad::Hidden::area",
                     "exact::quad::Hidden::root")

    def named(self, unreleased, released=""):
        text = f"# Changelog\n\n## [Unreleased]\n\n{unreleased}\n\n## [0.0.1]\n\n{released}\n"
        return api.changelog_hidden_names(self.SHOWN, self.HIDDEN, text)

    def test_a_hidden_path_is_named_in_any_section_and_a_visible_one_is_not(self):
        self.assertEqual(self.named("### Added\n\n- `exact::Rat::as_f64` and `exact::sqrt_rat`.\n\n"
                                    "### Changed\n\n- `nacre::topo::Model::push_vertex` and `topo::Model::vertex`."),
                         ["exact::sqrt_rat", "nacre::topo::Model::push_vertex"])

    def test_a_short_span_is_any_path_it_ends_and_one_that_is_also_visible_is_not_named(self):
        # `area` ends a hidden path and a visible one; `pace_over` only a hidden one.
        self.assertEqual(self.named("### Changed\n\n- its methods (`area`, `pace_over`, `Ellipse::pace_over`)."),
                         ["Ellipse::pace_over", "pace_over"])

    def test_a_gone_name_under_a_hidden_item_is_named(self):
        self.assertEqual(self.named("### Removed\n\n- `topo::EdgeDecline::Oblique` and `EdgeDecline::Gone`."),
                         ["EdgeDecline::Gone", "topo::EdgeDecline::Oblique"])

    def test_the_withdrawal_list_after_hidden_and_other_releases_are_not_read(self):
        self.assertEqual(self.named("### Changed\n\n- **Breaking:** plumbing is hidden. Hidden: "
                                    "`topo::Model::push_vertex` and `sqrt_rat`.",
                                    released="### Added\n\n- `exact::sqrt_rat`."), [])

    def test_a_short_span_qualified_by_a_visible_item_is_not_named(self):
        # `root` alone can only be the hidden `Hidden::root`; `Pierce::root` ends no hidden path.
        self.assertEqual(self.named("### Removed\n\n- `root`, and `Pierce::root`."), ["root"])

    def test_a_name_ending_in_hidden_does_not_start_the_withdrawal_list(self):
        self.assertEqual(self.named("### Removed\n\n- `topo::EdgeHidden::gone` and `sqrt_rat`."), ["sqrt_rat"])

    def test_a_call_or_generic_span_names_its_path_and_paths_inside_it_are_read(self):
        self.assertEqual(self.named("### Changed\n\n- `sqrt_rat(x)`, `EdgeDecline<T>` and "
                                    "`Result<(), topo::Model::push_vertex>`."),
                         ["EdgeDecline", "sqrt_rat", "topo::Model::push_vertex"])

    def test_a_hidden_list_outside_a_breaking_changed_entry_is_read(self):
        self.assertEqual(self.named("### Added\n\n- a door. Hidden: `sqrt_rat`.\n\n"
                                    "### Changed\n\n- plumbing. Hidden: `topo::Model::push_vertex`."),
                         ["sqrt_rat", "topo::Model::push_vertex"])

    def test_a_repository_file_and_a_design_section_are_named(self):
        self.assertEqual(self.named("### Added\n\n- see `tests/a.rs` and design 「파사드」, not `Cargo.toml` "
                                    "or `examples/plate.rs`."),
                         ["tests/a.rs", "「파사드」"])


if __name__ == "__main__":
    unittest.main()


class Prelude(unittest.TestCase):
    def test_a_type_an_operation_holds_or_a_handle_names_needs_a_prelude_path_and_what_a_handle_points_at_does_not(self):
        def handle_of(id_, name):
            return ty(3, "Handle", {"angle_bracketed": {"args": [{"type": ty(id_, name)}], "constraints": []}})

        def enum(name, variants):
            return {"name": name, "inner": {"enum": {"variants": variants, "impls": []}}}

        def variant(name, fields):
            return {"name": name, "inner": {"variant": {"kind": {"struct": {"fields": fields}}}}}

        names = {1: "Operation", 2: "Def", 3: "Handle", 4: "Solid", 5: "Vertex", 6: "Shell"}
        ops = crate("nacre_ops", {
            0: module("nacre_ops", list(names)),
            1: enum("Operation", [10, 12]),
            10: variant("DatumPlane", [11]),
            11: field("def", ty(2, "Def")),
            12: variant("Copy", [13]),
            13: field("solid", handle_of(4, "Solid")),
            2: enum("Def", [20]),
            20: variant("Through", [21]),
            21: field("vertices", {"array": {"type": handle_of(5, "Vertex"), "len": "3"}}),
            3: struct("Handle"),
            # A stored item's fields: what a handle points at, never built by an operation.
            4: struct("Solid", fields=[40]),
            40: field("outer", ty(6, "Shell")),
            5: struct("Vertex"),
            6: struct("Shell"),
        }, 0, paths={k: {"crate_id": 0, "path": ["nacre_ops", n], "kind": "struct"} for k, n in names.items()})
        in_prelude = {1: "Operation", 2: "Def", 3: "Handle", 4: "Solid"}
        s = facade_surface({"nacre_ops": ops}, ["nacre_ops"])(
            root_items={50: module("prelude", [51 + i for i in range(len(in_prelude))]),
                        **{51 + i: use(f"nacre_ops::{n}", n, 60 + k) for i, (k, n) in enumerate(in_prelude.items())}},
            root_ids=[50],
            root_paths={60 + k: {"crate_id": 11, "path": ["nacre_ops", n], "kind": "struct"} for k, n in in_prelude.items()},
        )
        self.assertEqual(api.prelude_gaps(s), [("ops::Vertex", "ops::Operation::DatumPlane::def::Through::vertices")])
