#!/usr/bin/env python3
"""What the `nacre` facade promises: what a walk from its root reaches that is not `#[doc(hidden)]`.

The facade re-exports every layer whole (`pub use nacre_exact as exact`), and a layer marks an item
`pub` so a sibling layer can call it; design's 「파사드 `nacre`」 section says which items are the
promise and which are plumbing between layers, and plumbing carries `#[doc(hidden)]` where it is
defined. The facade's own rustdoc JSON holds a `use` item where it shows a layer, not the layer's
items, so this tool builds the rustdoc JSON of every published workspace library itself
(`cargo +nightly rustdoc --output-format json`, under `target/public-api/`), three times -- as
published, with `--document-hidden-items`, and with private items too (`--check` alone) -- and walks
from the facade's root through its `use` items, globs and re-exports of a sibling's items included.
The facade's `lib.rs` is the one statement of which layers it shows and what `prelude` holds.

What it reads (the checks are `public_api_checks.py`, a `unittest` module, one test per check):
    the promise      what the source makes visible: every item, member (variant, field, method,
                     associated item) and re-export, and every trait impl the source writes (a
                     `derive` or an `impl` block -- not an auto trait or a blanket impl, which
                     follow from types). One item is declared once, at its home -- the shortest
                     path under the facade module of the crate that defines it, the first in
                     order on a tie -- with its members; every other path to it is a line
                     `use <path> = <home>`, and a re-export of another crate's name is
                     `use <path> = <its path>`. A line goes to `tools/public-api/<first segment>.txt`,
                     a root name (`module exact`) to `root.txt`. Those files are the declaration,
                     so a new `pub` name or impl is red until it is hidden or written there
                     (`--update` writes them). Signatures are outside it: a field's type, an
                     impl's bounds (`Handle<T>`'s hand-written impls that ask nothing of `T`) and
                     the auto traits that follow from them change no line here.
    closure          no visible signature, field, variant or impl names a hidden item, a sibling's
                     item the facade does not show, or a type of a crate no layer re-exports (an
                     impl naming a hidden item rustdoc leaves out itself, so none is read here)
    reached          every visible item is reached from a door -- a module-level function,
                     constant, static or macro -- through what it and every reached item name and
                     their members; an alias is reached with the item its type heads, a re-export
                     of another crate's name when a reached item names something under it, and a
                     module when a path of something reached lies under it (a module's path is a
                     promise too, so one that holds nothing reached is hidden)
    one path         within one facade module (a layer's or `prelude`), an item has one path and a
                     re-export of another crate's name one too: a second path in the same module --
                     a public module that repeats what its parent re-exports, or a glob of an
                     enum's variants beside the enum -- is red; a path in another module (`prelude`,
                     a layer re-exporting a lower layer's item) is the design's
    errors           every visible door's `Err` type is in `crates/nacre/tests/facade.rs`'s
                     `every_error_type_is_a_std_error` list, which locks the `Error` bound on stable
    hidden docs      the build with hidden items warns about nothing: no other doc build renders
                     a hidden item's doc, so its broken links are seen only here
    changelog        no entry of `CHANGELOG.md`'s Unreleased names what the facade does not show --
                     a hidden item, a repository file, a design section -- except after `Hidden:`
                     in a Changed entry marked **Breaking:**, the one that withdraws the names
                     (how a text is read: `UnshownNames.named_in`)
    prelude          every type `ops::Operation` carries -- in its variants' fields, and in the public
                     fields and variants of what those name, generic arguments included -- has a path
                     in `prelude`, so a script that imports the prelude alone can write each one down
    visible docs     no doc of a visible item names what the facade does not show -- a hidden or
                     private item, an item of a published crate the facade has no module for, a
                     test, a repository file, a design section: a link rustdoc resolved to one, or
                     what `UnshownNames.named_in` reads, which also takes a path a user of the
                     facade alone cannot write (`nacre_exact::Mag` for `nacre::exact::Mag`) --
                     what it does not read is `doc_unshown_names`'s doc

Usage, from anywhere in the repository (minutes the first time, tens of seconds after):
    python3 tools/public_api.py --check     # the nine checks, verbose
    python3 tools/public_api.py --update    # write the promise files from the visible surface
                                            # (and remove the files it no longer writes)
Exit 0 when every check passed (or the files were written).
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent.parent
TARGET = ROOT / "target" / "public-api"
PROMISE_DIR = ROOT / "tools" / "public-api"
FACADE_TEST = ROOT / "crates" / "nacre" / "tests" / "facade.rs"
CHANGELOG = ROOT / "CHANGELOG.md"

FACADE = "nacre"
STD = {"std", "core", "alloc"}
# The keys a path object sits under in this format (`resolved_ids`).
PATH_KEYS = ("resolved_path", "trait")
# What a door is (`unreached`): a visible item of these kinds that is no item's member.
DOOR_KINDS = ("function", "constant", "static", "macro")

# The JSON layout this reader is written against. Another nightly may change it; the build says so
# rather than reading a different layout as an empty surface.
FORMAT_VERSION = 57
TOOLCHAIN = "nightly"

# How a user's text is read (`UnshownNames.named_in`). A code span: what two backticks on one line
# hold. Every path of two or more segments in it is read -- inside generics, calls and references
# alike (`Result<_, topo::X>`, `&Model::f`, `Model::f::<T>()`); its first segment may spell a crate
# with hyphens (`nacre-judge::x`). A one-segment name is read only when it is the whole span, bare or
# followed by generic arguments, a call or a macro's `!` -- inside a longer span it is a word, a
# parameter or an expression.
CODE_SPAN = re.compile(r"`([^`\n]+)`")
MULTI_PATH = re.compile(r"(?<![\w:-])([A-Za-z_][A-Za-z0-9_-]*(?:::[A-Za-z_][A-Za-z0-9_]*)+)")
ONE_SEGMENT = re.compile(r"([A-Za-z_][A-Za-z0-9_-]*)(?:(?:::)?<.*>)?(?:\(.*\)|!.*)?")
# A repository file a span names: a path with a directory. `examples/` is left out -- the published
# crate ships its examples, so a reader of the docs has them.
REPO_FILE = re.compile(r"[\w.-]+(?:/[\w.-]+)+\.(?:rs|md|toml|py|txt|json)")
# A citation of a design section: the reader of the published docs has no design document.
DOC_SECTION = re.compile(r"「[^」]*」")
# The word that starts a withdrawal list -- not the end of a name in a path (`PlantHidden::gone`).
WITHDRAWN = re.compile(r"(?<![\w:])Hidden:(?!:)")


class Crate:
    """One crate's rustdoc JSON: its items by id and the paths of what it names."""

    def __init__(self, name, data):
        if data.get("format_version") != FORMAT_VERSION:
            raise SystemExit(
                f"{name}: rustdoc JSON format {data.get('format_version')}, this tool reads {FORMAT_VERSION} "
                f"-- adapt the reader to the new layout, or run the toolchain that writes {FORMAT_VERSION}"
            )
        self.name = name
        self.index = data["index"]
        self.paths = data["paths"]
        self.external = {k: v["name"] for k, v in data["external_crates"].items()}
        self.root = str(data["root"])
        self._by_path = None

    def item(self, id_):
        return self.index.get(str(id_))

    def external_of(self, id_):
        """(crate name, path) of an id this crate names but does not define, or None."""
        p = self.paths.get(str(id_))
        if p is None or p["crate_id"] == 0:
            return None
        return self.external[str(p["crate_id"])], tuple(p["path"])

    def by_canonical_path(self, path):
        """The local item whose definition path is `path` (as another crate's `paths` spells it)."""
        if self._by_path is None:
            self._by_path = {tuple(p["path"]): k for k, p in self.paths.items() if p["crate_id"] == 0}
        return self._by_path.get(tuple(path))


def kind_of(item):
    return next(iter(item["inner"]))


def members_of(c, item):
    """(id, path below the item, kind) of every member a visible item carries: variants and their
    fields, a struct's fields, a trait's items, and the items of its inherent impls."""
    k = kind_of(item)
    inner = item["inner"][k]
    out = []
    if k == "enum":
        for v in inner["variants"]:
            vi = c.item(v)
            if vi is not None:
                out.append((str(v), (vi["name"],), "variant"))
                out += [(f, (vi["name"],) + rel, fk) for f, rel, fk in _fields(c, vi["inner"]["variant"]["kind"], "struct")]
    if k == "struct":
        out += _fields(c, inner["kind"], "plain")
    if k == "union":
        out += _fields(c, {"plain": {"fields": inner.get("fields", [])}}, "plain")
    if k == "trait":
        for m in inner["items"]:
            mi = c.item(m)
            if mi is not None:
                out.append((str(m), (mi["name"],), kind_of(mi)))
    for impl_id in inner.get("impls", []) if isinstance(inner, dict) else []:
        impl = c.item(impl_id)
        if impl is None or impl["inner"]["impl"]["trait"] is not None:
            continue
        for m in impl["inner"]["impl"]["items"]:
            mi = c.item(m)
            if mi is not None:
                out.append((str(m), (mi["name"],), kind_of(mi)))
    return out


def _fields(c, kind, named):
    """The visible fields a struct's or a variant's `kind` lists (`named` is its key for named ones)."""
    if not isinstance(kind, dict):
        return []
    ids = kind[named]["fields"] if named in kind else kind.get("tuple") or []
    return [(str(f), (c.item(f)["name"],), "struct_field") for f in ids if f is not None and c.item(f) is not None]


def written_trait_impls(c, item):
    """The trait impls a visible item's `impls` list holds that the source writes: not an auto
    trait's (synthetic) and not a blanket impl, which follow from types."""
    inner = item["inner"][kind_of(item)]
    out = []
    for impl_id in inner.get("impls", []) if isinstance(inner, dict) else []:
        impl = c.item(impl_id)
        if impl is None:
            continue
        body = impl["inner"]["impl"]
        if body["trait"] is None or body.get("is_synthetic") or body.get("blanket_impl") is not None:
            continue
        out.append((str(impl_id), body))
    return out


class Surface:
    """What a walk from the facade's root reaches: paths, and each reached item's identity.

    `entries` maps every facade path (`exact::Rat::as_f64`, `prelude::Rat::as_f64`) to
    `(kind, crate, id)`, the first item reached there; `shapes` maps an item's or a member's identity
    to every `(path, kind)` that reaches it -- a path can hold two items of different kinds (a
    private field and a public method, a private module and a public function), so `entries` read
    backwards would lose one; `owners` maps a reached item's identity `(crate, id)` to its home path;
    `modules` maps a crate to the facade module that shows it.
    """

    def __init__(self, crates, facade=FACADE):
        self.crates = crates
        self.entries = {}
        self.shapes = {}
        self.reached = {}
        self.member_of = {}
        self.modules = {}
        self.reexported_crates = set()
        self.reexported_items = set()
        self.reexported_globs = set()
        self.external_uses = {}
        c = crates[facade]
        self._module(c, c.root, (), set())
        self.owners = self._homes()

    def _add(self, c, id_, path, kind):
        self.entries.setdefault("::".join(path), (kind, c.name, str(id_)))
        self.shapes.setdefault((c.name, str(id_)), set()).add(("::".join(path), kind))
        self.reached.setdefault((c.name, str(id_)), []).append("::".join(path))
        if kind == "module" and str(id_) == c.root and len(path) == 1:
            self.modules.setdefault(c.name, path[0])

    def _module(self, c, mod_id, prefix, seen):
        if (c.name, mod_id) in seen:
            return
        seen = seen | {(c.name, mod_id)}
        for x in c.item(mod_id)["inner"]["module"]["items"]:
            it = c.item(x)
            if it is None:
                continue
            k = kind_of(it)
            if k == "use":
                self._use(c, it["inner"]["use"], prefix, seen)
            elif k == "module":
                self._add(c, x, prefix + (it["name"],), "module")
                self._module(c, str(x), prefix + (it["name"],), seen)
            elif k != "impl":
                self._item(c, str(x), prefix + (it["name"],))

    def _use(self, c, u, prefix, seen):
        target = u["id"]
        if target is None:
            return
        local = c.item(target)
        if local is not None:
            owner, tid, titem = c, str(target), local
        else:
            ext = c.external_of(target)
            if ext is None:
                return
            crate, path = ext
            other = self.crates.get(crate)
            if other is None:
                # Another crate's name, promised along with the facade: a crate, an item or a glob.
                at = "::".join(prefix + (("*",) if u["is_glob"] else (u["name"],)))
                self.external_uses[at] = "::".join(path) + ("::*" if u["is_glob"] else "")
                if u["is_glob"]:
                    self.reexported_globs.add((crate, path))
                elif len(path) == 1:
                    self.reexported_crates.add(crate)
                else:
                    self.reexported_items.add((crate, path))
                return
            tid = other.by_canonical_path(path) if len(path) > 1 else other.root
            if tid is None or other.item(tid) is None:
                return
            owner, titem = other, other.item(tid)
        tk = kind_of(titem)
        if u["is_glob"]:
            if tk == "module":
                self._module(owner, tid, prefix, seen)
            elif tk == "enum":
                for v in titem["inner"]["enum"]["variants"]:
                    vi = owner.item(v)
                    if vi is not None:
                        self._add(owner, v, prefix + (vi["name"],), "variant")
            return
        path = prefix + (u["name"],)
        if tk == "module":
            self._add(owner, tid, path, "module")
            self._module(owner, tid, path, seen)
        else:
            self._item(owner, tid, path)

    def _item(self, c, id_, path):
        it = c.item(id_)
        self._add(c, id_, path, kind_of(it))
        self._members(c, id_, it, path)

    def _members(self, c, id_, it, path):
        for m, rel, mk in members_of(c, it):
            self.entries.setdefault("::".join(path + rel), (mk, c.name, m))
            self.shapes.setdefault((c.name, m), set()).add(("::".join(path + rel), mk))
            self.member_of.setdefault((c.name, m), ((c.name, str(id_)), rel))

    def _homes(self):
        """Each reached item's home: the shortest path under the facade module of the crate that
        defines it (any path, for a crate the facade has no module for), the first in order on a
        tie; a member's home is its parent's home and its own path below it."""
        homes = {}
        for ident, paths in self.reached.items():
            if ident in self.member_of:
                continue
            module = self.modules.get(ident[0])
            own = [p for p in paths if p.split("::")[0] == module] or paths
            homes[ident] = min(own, key=lambda p: (p.count("::"), p))

        def home_of(ident):
            if ident not in homes:
                parent, rel = self.member_of[ident]
                parent_home = home_of(parent) if parent in self.member_of or parent in homes else None
                if parent_home is None:
                    paths = self.reached[ident]
                    homes[ident] = min(paths, key=lambda p: (p.count("::"), p))
                else:
                    homes[ident] = "::".join((parent_home,) + rel)
            return homes[ident]

        for ident in self.member_of:
            home_of(ident)
        return homes

    def _render(self, c, ty):
        """A type or a trait path as the declaration writes it: a facade item by its home, std's by
        its last name (std's module layout is not a promise), another crate's by its path, and the
        rest structurally."""
        if not isinstance(ty, dict):
            return "?"
        if "resolved_path" in ty or ("path" in ty and "id" in ty):
            rp = ty.get("resolved_path", ty)
            name = self._name_of(c, rp["id"]) or rp.get("path", "?")
            args = (rp.get("args") or {}).get("angle_bracketed", {}).get("args", [])
            shown = [self._render(c, a["type"]) if "type" in a else a["const"]["expr"] if "const" in a
                     else a.get("lifetime", "?") for a in args]
            return name + (f"<{', '.join(shown)}>" if shown else "")
        if "generic" in ty:
            return ty["generic"]
        if "primitive" in ty:
            return ty["primitive"]
        if "borrowed_ref" in ty:
            r = ty["borrowed_ref"]
            return "&" + ("mut " if r.get("is_mutable") else "") + self._render(c, r["type"])
        if "tuple" in ty:
            return "(" + ", ".join(self._render(c, t) for t in ty["tuple"]) + ")"
        if "slice" in ty:
            return "[" + self._render(c, ty["slice"]) + "]"
        if "array" in ty:
            return "[" + self._render(c, ty["array"]["type"]) + "; " + str(ty["array"]["len"]) + "]"
        return "?"

    def _ident(self, c, ref):
        """The identity of an item a crate names, wherever it is defined in the workspace, or None."""
        if c.item(ref) is not None:
            return c.name, str(ref)
        ext = c.external_of(ref)
        if ext is None:
            return None
        other = self.crates.get(ext[0])
        tid = other.by_canonical_path(ext[1]) if other is not None else None
        return (ext[0], tid) if tid is not None else None

    def _name_of(self, c, ref):
        ident = self._ident(c, ref)
        if ident is not None and ident in self.owners:
            return self.owners[ident]
        ext = c.external_of(ref)
        if ext is None:
            return None
        return ext[1][-1] if ext[0] in STD else "::".join(ext[1])

    def declaration(self):
        """Every declaration line, by the file it goes to."""
        out = {}

        def put(path, line):
            segs = path.split("::")
            out.setdefault(segs[0] if len(segs) > 1 else "root", []).append(line)

        homes = {i: h for i, h in self.owners.items() if i not in self.member_of}
        for ident, home in homes.items():
            c = self.crates[ident[0]]
            it = c.item(ident[1])
            put(home, f"{kind_of(it)} {home}")
            for _m, rel, mk in members_of(c, it):
                put(home, f"{mk} {'::'.join((home,) + rel)}")
        for ident, paths in self.reached.items():
            home = self.owners[ident]
            for p in paths:
                if p != home:
                    put(p, f"use {p} = {home}")
        for at, target in self.external_uses.items():
            put(at, f"use {at} = {target}")
        impls = {}
        for ident, home in sorted(homes.items(), key=lambda kv: kv[1]):
            c = self.crates[ident[0]]
            for impl_id, body in written_trait_impls(c, c.item(ident[1])):
                key = (c.name, impl_id)
                if key in impls:
                    continue
                for_ident = self._ident(c, body["for"]["resolved_path"]["id"]) if "resolved_path" in body["for"] else None
                where = self.owners.get(for_ident, home) if for_ident in homes else home
                impls[key] = (where, f"impl {self._render(c, body['trait'])} for {self._render(c, body['for'])}")
        for where, line in impls.values():
            put(where, line)
        return {f: sorted(set(lines)) for f, lines in out.items()}

    def lines(self, file):
        """The promise file's lines for one facade module (or `root`)."""
        return self.declaration().get(file, [])


def resolved_ids(node):
    """Every path a JSON fragment names, as (id, the path rustdoc printed). In this format a path
    (`{"id", "path", "args"}`) sits under one of `PATH_KEYS`: `resolved_path` for a type, `trait` for
    an impl's trait, a bound, a `dyn` trait and a qualified path's trait."""
    out = []
    if isinstance(node, dict):
        for key in PATH_KEYS:
            p = node.get(key)
            if isinstance(p, dict) and "id" in p and "path" in p:
                out.append((p["id"], p["path"]))
        for v in node.values():
            out += resolved_ids(v)
    elif isinstance(node, list):
        for v in node:
            out += resolved_ids(v)
    return out


def _fragments(c, it):
    """The JSON an item's declaration is written in, for what it names: its own `inner`; a type's
    fields and variants, and each written impl's header (trait, generics, self type) and items; a
    trait's items."""
    k = kind_of(it)
    fragments = [it["inner"]]
    inner = it["inner"][k]
    if k in ("struct", "enum", "union"):
        ids = []
        if k == "struct" and isinstance(inner.get("kind"), dict):
            kind = inner["kind"]
            ids = kind.get("plain", {}).get("fields", []) if "plain" in kind else kind.get("tuple", []) or []
        if k == "enum":
            for v in inner["variants"]:
                vi = c.item(v)
                if vi is not None:
                    fragments.append(vi["inner"])
                    vk = vi["inner"]["variant"]["kind"]
                    if isinstance(vk, dict):
                        ids += vk.get("struct", {}).get("fields", []) if "struct" in vk else [f for f in vk.get("tuple", []) if f is not None]
        if k == "union":
            ids = inner.get("fields", [])
        fragments += [c.item(f)["inner"] for f in ids if f is not None and c.item(f) is not None]
    if k == "trait":
        fragments += [c.item(m)["inner"] for m in inner.get("items", []) if c.item(m) is not None]
    for impl_id in inner.get("impls", []) if isinstance(inner, dict) else []:
        impl = c.item(impl_id)
        if impl is None:
            continue
        body = impl["inner"]["impl"]
        if body.get("is_synthetic") or body.get("blanket_impl") is not None:
            continue
        fragments.append({key: v for key, v in body.items() if key != "items"})
        for m in body["items"]:
            mi = c.item(m)
            if mi is not None:
                fragments.append(mi["inner"])
    return fragments


def closure_violations(surface):
    """(facade path of the visible item, what it names that the facade does not show)."""
    crates = surface.crates
    bad = []
    for (crate, id_), where in sorted(surface.owners.items(), key=lambda kv: kv[1]):
        c = crates[crate]
        it = c.item(id_)
        if kind_of(it) in ("module", "struct_field"):
            # A field's type is read with its struct's (or variant's), in `_fragments`.
            continue
        fragments = _fragments(c, it)
        for frag in fragments:
            for ref, printed in resolved_ids(frag):
                problem = _unshown(surface, c, ref)
                if problem:
                    bad.append((where, f"{printed} ({problem})"))
    return sorted(set(bad))


def unreached(surface):
    """The facade paths of what is visible and no door reaches, sorted.

    A door is a visible function, constant, static or macro that is no item's member -- a type's
    associated function is not one, so a type only its own members name is reached by nothing. From
    the doors an item reaches the visible items `_fragments` reads it naming, and a reached item its
    members. A name reaches nothing of its own: an alias is reached when the item its type heads is,
    and a re-export of another crate's name (`use exact::num_bigint = num_bigint`) when a reached
    item names something under it. A module is reached when a path of a reached item or re-export
    lies under it -- a layer's own module included, so a module holding only hidden items is red.
    """
    crates = surface.crates
    children = {}
    for member, (parent, _rel) in surface.member_of.items():
        children.setdefault(parent, []).append(member)
    aliases = {}
    for ident in surface.owners:
        c = crates[ident[0]]
        it = c.item(ident[1])
        if kind_of(it) == "type_alias":
            head = it["inner"]["type_alias"]["type"].get("resolved_path")
            aliases[ident] = surface._ident(c, head["id"]) if head else None
    reached, external = set(), set()
    stack = [i for i in surface.owners
             if i not in surface.member_of and kind_of(crates[i[0]].item(i[1])) in DOOR_KINDS]
    while stack:
        while stack:
            ident = stack.pop()
            if ident in reached:
                continue
            reached.add(ident)
            c = crates[ident[0]]
            for ref, _printed in resolved_ids(_fragments(c, c.item(ident[1]))):
                target = surface._ident(c, ref)
                if target in surface.owners:
                    stack.append(target)
                elif target is None and c.external_of(ref) is not None:
                    external.add("::".join(c.external_of(ref)[1]))
            stack += children.get(ident, [])
        stack = [a for a, head in aliases.items() if a not in reached and head in reached]
    shown = [p for p, (_kind, cr, id_) in surface.entries.items() if (cr, id_) in reached]
    out = []
    for at, target in surface.external_uses.items():
        base = target.removesuffix("::*")
        if any(p == base or p.startswith(base + "::") for p in external):
            shown.append(at)
        else:
            out.append(at)
    for ident, where in surface.owners.items():
        if ident in reached or ident in surface.member_of:
            continue
        if kind_of(crates[ident[0]].item(ident[1])) == "module":
            under = tuple(m + "::" for m in surface.reached[ident])
            if any(p.startswith(under) for p in shown):
                continue
        out.append(where)
    return sorted(out)


def second_paths(surface):
    """Each group of two or more paths, within one facade module, to one item, member or variant, or
    to one re-exported name of another crate, sorted. A member whose parent has a group of its own is
    left out: the parent's second path is the one finding."""
    by_ident = {}
    for path, (_kind, crate, id_) in surface.entries.items():
        by_ident.setdefault((crate, str(id_)), {}).setdefault(path.split("::")[0], []).append(path)
    doubled = {i for i, mods in by_ident.items() if any(len(ps) > 1 for ps in mods.values())}
    groups = []
    for ident in doubled:
        parent = surface.member_of.get(ident, (None,))[0]
        if parent in doubled:
            continue
        groups += [sorted(ps) for ps in by_ident[ident].values() if len(ps) > 1]
    by_target = {}
    for at, target in surface.external_uses.items():
        by_target.setdefault((at.split("::")[0], target), []).append(at)
    groups += [sorted(ps) for ps in by_target.values() if len(ps) > 1]
    return sorted(groups)


def _unshown(surface, c, ref):
    if c.item(ref) is not None:
        return None if (c.name, str(ref)) in surface.owners else "not reached from the facade"
    ext = c.external_of(ref)
    if ext is None:
        return "hidden or private"
    crate, path = ext
    if crate in STD:
        return None
    other = surface.crates.get(crate)
    if other is None:
        shown = (crate in surface.reexported_crates or (crate, path) in surface.reexported_items
                 or (crate, path[:-1]) in surface.reexported_globs)
        return None if shown else f"crate `{crate}` is not re-exported"
    tid = other.by_canonical_path(path)
    if tid is None or (crate, tid) not in surface.owners:
        return f"`{'::'.join(path)}` is not shown by the facade"
    return None


def door_errors(surface):
    """The `Err` types of visible functions that return `core::result::Result`, by identity."""
    found = {}
    for (crate, id_), where in surface.owners.items():
        c = surface.crates[crate]
        it = c.item(id_)
        if kind_of(it) != "function":
            continue
        out = it["inner"]["function"]["sig"]["output"]
        rp = out.get("resolved_path") if isinstance(out, dict) else None
        if not rp:
            continue
        ext = c.external_of(rp["id"])
        if ext is None or ext[1] != ("core", "result", "Result"):
            continue
        args = (rp.get("args") or {}).get("angle_bracketed", {}).get("args", [])
        if len(args) != 2:
            continue
        err = args[1].get("type", {}).get("resolved_path")
        if not err:
            continue
        found.setdefault(identity(surface, c, err["id"]), []).append(where)
    return found


def prelude_gaps(surface):
    """(facade home, the payload path that reaches it) of each type `ops::Operation` carries with no
    path in `prelude`. Carried: what its variants' fields hold, and in turn what the visible fields
    and variants of each type held **by value** hold. A type named only as a generic argument of a
    facade type -- `T` in `store::Handle<T>`, a reference to something stored -- must be in `prelude`
    too, since a caller writes it down, but is not walked into: building an operation never builds
    what a handle points at. A private field is not read -- a caller never writes its type."""
    crates = surface.crates
    _kind, crate, id_ = surface.entries["ops::Operation"]
    gaps, seen = [], set()
    todo = [((crate, str(id_)), "ops::Operation")]
    while todo:
        ident, chain = todo.pop()
        if ident in seen:
            continue
        seen.add(ident)
        c = crates[ident[0]]
        it = c.item(ident[1])
        if kind_of(it) not in ("enum", "struct"):
            continue
        for member, rel, mk in members_of(c, it):
            if mk != "struct_field":
                continue
            at = f"{chain}::{'::'.join(rel)}"
            for ref, by_value in _named_types(c, c.item(member)["inner"]["struct_field"], True):
                target = _defined_at(surface, c, ref)
                if target is None:
                    continue
                if not any(p.startswith("prelude::") for p in surface.reached.get(target, [])):
                    gaps.append((surface.owners.get(target, "?"), at))
                if by_value:
                    todo.append((target, at))
    return sorted(set(gaps))


def _named_types(c, ty, by_value):
    """(id, held by value) of each type a rustdoc type names. A std wrapper (`Option`, `Vec`) holds
    its arguments as it is held; a facade generic type holds its arguments by reference."""
    if not isinstance(ty, dict):
        return []
    k, v = next(iter(ty.items()))
    if k == "resolved_path":
        ext = c.external_of(v["id"])
        std = ext is not None and ext[0] in STD
        out = [] if std else [(v["id"], by_value)]
        for a in ((v.get("args") or {}).get("angle_bracketed") or {}).get("args", []):
            if "type" in a:
                out += _named_types(c, a["type"], by_value and std)
        return out
    if k in ("array", "slice", "borrowed_ref", "raw_pointer"):
        return _named_types(c, v["type"] if isinstance(v, dict) else v, by_value)
    if k == "tuple":
        return [x for t in v for x in _named_types(c, t, by_value)]
    return []


def _defined_at(surface, c, ref):
    """(crate, id) where a type a crate names is defined, among the crates read; None for std's."""
    if c.item(ref) is not None:
        return c.name, str(ref)
    ext = c.external_of(ref)
    if ext is None or ext[0] in STD or ext[0] not in surface.crates:
        return None
    tid = surface.crates[ext[0]].by_canonical_path(ext[1])
    return None if tid is None else (ext[0], str(tid))


def identity(surface, c, ref):
    """(defining crate, item name) of a type id a crate names -- the key the error list compares by."""
    if c.item(ref) is not None:
        return c.name, c.item(ref)["name"]
    ext = c.external_of(ref)
    return (ext[0], ext[1][-1]) if ext else (c.name, f"#{ref}")


def error_list_paths(text):
    """The facade paths `every_error_type_is_a_std_error` checks, in `facade.rs`'s text. A commented
    out line checks nothing, so comments are taken out before the calls are read."""
    body = re.split(r"\n}(?:\n|\Z)", text.split("fn every_error_type_is_a_std_error", 1)[1], maxsplit=1)[0]
    body = re.sub(r"//[^\n]*", "", re.sub(r"/\*.*?\*/", "", body, flags=re.S))
    return re.findall(r"is_error::<nacre::([A-Za-z0-9_:]+)>", body)


def facade_error_list(surface):
    """The identities `facade.rs`'s `every_error_type_is_a_std_error` lists."""
    listed = set()
    for path in error_list_paths(FACADE_TEST.read_text(encoding="utf-8")):
        entry = surface.entries.get(path)
        if entry is None:
            listed.add(("?", path))
            continue
        _kind, crate, id_ = entry
        listed.add((crate, surface.crates[crate].item(id_)["name"]))
    return listed


def _by_suffix(paths):
    """Every proper trailing part of each path (`Model::push_vertex` of `topo::Model::push_vertex`)."""
    out = set()
    for p in paths:
        segs = p.split("::")
        out.update("::".join(segs[i:]) for i in range(1, len(segs)))
    return out


# The kinds a doc's bare span is read as: a doc's one-segment span is also a word, a parameter or an
# expression, and modules (`model`, `sqrt`) and members (`n`, a field) share those spellings.
BARE_KINDS = ("function", "struct", "enum", "union", "trait", "type_alias", "constant", "static", "macro")
# A test function: `#[test]`, any attributes after it, then the `fn`.
TEST_FN = re.compile(r"#\[test\]\s*(?:#\[(?:[^\[\]]|\[[^\]]*\])*\]\s*)*(?:pub(?:\([^)]*\))?\s+)?fn\s+([A-Za-z_][A-Za-z0-9_]*)")


def test_fn_names(texts):
    """The names of the test functions in Rust source texts (a helper `fn` beside them is not one)."""
    return {m.group(1) for t in texts for m in TEST_FN.finditer(t)}


def workspace_test_names():
    """Every test function's name under `crates/` -- tests are in no rustdoc build."""
    return test_fn_names(f.read_text(encoding="utf-8") for f in (ROOT / "crates").rglob("*.rs"))


class UnshownNames:
    """What a user's text names that the facade does not show, given the shown build and `other`, a
    build that holds more (the hidden build, or the private one): `named_in` reads a text, `names`
    one path of it.

    A path is read with every leading part: a part that starts at a facade
    module is that path, a shorter one is every facade path it ends, and a part only `other` reaches
    names what is not shown -- so a gone name under such a type does too, and a name that is also
    visible somewhere does not. A path that starts at a published crate other than the facade
    (`nacre_topo::Model`, `nacre_judge::WideFrame`) is one the user cannot write, even when the item
    has a shown path (`nacre::topo::Model`), and so is one that starts at `crate::`, `self::` or
    `super::`. A crate's name reads the same with hyphens (`nacre-judge`); a hyphenated first segment
    that is no published crate is a word. A doc's `Self::` drops to the shorter path.
    """

    def __init__(self, shown, other, test_names=frozenset()):
        self.shown, self.other, self.test_names = shown, other, test_names
        self.visible = set(shown.entries)
        self.hidden_only = set(other.entries) - self.visible
        self.tops = {p.split("::")[0] for p in self.visible}
        self.hidden_tail, self.visible_tail = _by_suffix(self.hidden_only), _by_suffix(self.visible)
        self._items = None
        self._shown_shapes = None

    def unshown_crates(self):
        crates = getattr(self.shown, "crates", {})
        return {c for c in crates if c != FACADE and c not in self.shown.modules}

    def is_visible(self, ident):
        """Whether an item or member `other` reaches is shown: one of its (path, kind) is a shown one."""
        if self._shown_shapes is None:
            self._shown_shapes = {}
            for sid, shapes in self.shown.shapes.items():
                for shape in shapes:
                    self._shown_shapes.setdefault(shape, sid)
        return any(shape in self._shown_shapes for shape in self.other.shapes.get(ident, ()))

    def shown_ident(self, ident):
        """The shown build's identity of a visible item `other` reaches, or None."""
        self.is_visible(ident)
        for shape in sorted(self.other.shapes.get(ident, ())):
            if shape in self._shown_shapes:
                return self._shown_shapes[shape]
        return None

    def item_names(self):
        """The names of what `other` reaches that is not shown and is no item's member, of a kind a
        doc's bare span is read as (`BARE_KINDS`)."""
        if self._items is None:
            self._items = {path.split("::")[-1] for ident, shapes in self.other.shapes.items()
                           if ident not in self.other.member_of and not self.is_visible(ident)
                           for path, kind in shapes if kind in BARE_KINDS}
        return self._items

    def names(self, span, bare_members=True):
        """Whether `span` can only name something not shown, or is a path a user who depends on the
        facade alone cannot write. With `bare_members` false (a doc) a one-segment span names one
        only when it is the name of such an item of `BARE_KINDS`, or of a test function, and ends no
        visible path. A path of two segments or more is unwritable when it starts at a published
        crate other than the facade, in either spelling (`nacre_exact::Mag`, `nacre-exact::Mag`),
        or at `crate`, `self` or `super`; a crate's bare name is a crate, not a path."""
        head, sep, rest = span.partition("::")
        if "-" in head:
            head = head.replace("-", "_")
            if head not in getattr(self.shown, "crates", {}):
                return False
            span = head + sep + rest
        segs = span.split("::")
        if len(segs) > 1 and segs[0] in ("crate", "self", "super"):
            return True
        while segs and segs[0] == "Self":
            segs = segs[1:]
        if segs and segs[0] == FACADE:
            segs = segs[1:]
        if segs and segs[0] in self.unshown_crates():
            return True
        if len(segs) > 1 and segs[0] in getattr(self.shown, "crates", {}):
            return True
        if segs and segs[0].startswith(FACADE + "_"):
            segs = [segs[0][len(FACADE) + 1:]] + segs[1:]
        if not segs:
            return False
        if len(segs) == 1 and segs[0] in self.test_names and segs[0] not in self.visible_tail \
                and segs[0] not in self.visible:
            return True
        if len(segs) == 1 and not bare_members and segs[0] not in self.item_names():
            return False
        for i in range(1, len(segs) + 1):
            part = "::".join(segs[:i])
            if segs[0] in self.tops:
                if part in self.hidden_only:
                    return True
            elif part in self.hidden_tail and part not in self.visible_tail and part not in self.visible:
                return True
        return False

    def named_in(self, text, bare_members=True):
        """What `text` names that the facade does not show: the paths its code spans hold that
        `names` reads so (`CODE_SPAN`), the repository files its spans are (`REPO_FILE`), and the
        design sections it cites (`DOC_SECTION`)."""
        named = set(DOC_SECTION.findall(text))
        for span in CODE_SPAN.findall(text):
            if REPO_FILE.fullmatch(span) and not span.startswith("examples/"):
                named.add(span)
                continue
            paths = MULTI_PATH.findall(span)
            one = ONE_SEGMENT.fullmatch(span)
            if one:
                paths.append(one.group(1))
            named.update(p for p in paths if self.names(p, bare_members))
        return named


def changelog_hidden_names(shown, hidden, text):
    """What the entries of the Unreleased section name that the facade does not show, outside a
    withdrawal: after `Hidden:` in a Changed entry marked **Breaking:** stand the names it withdraws
    (`docs/RELEASING.md`), and `Hidden:` anywhere else is a word. A name here is always an API
    name, so a bare member name (`pace_over`) is read too. A private name is not read: a Removed
    entry records the names that went private."""
    unreleased = text.split("## [Unreleased]", 1)[1].split("\n## [", 1)[0]
    reader = UnshownNames(shown, hidden)
    named, section = set(), None
    for line in unreleased.splitlines():
        if line.startswith("### "):
            section = line[4:].strip()
            continue
        if not line.startswith("- "):
            continue
        if section == "Changed" and line.startswith("- **Breaking:**"):
            line = WITHDRAWN.split(line, 1)[0]
        named |= reader.named_in(line)
    return sorted(named)


def doc_unshown_names(shown, private, test_names=frozenset()):
    """What the docs of the facade's visible items name that the facade does not show -- a hidden
    item, a private one, an item of a published crate the facade has no module for, a test, a
    repository file, a design section: (facade path, the name) pairs, sorted; the number of visible
    items read; and the visible items with docs the private build has no item for, which were not
    read.

    Docs are read in the private build (hidden and private items in), where a link's target is an id
    of the same build: a link is named when the workspace item rustdoc resolved it to is not shown
    (`UnshownNames.is_visible` -- by identity, not by the home path). The text is read by
    `UnshownNames.named_in` with a doc's reading of bare spans. Not read: a bare span naming a module or a
    member (`model`, `n` -- words and parameters share those spellings), a link to a member of
    another crate's type (the JSON gives it no id; this repository writes a link's text as the code
    span, which is read), a trait impl's docs, `test-util` items (in no build), and crates that are
    not published."""
    reader = UnshownNames(shown, private, test_names)
    named, covered = set(), set()
    for ident in private.shapes:
        sid = reader.shown_ident(ident)
        if sid is None:
            continue
        covered.add(sid)
        where = shown.owners.get(sid) or min(p for p, _k in shown.shapes[sid])
        c = private.crates[ident[0]]
        it = c.item(ident[1])
        for text, ref in (it.get("links") or {}).items():
            target = private._ident(c, ref)
            if target is not None and not reader.is_visible(target):
                named.add((where, text.strip("`[]")))
        named.update((where, n) for n in reader.named_in(it.get("docs") or "", bare_members=False))
    with_docs = {sid for sid in shown.shapes if shown.crates[sid[0]].item(sid[1]).get("docs")}
    unread = sorted(shown.owners.get(sid) or min(p for p, _k in shown.shapes[sid]) for sid in with_docs - covered)
    return sorted(named), len(covered), unread


def build(crate, mode, log):
    """Build one crate's rustdoc JSON as `mode` -- `shown` (as published), `hidden` (with hidden
    items) or `private` (with hidden and private items); returns (data, warning count). Cargo's own
    lines go to `log`."""
    args = ["cargo", f"+{TOOLCHAIN}", "rustdoc", "-p", crate.replace("_", "-"), "--lib", "--target-dir", str(TARGET),
            "--", "-Z", "unstable-options", "--output-format", "json", "-A", "rustdoc::private_intra_doc_links"]
    if mode in ("hidden", "private"):
        args.append("--document-hidden-items")
    if mode == "private":
        args.append("--document-private-items")
    proc = subprocess.run(args, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log.write(proc.stdout)
    log.flush()
    if proc.returncode != 0:
        raise SystemExit(f"rustdoc JSON for {crate} failed (exit {proc.returncode}); its output is above")
    warnings = len(re.findall(r"^warning: ", proc.stdout, re.M)) - len(re.findall(r"^warning: `[^`]+` \(lib(?: doc)?\) generated", proc.stdout, re.M))
    out = TARGET / "doc" / f"{crate}.json"
    data = json.loads(out.read_text(encoding="utf-8"))
    (TARGET / f"{crate}.{mode}.json").write_text(json.dumps(data), encoding="utf-8")
    return data, warnings


def published_libraries():
    """The crates the facade could show: every workspace library that is published."""
    meta = subprocess.run(["cargo", "metadata", "--no-deps", "--format-version", "1"], cwd=ROOT,
                          check=True, capture_output=True, text=True).stdout
    return sorted(p["name"].replace("-", "_") for p in json.loads(meta)["packages"]
                  if p.get("publish") != [] and any("lib" in t["kind"] for t in p["targets"]))


class Build:
    """The builds of every crate this reader needs -- shown, hidden and (unless `private` is false)
    private -- with the hidden build's warnings by crate."""

    def __init__(self, log=sys.stderr, private=True):
        try:
            subprocess.run(["cargo", f"+{TOOLCHAIN}", "--version"], check=True, capture_output=True)
        except (subprocess.CalledProcessError, FileNotFoundError):
            raise SystemExit(f"no `{TOOLCHAIN}` toolchain: `rustup toolchain install {TOOLCHAIN} --profile minimal`")
        names = published_libraries()
        shown, hidden, self.hidden_warnings = {}, {}, {}
        for n in names:
            shown[n] = Crate(n, build(n, "shown", log)[0])
        for n in names:
            data, warns = build(n, "hidden", log)
            hidden[n] = Crate(n, data)
            self.hidden_warnings[n] = warns
        self.shown = Surface(shown)
        self.hidden = Surface(hidden)
        self.private = Surface({n: Crate(n, build(n, "private", log)[0]) for n in names}) if private else None


def promise_file(module):
    return PROMISE_DIR / f"{module}.txt"


def declared_files():
    return {f.stem for f in PROMISE_DIR.glob("*.txt")}


def update(b):
    PROMISE_DIR.mkdir(parents=True, exist_ok=True)
    declaration = b.shown.declaration()
    for stale in declared_files() - set(declaration):
        promise_file(stale).unlink()
    for name, lines in declaration.items():
        promise_file(name).write_text("".join(l + "\n" for l in lines), encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--update", action="store_true")
    a = ap.parse_args()
    if a.update:
        update(Build(private=False))
        print(f"wrote {PROMISE_DIR.relative_to(ROOT)}/")
        return 0
    return subprocess.run([sys.executable, "-B", "-m", "unittest", "-v", "public_api_checks"], cwd=Path(__file__).parent).returncode


if __name__ == "__main__":
    sys.exit(main())
