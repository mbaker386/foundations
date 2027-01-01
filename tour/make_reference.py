"""Build the reference page, which describes everything in foundation.py.

    python tour/make_reference.py OUTPUT_FOLDER

writes OUTPUT_FOLDER/reference.html.  The descriptions are those which
help(...) shows in Python, and the tables are computed, so the page is always
up to date.  make_tour.py calls this, so the website gets the page by itself.

A new function or class in foundation.py has to be added to TOPICS below.  The
tests check that nothing is missing.
"""
import html
import inspect
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
import foundation as fd

SITE = "https://mbaker386.github.io/foundations/"
BLANK = SITE + "notebooks/index.html?path=blank/matroids.ipynb"
REPO = "https://github.com/mbaker386/foundations"

# (title, introduction, names).  "#matroids" and "#pastures" stand for tables.
TOPICS = [
    ("Making matroids",
     "Matroids given by bases, matrices, graphs or other data, and families of matroids.",
     """Matroid uniform_matroid matroid_from_matrix matroid_from_gfq_matrix graphic_matroid elliptic_matroid
        projective_geometry affine_geometry wheel whirl spike free_spike binary_spike free_swirl theta_matroid
        frame_matroid lift_matroid dowling_geometry relaxation direct_sum two_sum
        is_matroid_bases is_matroid_circuits is_matroid_nonbases matroid_library"""),
    ("Named matroids",
     "These functions have no arguments. Many of the matroids are in the appendix of Oxley's book.",
     "#matroids"),
    ("Properties of matroids",
     "All of these take a matroid M. Many are also available as methods, such as M.flats().",
     """bases nonbases circuits cocircuits hyperplanes flats lattice_of_flats FlatsLattice loops coloops is_independent
        is_dependent fundamental_circuit fundamental_cocircuit components is_connected is_3_connected get_separation
        restriction deletion contraction minor dual_matroid has_minor matroids_are_equal matroids_are_isomorphic
        quick_are_isomorphic tutte_polynomial characteristic_polynomial"""),
    ("Foundations",
     "The foundation of a matroid, its name, and the meaning of its generators.",
     """foundation canonical_foundation as_pasture identify Identification RawFoundation CanonicalFoundation
        flats_foundation"""),
    ("Representations and orientations",
     "Over fields, over the signs, and over any other pasture. All classes are up to rescaling.",
     """is_representable representations Representation representation_from_morphism is_orientable orientations Chirotope
        chirotope_from_morphism is_positively_oriented is_positively_orientable is_binary is_ternary is_regular"""),
    ("Proofs that a matroid is not representable",
     "",
     """nonrepresentability_certificate NonrepresentabilityCertificate CrossRatioCertificate TwoRelationsCertificate"""),
    ("Pastures",
     "A function that expects a pasture also accepts a matroid, and then uses its foundation.",
     """pasture Pasture fundamental_elements fundamental_pairs hexagons gf is_rigid
        is_orientable_pasture"""),
    ("Named pastures",
     "Except for blz, which takes a tag, these functions have no arguments. Tags are those of the appendix of "
     "Baker, Lorscheid and Zhang, Foundations of matroids, Part 2.",
     "blz blz_pastures specific_pasture pasture_library #pastures"),
    ("Morphisms",
     "Morphisms from P to Q. An integer q stands for the field GF(q).",
     """morphisms iter_morphisms num_morphisms has_morphism isomorphisms num_isomorphisms are_isomorphic automorphisms
        PastureMorphism"""),
    ("Constructions with pastures",
     "",
     """tensor_product pasture_product fiber_product fiber_coproduct fundamental_sub_pasture universal_ring UniversalRing
        ternary_lift wlum_lift grs_lift"""),
    ("The slim reflection",
     "",
     "slim_reflection slim_reflection_trace SlimReflection SlimRound is_slim is_utc"),
    ("Minors and extensions",
     "How the foundation of a minor maps to the foundation of the matroid, and which representations of the minor "
     "extend.",
     "minor_hom extension_profile ExtensionProfile iter_extensions"),
    ("Symmetries",
     "Automorphisms of a matroid and their action on its foundation. (For the automorphisms of the foundation itself, "
     "see automorphisms().)",
     """foundation_action FoundationAction matroid_automorphism_group MatroidAutomorphismGroup induced_automorphism
        Orbit"""),
    ("Dressians",
     "",
     "reduced_dressian tropical_hom TropicalHomFan TCone"),
    ("Saving and displaying",
     "",
     """to_json from_json FoundationRecord HTMLDisplay display_demo_html matroid_to_dict matroid_from_dict pasture_to_dict
        pasture_from_dict foundation_to_dict foundation_from_dict"""),
    ("Inside the package",
     "You will rarely need these. Some are older names that still work.",
     """register_backend available_backends FoundationBackend IncidenceBackendImpl SmithCokernelGroup verify_t1_reduction
        verify_t1_identities find_morphisms t11_candidate f1_pm"""),
]
MATROIDS = """fano_matroid nonfano_matroid pappus_matroid nonpappus_matroid vamos_matroid t8_matroid betsy_ross_matroid
    ag23_matroid v8plus_matroid nondesargues_matroid r9a_matroid r9b_matroid r10_matroid""".split()
PASTURES = """f1 f2 f3 krasner sign weak_sign near_regular dyadic hexagonal golden u24 u25 i_pasture t11_foundation""".split()


# ---------------------------------------------------------------------------
# What is in the package
# ---------------------------------------------------------------------------

def public_objects():
    """{name: object} for the functions and classes of the package, without
    second names, and {name: [second names]}."""
    found, second = {}, {}
    everything = [(n, o) for n, o in vars(fd).items() if not n.startswith("_")
                  and (inspect.isfunction(o) or inspect.isclass(o)) and o.__module__ == fd.__name__]
    for name, o in everything:
        if o.__name__ == name:
            found[name] = o
    for name, o in everything:
        if o.__name__ != name:
            second.setdefault(o.__name__, []).append(name)
    return found, second


def named_matroids():
    return MATROIDS + sorted(n for n in public_objects()[0] if n.startswith("oxley_"))


def blz_functions():
    return [n for n in public_objects()[0] if n.startswith("BLZ_")]


def assigned_names():
    """All names that have a place on the page, with repetitions if there are any."""
    out = []
    for _title, _intro, names in TOPICS:
        for name in names.split():
            out += named_matroids() if name == "#matroids" else PASTURES + blz_functions() if name == "#pastures" else [name]
    return out


# ---------------------------------------------------------------------------
# From descriptions to HTML
# ---------------------------------------------------------------------------

def signature(f, method=False):
    """The arguments without annotations."""
    out, star = [], False
    for p in list(inspect.signature(f).parameters.values())[1 if method else 0:]:
        if p.kind is p.VAR_KEYWORD and p.name == "legacy":
            continue
        if p.kind is p.KEYWORD_ONLY and not star:
            out.append("*")
            star = True
        star = star or p.kind is p.VAR_POSITIONAL
        text = {p.VAR_POSITIONAL: "*", p.VAR_KEYWORD: "**"}.get(p.kind, "") + p.name
        out.append(text if p.default is p.empty else f"{text}={p.default!r}")
    return f"({', '.join(out)})"


class Renderer:
    """Turns descriptions into HTML, with links to the functions they mention."""

    def __init__(self, names, methods):
        self.names, self.methods, self.current = set(names), methods, None

    def text(self, s):
        s = html.escape(flow(s), quote=False)

        def link(m):
            word, call = m.group(1), m.group(2)
            if (self.current, word) in self.methods and (call or "_" in word):
                target = f"{self.current}.{word}"
            elif word in self.names and word != self.current and (call or "_" in word or re.match(r"[A-Z][a-z]+[A-Z]", word)):
                target = word
            else:
                return m.group(0)
            return f"<a href='#{target}'>{word}</a>{call}"
        s = re.sub(r":(?:func|class):(?=`)", "", s)
        parts = re.split(r"(``.+?``|`.+?`)", s)
        for i, part in enumerate(parts):
            linked = re.sub(r"(?<![\w.#])([A-Za-z_]\w*)((?:\()?)", link, part.strip("`") if i % 2 else part)
            parts[i] = f"<code>{linked}</code>" if i % 2 else linked
        return "".join(parts)

    def blocks(self, doc):
        """Paragraphs, lists, tables of names, and code."""
        out = []
        group, kind = [], None

        def finish():
            nonlocal group
            if group:
                out.append(getattr(self, kind)(group))
            group = []
        for line in doc.split("\n") + [""]:
            if not line.strip():
                if kind == "code" and group:
                    group.append("")
                else:
                    finish()
                continue
            indent = len(line) - len(line.lstrip())
            if group and kind == "items" and indent > self.start:
                group.append(line)
                continue
            new = ("items" if re.match(r"\s*(- |\d\. )", line) else
                   "code" if line.lstrip().startswith(">>>") or indent >= 4 else
                   "items" if (indent and re.match(r"\s+\S.*?\S? {2,}\S", line)) else
                   "code" if indent else "paragraph")
            if new != kind:
                finish()
                kind = new
                self.start = indent
            group.append(line)
        finish()
        return "".join(out)

    def paragraph(self, lines):
        return f"<p>{self.text(' '.join(lines))}</p>"

    def code(self, lines):
        while not lines[-1]:
            lines.pop()
        margin = min(len(t) - len(t.lstrip()) for t in lines if t)
        return f"<pre>{html.escape(chr(10).join(t[margin:] for t in lines), quote=False)}</pre>"

    def items(self, lines):
        rows = []
        for line in lines:
            if len(line) - len(line.lstrip()) <= self.start:
                rows.append([line.strip()])
            else:
                rows[-1].append(line.strip())
        rows = [" ".join(r) if r[0].startswith(("- ", "1", "2", "3")) else "  ".join([r[0], " ".join(r[1:])]).strip() for r in rows]
        if all(r.startswith("- ") for r in rows):
            return "<ul>" + "".join(f"<li>{self.text(r[2:])}</li>" for r in rows) + "</ul>"
        if all(re.match(r"\d\. ", r) for r in rows):
            return "<ol>" + "".join(f"<li>{self.text(r[3:])}</li>" for r in rows) + "</ol>"
        cells = [re.split(r" {2,}", r, maxsplit=1) for r in rows]
        return "<dl>" + "".join(f"<dt><code>{html.escape(c[0], quote=False)}</code></dt><dd>{self.text(c[1] if len(c) > 1 else '')}</dd>"
                                for c in cells) + "</dl>"

    def split(self, doc):
        """(first sentence, the rest), both as HTML."""
        words, rest = first_sentence(doc)
        return self.text(words), self.blocks(rest) if rest.strip() else ""


def flow(s):
    """Text without line breaks, and with proper dashes and tensor products."""
    s = re.sub(r"\(x\)(?=_R | [A-Z(])", "\u2297", s)
    s = re.sub(r" -- ", " \u2013 ", s)
    return re.sub(r"(?<=\w)--(?=\w)", "\u2013", re.sub(r"(?<=\w)--\s+(?=[A-Z])", "--", re.sub(r"\s+", " ", s.strip())))


def first_sentence(doc):
    """(first sentence, the rest) of a description."""
    first, _, rest = doc.partition("\n\n")
    m = re.search(r"\n\s", first)                          # does the first block contain a list or code?
    if m:
        first, rest = first[:m.start()], first[m.start() + 1:] + "\n\n" + rest
    words = flow(first)
    m = re.match(r"(.*?[.?!])(?<!i\.e\.)(?<!e\.g\.)(?<!resp\.)(?<!cf\.) +(?=[A-Z(\[\"'0-9-])(.*)$", words)
    if m and m.group(1).count("(") == m.group(1).count(")"):
        words, rest = m.group(1), m.group(2) + "\n\n" + rest
    return words, rest


def entry(r, name, o, second):
    """One function or class."""
    r.current = name
    first, rest = r.split(inspect.getdoc(o))
    also = f"<p class='also'>Other names: {', '.join(f'<code>{n}</code>' for n in second)}</p>" if second else ""
    if inspect.isclass(o):
        args, kind = "", "<span class='kind'>class</span> "
        members = []
        for n, v in vars(o).items():
            f = v.fget if isinstance(v, property) else getattr(v, "__func__", v)
            if n.startswith("_") or not inspect.isfunction(f):
                continue
            sig = "" if isinstance(v, property) else signature(f, not isinstance(v, staticmethod))
            owner = f"{name}." if isinstance(v, (classmethod, staticmethod)) else "."
            r1, r2 = r.split(inspect.getdoc(f))
            members.append(f"<div class='member' id='{name}.{n}' data-name='{n}'><h4><code>{owner}<b>{n}</b>"
                           f"{html.escape(sig, quote=False)}</code></h4><p>{r1}</p>{r2}</div>")
        if members:
            rest += f"<div class='members'>{''.join(members)}</div>"
    else:
        args, kind = html.escape(signature(o), quote=False), ""
    head = f"<code>{kind}<b>{name}</b>{args}</code><span class='first'>{first}</span>"
    rest = rest + also
    names = " ".join([name] + second)
    if not rest:
        return f"<div class='entry' id='{name}' data-name='{names}'><div class='head'>{head}</div></div>"
    return (f"<details class='entry' id='{name}' data-name='{names}'><summary class='head'>{head}</summary>"
            f"<div class='body'>{rest}</div></details>")


def table(head, rows):
    cells = "".join(f"<th>{h}</th>" for h in head)
    body = "".join(f"<tr class='entry' id='{names.split()[0]}' data-name='{names}'>" + "".join(f"<td>{c}</td>" for c in row) + "</tr>"
                   for names, row in rows)
    return f"<div class='wide'><table><thead><tr>{cells}</tr></thead><tbody>{body}</tbody></table></div>"


def names_cell(name, second):
    return f"<code><b>{name}</b></code>" + "".join(f"<br><code>{n}</code>" for n in second)


def matroid_table(r, found, second):
    rows = []
    for name in named_matroids():
        M = found[name]()
        F = fd.identify(M)
        P = fd.as_pasture(M)
        foundation = (html.escape(F.name) if F.recognized else
                      f"<span class='unnamed'>rank {P.free_rank}, {len(P.hexagons)} hexagons</span>")
        text = re.sub(r" Foundation: .*?\.(?= |$)", "", flow(inspect.getdoc(found[name])))
        also = second.get(name, [])
        rows.append((" ".join([name] + also), [names_cell(name, also), M.rank_M, len(M.ground), foundation, r.text(text)]))
    return table(["Function", "Rank", "Elements", "Foundation", "Description"], rows)


def pasture_table(r, found, second):
    rows = []
    tags = {n: n[len("BLZ_"):] for n in blz_functions()}
    for name in PASTURES + blz_functions():
        P = found[name]()
        text = str(P.presentation(max_relations=8))
        description = f"<code>blz(\"{tags[name]}\")</code>" if name in tags else r.text(first_sentence(inspect.getdoc(found[name]))[0])
        also = second.get(name, [])
        rows.append((" ".join([name] + also), [names_cell(name, also), f"<code>{html.escape(text)}</code>", description]))
    return table(["Function", "Presentation", "Description"], rows)


def build(folder):
    found, second = public_objects()
    missing, twice = set(found) - set(assigned_names()), {n for n in assigned_names() if assigned_names().count(n) > 1}
    unknown = set(assigned_names()) - set(found)
    if missing or twice or unknown:
        raise RuntimeError(f"TOPICS in make_reference.py: missing {sorted(missing)}, twice {sorted(twice)}, unknown {sorted(unknown)}")
    methods = {(c, n) for c, o in found.items() if inspect.isclass(o) for n in vars(o) if not n.startswith("_")}
    r = Renderer(found, methods)
    body, contents = [], []
    for title, intro, names in TOPICS:
        anchor = "topic-" + re.sub(r"\W+", "-", title.lower())
        contents.append(f"<li><a href='#{anchor}'>{title}</a></li>")
        r.current = None
        body.append(f"<section id='{anchor}'><h2>{title}</h2>" + (f"<p>{r.text(intro)}</p>" if intro else ""))
        for name in names.split():
            if name == "#matroids":
                body.append(matroid_table(r, found, second))
            elif name == "#pastures":
                body.append(pasture_table(r, found, second))
            else:
                body.append(entry(r, name, found[name], second.get(name, [])))
        body.append("</section>")
    page = PAGE
    for key, value in {"@BODY@": "\n".join(body), "@CONTENTS@": "".join(contents), "@VERSION@": fd.__version__,
                       "@BLANK@": BLANK, "@REPO@": REPO}.items():
        page = page.replace(key, value)
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "reference.html")
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)
    return path


PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Foundations of matroids: reference</title>
<meta name="description" content="Every function and class of the Python package for foundations of matroids, by topic.">
<style>
:root { --paper: #ffffff; --ink: #1c2333; --soft: #5a6478; --code: #eef2f8; --rule: #ccd5e3; --sum: #b93226; --product: #1f6fa8; color-scheme: light; }
@media (prefers-color-scheme: dark) {
  :root { --paper: #181c25; --ink: #e4e8f0; --soft: #a3adc0; --code: #232a37; --rule: #3a4456; --sum: #ee8376; --product: #74b5e3; color-scheme: dark; }
}
* { box-sizing: border-box; }
html { scroll-padding-top: 4.5rem; }
body { margin: 0; background: var(--paper); color: var(--ink); font: 1.0625rem/1.55 Charter, "Bitstream Charter", "Sitka Text", Cambria, Georgia, serif; }
.page { max-width: 46rem; margin: 0 auto; padding: 3.5rem 1.25rem 4rem; }
h1 { font-size: 2.1rem; line-height: 1.2; margin: 0 0 1.25rem; text-wrap: balance; }
h2 { font-size: 1.35rem; line-height: 1.3; margin: 3.25rem 0 .5rem; }
p { margin: .6rem 0; }
a { color: var(--product); text-underline-offset: .15em; }
code, pre { font: .85rem/1.5 ui-monospace, Menlo, Consolas, "DejaVu Sans Mono", monospace; }
pre { background: var(--code); padding: .6rem .8rem; margin: .7rem 0; overflow-x: auto; }
nav ul { list-style: none; padding: 0; margin: 1rem 0; columns: 2; column-gap: 2rem; }
nav li { margin: .2rem 0; break-inside: avoid; }
.search { position: sticky; top: 0; z-index: 1; background: var(--paper); display: flex; flex-wrap: wrap; align-items: center; gap: .4rem .9rem; padding: .7rem 0; border-bottom: 1px solid var(--rule); }
.search label { flex: 1 1 15rem; display: flex; align-items: center; gap: .6rem; }
input { flex: 1; min-width: 8rem; font: inherit; color: var(--ink); background: var(--paper); border: 1px solid var(--soft); border-radius: 3px; padding: .3rem .6rem; }
button { font: inherit; font-size: 1rem; line-height: 1.3; padding: .3rem .9rem; border: 1px solid var(--product); background: transparent; color: var(--product); border-radius: 3px; cursor: pointer; }
:focus-visible { outline: 2px solid var(--sum); outline-offset: 2px; }
#count { color: var(--soft); font-size: 1rem; min-width: 6rem; }
.entry { border-top: 1px solid var(--rule); }
.entry > .head { display: block; padding: .55rem 0 .6rem 1.35rem; position: relative; }
summary { cursor: pointer; list-style: none; }
summary::-webkit-details-marker { display: none; }
summary::before { content: ""; position: absolute; left: .2rem; top: 1.05rem; border: .32rem solid transparent; border-left-color: var(--product); }
details[open] > summary::before { transform: rotate(90deg); transform-origin: .16rem .32rem; }
.head code { display: block; overflow-wrap: anywhere; text-indent: -1.5rem; padding-left: 1.5rem; }
.head .first { display: block; }
.kind { color: var(--soft); }
.body { padding: 0 0 .9rem 1.35rem; }
.body > :first-child { margin-top: 0; }
.members { margin-top: 1.1rem; }
.member { padding: .45rem 0; border-top: 1px dotted var(--rule); }
.member h4 { margin: 0; font-weight: normal; }
.member h4 code { display: block; overflow-wrap: anywhere; text-indent: -1.5rem; padding-left: 1.5rem; }
.member p { margin: .2rem 0 .4rem; }
.also { color: var(--soft); }
dl { margin: .6rem 0; display: grid; grid-template-columns: minmax(5rem, max-content) 1fr; gap: .25rem 1.1rem; }
dd { margin: 0; }
ul, ol { padding-left: 1.3rem; margin: .6rem 0; }
.wide { overflow-x: auto; }
table { border-collapse: collapse; font-size: 1rem; line-height: 1.4; }
th { text-align: left; font-weight: bold; }
th, td { padding: .45rem .9rem .45rem 0; vertical-align: top; }
td:last-child { min-width: 15rem; }
td code b { white-space: nowrap; }
:target > .head, tr:target, .member:target { background: var(--code); }
[hidden] { display: none !important; }
@media (min-width: 80rem) {
  .page { max-width: 66rem; display: grid; grid-template-columns: 15rem minmax(0, 46rem); gap: 0 4rem; align-items: start; }
  header, .page > main { grid-column: 2; }
  nav { grid-column: 1; grid-row: 1 / span 2; position: sticky; top: 1.5rem; font-size: 1rem; }
  nav ul { columns: 1; }
}
@media (max-width: 34rem) { html { scroll-padding-top: 7rem; } dl { grid-template-columns: 1fr; gap: 0; } dd { margin: 0 0 .5rem 1rem; } nav ul { columns: 1; } }
@media print { .search, nav { display: none; } }
</style>
</head>
<body>
<div class="page">
<header>
<h1>Foundations of matroids: reference</h1>
<p>This page lists every function and class of the package <code>foundation.py</code>, by topic. Click on a line to see more. In the examples,
<code>fd</code> is the package. The same descriptions are available in Python, for example with
<code>help(fd.morphisms)</code>. This is version @VERSION@.</p>
<p>If you are new to the package, begin with the <a href="index.html">quick tour</a> or the
<a href="@REPO@/blob/main/FOUNDATION_TUTORIAL.md">tutorial</a>. To try things out, open a
<a href="@BLANK@">blank notebook</a>.</p>
</header>
<nav aria-label="Topics"><ul>@CONTENTS@</ul></nav>
<main>
<div class="search" role="search"><label>Search <input type="search" id="query" autocomplete="off" spellcheck="false" placeholder="for example: hexagon"></label>
<button type="button" id="all">Open all</button> <span id="count" role="status"></span></div>
@BODY@
</main>
</div>
<script>
const entries = [...document.querySelectorAll(".entry")], sections = [...document.querySelectorAll("main > section")];
const query = document.getElementById("query"), count = document.getElementById("count"), all = document.getElementById("all");
const details = entries.filter(e => e.tagName === "DETAILS");
const plain = e => { const c = e.cloneNode(true); for (const x of c.querySelectorAll(".unnamed")) x.remove(); return c.textContent; };
const words = new Map(entries.map(e => [e, (plain(e) + " " + e.dataset.name).toLowerCase()]));
const auto = new Set();                               // entries that the search has opened

function search() {
  const wanted = query.value.toLowerCase().split(/\s+/).filter(Boolean);
  const has = text => wanted.every(w => text.includes(w));
  let n = 0;
  for (const e of entries) {
    const hit = has(words.get(e));
    e.hidden = !hit;
    n += hit;
    const members = [...e.querySelectorAll(".member")];
    const inMember = members.filter(m => has(m.textContent.toLowerCase()));
    const own = has((e.dataset.name + " " + (e.querySelector(".first")?.textContent ?? "")).toLowerCase());
    const some = wanted.length > 0 && inMember.length > 0 && !own;
    for (const m of members) m.hidden = some && !inMember.includes(m);
    if (e.tagName !== "DETAILS") continue;
    if (some && !e.open) { e.open = true; auto.add(e); }
    if (!some && auto.delete(e)) e.open = false;
  }
  for (const s of sections) s.hidden = ![...s.querySelectorAll(".entry")].some(e => !e.hidden);
  count.textContent = wanted.length ? (n === 0 ? "Nothing found" : n === 1 ? "1 entry" : n + " entries") : "";
  label();
}
function label() { all.textContent = details.some(d => !d.hidden && !d.open) ? "Open all" : "Close all"; }
function show() {                                     // open the entry that a link leads to
  const target = document.getElementById(decodeURIComponent(location.hash.slice(1)));
  if (!target) return;
  const d = target.closest("details");
  if (query.value && (target.hidden || target.closest("[hidden]"))) { query.value = ""; search(); }
  if (d) d.open = true;
  target.scrollIntoView();
}
query.addEventListener("input", search);
query.addEventListener("keydown", e => { if (e.key === "Escape") { query.value = ""; search(); } });
all.addEventListener("click", () => {
  const open = all.textContent === "Open all";
  for (const d of details) if (!d.hidden) d.open = open;
  label();
});
for (const d of details) d.addEventListener("toggle", label);
addEventListener("hashchange", show);
addEventListener("beforeprint", () => { for (const d of details) d.open = true; });
if (query.value) search();
if (location.hash) show();
</script>
</body>
</html>
"""

if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    print("wrote", build(sys.argv[1]))
