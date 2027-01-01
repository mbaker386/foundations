"""Build the page "A quick tour":  python3 tour/make_tour.py OUTPUT_FOLDER

Writes OUTPUT_FOLDER/index.html and copies foundation.py next to it.  The
examples in EXAMPLES are run now, and their results are written into the page,
so the page shows them before any code runs in the reader's browser.  When a
reader presses "Run", the browser loads Pyodide (Python for the browser) and
runs the code in the box, using the same function run_cell.
"""
import html
import json
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import make_reference                                           # noqa: E402
sys.path.insert(0, ROOT)

PYODIDE = "https://cdn.jsdelivr.net/pyodide/v314.0.1/full/"      # the version that the notebook site uses
MATHJAX = "https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-chtml.js"
SITE = "https://mbaker386.github.io/foundations/"
BLANK = SITE + "notebooks/index.html?path=blank/matroids.ipynb"      # the blank notebook
REPO = "https://github.com/mbaker386/foundations"
PART1 = "https://arxiv.org/abs/2008.00014"
PART2 = "https://arxiv.org/abs/2310.19952"

# Runs a cell as a notebook would: printed text, then the value of the last
# expression.  This source is used below and, unchanged, in the reader's browser.
RUN_CELL = r'''
def run_cell(source):
    import ast, contextlib, io, re, traceback
    import foundation as fd
    out, buffer, value, failed = [], io.StringIO(), None, False
    try:
        tree = ast.parse(source)
        last = tree.body.pop() if tree.body and isinstance(tree.body[-1], ast.Expr) else None
        env = {"fd": fd, "__name__": "__main__"}
        with contextlib.redirect_stdout(buffer):
            exec(compile(tree, "cell", "exec"), env)
            if last is not None:
                value = eval(compile(ast.Expression(last.value), "cell", "eval"), env)
    except Exception as e:
        failed = True
        lines = [f.lineno for f in traceback.extract_tb(e.__traceback__) if f.filename == "cell"]
        line = getattr(e, "lineno", None) if isinstance(e, SyntaxError) else (lines[-1] if lines else None)
        message = f"{type(e).__name__}: {e}" + (f"\n(in line {line})" if line else "")
    if buffer.getvalue():
        out.append(["text", buffer.getvalue().rstrip("\n")])
    if failed:
        out.append(["error", message])
    elif value is not None:
        if hasattr(value, "_repr_html_") and value._repr_html_():
            out.append(["html", re.sub(r"<script.*?</script>", "", value._repr_html_(), flags=re.S)])
        else:
            out.append(["text", str(value)])
    return out
'''

CUBE = {  # vertices of the cube with the labels of oxley_R8(); 1-4 and 5-8 are the two tetrahedra
    1: (0, 0, 0), 2: (1, 1, 0), 3: (1, 0, 1), 4: (0, 1, 1), 5: (0, 0, 1), 6: (1, 1, 1), 7: (1, 0, 0), 8: (0, 1, 0)}


def cube_svg() -> str:
    """The cube, with the tetrahedron 1234 in red and 5678 in blue."""
    def point(v):
        x, y, z = CUBE[v]
        return 70 + 150 * x + 62 * y, 236 - 150 * z - 44 * y

    def line(a, b, style):
        (x1, y1), (x2, y2) = point(a), point(b)
        return f"<line x1='{x1}' y1='{y1}' x2='{x2}' y2='{y2}' {style}/>"
    parts = []
    vs = sorted(CUBE)
    for i, a in enumerate(vs):
        for b in vs[i + 1:]:
            if (a <= 4) == (b <= 4):
                color = "var(--sum)" if a <= 4 else "var(--product)"
                dash = "" if a <= 4 else " stroke-dasharray='6 5'"
                parts.append(line(a, b, f"stroke='{color}' stroke-width='1.6'{dash}"))
    for i, a in enumerate(vs):
        for b in vs[i + 1:]:
            if sum(s != t for s, t in zip(CUBE[a], CUBE[b])) == 1:
                parts.append(line(a, b, "stroke='currentColor' stroke-width='1.2' opacity='.45'"))
    for v in vs:
        x, y = point(v)
        color = "var(--sum)" if v <= 4 else "var(--product)"
        parts.append(f"<circle cx='{x}' cy='{y}' r='12' fill='{color}'/>"
                     f"<text x='{x}' y='{y + 4.5}' text-anchor='middle' font-size='13' fill='var(--paper)'>{v}</text>")
    return ("<svg viewBox='40 20 270 240' role='img' aria-label='A cube.  Vertices 1, 2, 3, 4 form a tetrahedron, "
            "and so do vertices 5, 6, 7, 8.'>" + "".join(parts) + "</svg>")


FANO = {  # points of the plane with the labels of fano_matroid() and nonfano_matroid()
    0: (0, 0), 1: (12, 0), 2: (6, 12), 3: (6, 4), 4: (3, 6), 5: (9, 6), 6: (6, 0)}
FANO_LINES = [(0, 6, 1), (0, 4, 2), (1, 5, 2), (0, 3, 5), (1, 3, 4), (2, 3, 6)]


def fano_svg() -> str:
    """The seven points and six lines, and a dashed circle through 4, 5, 6."""
    def point(v):
        x, y = FANO[v]
        return 40 + 20 * x, 230 - 17.32 * y
    parts = []
    for line in FANO_LINES:
        (x1, y1), (x2, y2) = point(line[0]), point(line[2])
        parts.append(f"<line x1='{x1}' y1='{y1:.1f}' x2='{x2}' y2='{y2:.1f}' stroke='currentColor' stroke-width='1.4'/>")
    x, y = point(3)
    parts.append(f"<circle cx='{x}' cy='{y:.1f}' r='{point(6)[1] - y:.1f}' fill='none' stroke='var(--sum)' "
                 "stroke-width='1.6' stroke-dasharray='6 5'/>")
    for v in FANO:
        x, y = point(v)
        parts.append(f"<circle cx='{x}' cy='{y:.1f}' r='12' fill='var(--product)'/>"
                     f"<text x='{x}' y='{y + 4.5:.1f}' text-anchor='middle' font-size='13' fill='var(--paper)'>{v}</text>")
    return ("<svg viewBox='24 6 272 240' role='img' aria-label='A triangle with corners 0, 1, 2, midpoints 4, 5, 6 of its "
            "sides, and center 3.  A dashed circle passes through the midpoints.'>" + "".join(parts) + "</svg>")


EXAMPLES = [
    ("Four points on a line",
     r"""<p>We start with a small example. The following matroid has four elements, and any two of them
form a basis. You can think of four different points on a line.</p>""",
     """E = [1, 2, 3, 4]
bases = [{1, 2}, {1, 3}, {1, 4},
         {2, 3}, {2, 4}, {3, 4}]
M = fd.Matroid.from_bases(E, bases)
fd.lattice_of_flats(M)""",
     r"""<p>The value of the last line is shown below the box; here it is a picture of the lattice of flats.
This matroid is called \(U_{2,4}\). Many well-known matroids are built in, so from now on we can
simply write <code>fd.uniform_matroid(2, 4)</code>.</p>"""),

    ("The foundation",
     r"""<p>What is the foundation of this matroid?</p>""",
     """M = fd.uniform_matroid(2, 4)
print(fd.foundation(M))""",
     r"""<p>In words: start with the elements \(0\), \(1\) and \(-1\), which is what \(\mathbb{F}_1^\pm\) stands for.
Add two invertible elements \(x\) and \(y\), and impose the relation \(x+y-1=0\).</p>
<p>What does this have to do with four points on a line? Over a field \(K\), four different points on the
projective line have a cross-ratio \(x\), which can be any element of \(K\) except \(0\) and \(1\). If we set
\(y=1-x\), this is the same thing as a pair of nonzero elements of \(K\) with \(x+y=1\).</p>"""),

    ("Representations",
     r"""<p>This is what happens in general. The representations of a matroid over a field \(K\), up to invertible
row operations and nonzero scalings of the columns, correspond to the morphisms from its foundation to \(K\), i.e.,
to the ways of finding elements of \(K\) that satisfy the relations. For \(U_{2,4}\) and the field with
\(q\) elements, there should be \(q-2\) of them.</p>""",
     """M = fd.uniform_matroid(2, 4)
for q in (2, 3, 4, 5, 7, 8, 9):
    print(q, fd.num_morphisms(M, q))""",
     r"""<p>You can also have the matrices. Here is one of the two representations over the field with four
elements. Its columns are the four points, and \(g\) is an element with \(g^2=g+1\).</p>""",
     """M = fd.uniform_matroid(2, 4)
fd.representations(M, 4)[0]""",
     """<p>Try <code>fd.pappus_matroid()</code> instead of <code>fd.uniform_matroid(2, 4)</code>.</p>"""),

    ("One relation, all fields",
     r"""<p>Here are seven points and six lines. If we count the dashed circle as a seventh line, we get the Fano
matroid. If we don&rsquo;t, we get the non-Fano matroid.</p><figure>@FANO@</figure>""",
     """print(fd.foundation(fd.fano_matroid()))
print(fd.foundation(fd.nonfano_matroid()))""",
     r"""<p>The foundation of the Fano matroid is the field \(\mathbb{F}_2\), in which \(1+1=0\). So the Fano matroid is
representable over a field \(K\) if and only if \(1+1=0\) in \(K\), i.e., if \(K\) has characteristic 2.
The foundation of the non-Fano matroid contains an \(x\) with \(x+x=1\). Since \(K\) contains such an \(x\) exactly when
\(2\) is invertible in \(K\), the non-Fano matroid is representable over precisely the other fields, the ones of
characteristic different from 2.</p>"""),

    ("Two halves of a cube",
     r"""<p>Take the eight vertices of a cube, where four points are dependent if they lie in a plane.
This matroid is called \(R_8\).</p><figure>@CUBE@</figure>""",
     """R8 = fd.oxley_R8()
print(fd.foundation(R8))
print(fd.identify(R8))""",
     r"""<p>There are two elements \(x\) and \(y\) with \(x+x=1\) and \(y+y=1\). In a field both must be
\(\tfrac12\), but the foundation keeps them apart. If you project the cube from one of its vertices, you
get the non-Fano matroid, and its \(\tfrac12\) becomes \(x\) for the vertices of one of the two tetrahedra
in the picture, and \(y\) for those of the other.</p>
<p>The second line of the output says that the foundation is a tensor product of two copies of \(\mathbb{D}\), which is the
name for the foundation of the non-Fano matroid. By a theorem in <a href="@PART1@">Part 1</a>, the foundation of every
matroid with no minor of type \(U_{2,5}\) or \(U_{3,5}\) is a tensor product of copies of just five pastures:
\(\mathbb{F}_2\), \(\mathbb{F}_3\), \(\mathbb{D}\), the foundation \(\mathbb{U}\) of \(U_{2,4}\), and one more, called
\(\mathbb{H}\).</p>"""),

    ("Why is a matroid not representable?",
     r"""<p>The V&aacute;mos matroid has rank 4 and eight elements. It is not representable over any field, and the
program finds a reason.</p>""",
     """V = fd.vamos_matroid()
print(fd.nonrepresentability_certificate(V))
print("Orientable:", fd.is_orientable(V))""",
     r"""<p>These four planes contain the line through 4 and 5. In a vector space, their cross-ratio can
only be 1 if the first two planes or the last two coincide. Here that would put the points 4, 5, 6, 7 in a
common plane, or the points 0, 1, 2, 3, 4, 5. Neither is the case in this matroid.</p>
<p>The foundation also controls the orientations of a matroid: they correspond to the morphisms to the sign
hyperfield, which consists of \(0\), \(1\) and \(-1\). There \(1+1=1\) is allowed, since the sum of two positive numbers
is positive. So this obstruction disappears, and the last line confirms that the V&aacute;mos matroid is orientable.</p>"""),

    ("Tropical representations",
     r"""<p>Maps from the foundation to the tropical hyperfield form a polyhedral fan, the Dressian of the matroid
modulo its lineality space. For five general points on a line, it is the space of trees with five leaves.</p>""",
     """D = fd.reduced_dressian(fd.uniform_matroid(2, 5))
print(D.f_vector())        # the maximal cones, by dimension
print(len(D.rays()))       # the number of rays""",
     r"""<p>Intersect this fan with a sphere centered at the origin and you get the Petersen graph. The 10 rays
give its vertices and the 15 two-dimensional cones give its edges.</p>"""),

    ("Now your own matroid",
     r"""<p>Change the matrix and press Run. The columns are the elements of the matroid, and the entries
are rational numbers. The last lines say over which small fields the matroid is representable. Try changing
<code>fd.matroid_from_matrix(A)</code> to
<code>fd.matroid_from_matrix(A, 3)</code> to reduce the entries modulo 3. Which answers change?
For matrices over extension fields see
<a href="https://github.com/mbaker386/foundations/blob/main/FOUNDATION_TUTORIAL.md#2-constructing-matroids">Section 2
of the tutorial</a>.</p>""",
     """A = [[1, 0, 0, 1, 1, 1],
     [0, 1, 0, 1, 2, 3],
     [0, 0, 1, 1, 4, 9]]
M = fd.matroid_from_matrix(A)
print(fd.identify(M))
for q in (2, 3, 4, 5, 7, 8, 9):
    print(q, fd.is_representable(M, q))""",
     """<p>Or give a list of the dependent triples, in any rank 3 matroid you like. If your list does not define
a matroid, the program tells you why.</p>""",
     """points = [1, 2, 3, 4, 5, 6]
triples = [{1, 2, 3}, {3, 4, 5}, {1, 5, 6}]
M = fd.Matroid.from_nonbases(points, triples, rank=3)
fd.canonical_foundation(M)""", ""),
]


def render_output(items) -> str:
    out = []
    for kind, data in items:
        if kind == "html":
            out.append(f"<div class='rich'>{data}</div>")
        else:
            out.append(f"<pre class='{kind}'>{html.escape(data)}</pre>")
    return "".join(out)


def build(folder: str) -> str:
    env = {}
    exec(RUN_CELL, env)
    body = []
    for title, *parts in EXAMPLES:
        body.append(f"<section><h2>{title}</h2>")
        for i, part in enumerate(parts):
            if i % 2 == 0:
                # keep a formula and the punctuation after it on the same line
                part = re.sub(r"\\\([^()]*?(?:\([^()]*\)[^()]*?)*\\\)[.,;:]", r"<span class='nb'>\g<0></span>", part)
                body.append(part.replace("@CUBE@", cube_svg()).replace("@FANO@", fano_svg()))
                continue
            items = env["run_cell"](part)
            if any(kind == "error" for kind, _data in items):
                raise RuntimeError(f"The example {title!r} fails: {items}")
            rows = part.count("\n") + 1
            body.append("<div class='cell'>"
                        f"<textarea rows='{rows}' spellcheck='false' autocapitalize='off' autocomplete='off' "
                        f"aria-label='Python code: {html.escape(title)}'>{html.escape(part)}</textarea>"
                        "<div class='bar'><button type='button' class='run'>Run</button>"
                        "<button type='button' class='reset' hidden>Undo changes</button>"
                        "<span class='status' role='status'></span></div>"
                        f"<div class='out'>{render_output(items)}</div></div>")
        body.append("</section>")
    with open(os.path.join(HERE, "template.html"), encoding="utf-8") as f:
        page = f.read()
    for key, value in {"@BODY@": "\n".join(body), "@MATHJAX@": MATHJAX, "@BLANK@": BLANK, "@REPO@": REPO,
                       "@PART1@": PART1, "@PART2@": PART2,
                       "@PYODIDE@": json.dumps(PYODIDE), "@RUN_CELL@": json.dumps(RUN_CELL).replace("</", "<\\/")}.items():
        page = page.replace(key, value)
    left = re.findall(r"@[A-Z_0-9]+@", page)
    if left:
        raise RuntimeError(f"unfilled places in the template: {left}")
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "index.html")
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)
    shutil.copy(os.path.join(ROOT, "foundation.py"), folder)
    make_reference.build(folder)                                # reference.html, next to this page
    return path


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    print("wrote", build(sys.argv[1]))
