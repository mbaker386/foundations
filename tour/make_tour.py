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
sys.path.insert(0, ROOT)

PYODIDE = "https://cdn.jsdelivr.net/pyodide/v314.0.1/full/"      # the version that the notebook site uses
MATHJAX = "https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-chtml.js"
SITE = "https://mbaker386.github.io/foundations/"
REPO = "https://github.com/mbaker386/foundations"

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


EXAMPLES = [
    ("Start with a matroid",
     r"""<p>The non-Fano matroid \(F_7^-\) has seven points in the plane, with six lines
of three points. Its foundation has one generator \(x\) and one relation, \(x+x=1\).</p>""",
     """M = fd.nonfano_matroid()
fd.canonical_foundation(M)""",
     r"""<p>A field \(K\) contains such an \(x\) exactly when \(2\) is invertible in \(K\). So the
non-Fano matroid is representable over \(K\) if and only if the characteristic of \(K\) is not 2.
The foundation knows this for all fields at once. It is so common that it has a name,
\(\mathbb{D}\), the dyadic partial field.</p>"""),

    ("Count representations",
     r"""<p>Representations of \(M\) over a field \(K\), up to invertible row operations and
nonzero scalings of individual columns, correspond to maps from the foundation to \(K\). How many are
there for the Pappus matroid over each of these fields?</p>""",
     """M = fd.pappus_matroid()
{q: fd.num_morphisms(M, q) for q in (2, 3, 4, 5, 7, 8, 9)}""",
     """<p>You can also have the matrices. In this one, <code>g</code> is a generator of the
multiplicative group of the field with four elements.</p>""",
     """M = fd.pappus_matroid()
fd.representations(M, 4)[0]""", ""),

    ("Find out why a matroid is not representable",
     r"""<p>The V&aacute;mos matroid is not representable over any field. The program finds a reason.</p>""",
     """V = fd.vamos_matroid()
print(fd.nonrepresentability_certificate(V))
print("Orientable:", fd.is_orientable(V))""",
     r"""<p>These four planes contain the line through 4 and 5. In a vector space, their cross-ratio can
only be 1 if the first two planes or the last two coincide. Here that would put the points 4, 5, 6, 7 in a common plane, or the points 0, 1, 2, 3, 4, 5.
Neither is the case in this matroid.
In the sign hyperfield, \(1+1=1\) is allowed since the sum of two positive numbers is positive.
So this obstruction disappears. A separate computation confirms that the V&aacute;mos matroid is orientable.</p>"""),

    ("Recognize a foundation",
     r"""<p>Take the eight vertices of a cube, where four points are dependent if they lie in a plane.
This matroid is called \(R_8\).</p>""" + "<figure>@CUBE@</figure>",
     """R8 = fd.oxley_R8()
print(fd.identify(R8))
fd.canonical_foundation(R8)""",
     r"""<p>There are two elements \(x\) and \(y\) with \(x+x=1\) and \(y+y=1\). In a field both must be
\(\tfrac12\), but the foundation keeps them apart. If you project the cube from one of its vertices, you
get the non-Fano matroid, and its \(\tfrac12\) becomes \(x\) for the vertices of one of the two tetrahedra
in the picture, and \(y\) for those of the other.</p>"""),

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
                body.append(part.replace("@CUBE@", cube_svg()))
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
    for key, value in {"@BODY@": "\n".join(body), "@MATHJAX@": MATHJAX, "@SITE@": SITE, "@REPO@": REPO,
                       "@PYODIDE@": json.dumps(PYODIDE), "@RUN_CELL@": json.dumps(RUN_CELL).replace("</", "<\\/")}.items():
        page = page.replace(key, value)
    left = re.findall(r"@[A-Z_]+@", page)
    if left:
        raise RuntimeError(f"unfilled places in the template: {left}")
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "index.html")
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)
    shutil.copy(os.path.join(ROOT, "foundation.py"), folder)
    return path


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    print("wrote", build(sys.argv[1]))
