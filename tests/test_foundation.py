"""test_foundation.py -- standalone regression suite for foundation.py.

Run with:  python3 tests/test_foundation.py           (a few seconds)
           python3 tests/test_foundation.py --slow    (adds larger examples)

The expected values for foundations and morphism counts were verified against the Macaulay2 `Matroids`
package with `foundations.m2` (Chen--Zhang, arXiv:2307.14275) on 2026-07-06:
unit-group invariants, hexagon counts, hexagon types, and morphism counts all
agree with M2, and each Python-computed foundation was checked to be
isomorphic *as a pasture* to the re-imported M2 foundation.

This file needs only foundation.py (and its dependencies); it does not need
Macaulay2.  The companion script test_vs_m2.py re-runs the comparison against
the raw M2 ground-truth data (m2_ground_truth.txt) if you want the full
cross-check.
"""

import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import time
import random

import foundation as fd

SLOW = "--slow" in sys.argv

FAILURES = []


def check(label, got, expected):
    ok = (got == expected)
    if not ok:
        FAILURES.append((label, got, expected))
    print(f"  {'ok  ' if ok else 'FAIL'} {label}: {got}" + ("" if ok else f"   (expected {expected})"))
    return ok


# ---------------------------------------------------------------------------
# 1. Foundations of the built-in corpus: M2-verified invariants.
#    (torsion moduli, free rank, #hexagons, hexagon types)
# ---------------------------------------------------------------------------

CORPUS = {
    # name: (builder, torsion, free rank, hexagons, {F3, D, H, U})
    "U(2,4)":   (lambda: fd.uniform_matroid(2, 4),  (2,), 2,  1,   (0, 0, 0, 1)),
    "U(2,5)":   (lambda: fd.uniform_matroid(2, 5),  (2,), 5,  5,   (0, 0, 0, 5)),
    "U(2,6)":   (lambda: fd.uniform_matroid(2, 6),  (2,), 9,  15,  (0, 0, 0, 15)),
    "U(3,6)":   (lambda: fd.uniform_matroid(3, 6),  (2,), 14, 30,  (0, 0, 0, 30)),
    "Fano":     (fd.fano_matroid,                   (),   0,  0,   (0, 0, 0, 0)),
    "non-Fano": (fd.nonfano_matroid,                (2,), 1,  1,   (0, 1, 0, 0)),
    "Pappus":   (fd.pappus_matroid,                 (2,), 7,  11,  (0, 0, 0, 11)),
    "non-Pappus": (fd.nonpappus_matroid,            (2,), 8,  23,  (0, 0, 0, 23)),
    "Vamos":    (fd.vamos_matroid,                  (2,), 20, 76,  (0, 0, 0, 76)),
    "T8":       (fd.t8_matroid,                     (2,), 0,  1,   (1, 0, 0, 0)),
    "BetsyRoss": (fd.betsy_ross_matroid,            (2,), 1,  1,   (0, 0, 0, 1)),
    "AG(2,3)":  (fd.ag23_matroid,                   (6,), 0,  1,   (0, 0, 1, 0)),
    "T_11":     (lambda: fd.elliptic_matroid(11),   (2,), 4,  10,  (0, 0, 0, 10)),
    "T_13":     (lambda: fd.elliptic_matroid(13),   (2,), 5,  21,  (0, 0, 0, 21)),
    "U(3,7)":   (lambda: fd.uniform_matroid(3, 7),  (2,), 28, 105, (0, 0, 0, 105)),
}

print("== foundations of the corpus (invariants verified against Macaulay2) ==")
pastures = {}
for name, (build, tors, free, nhex, types) in CORPUS.items():
    t0 = time.time()
    P = fd.Pasture.from_foundation(fd.foundation(build()), name=name)
    pastures[name] = P
    ht = P.hex_types()
    got = (P.torsion_moduli, P.free_rank, len(P.hexagons), (ht["F3"], ht["D"], ht["H"], ht["U"]))
    check(f"{name} [{time.time()-t0:.1f}s]", got, (tors, free, nhex, types))

# ---------------------------------------------------------------------------
# 2. Foundations vs the built-in pasture library (isomorphism as pastures).
# ---------------------------------------------------------------------------

print("== foundations vs named pastures ==")
check("F(U(2,4)) ~ near-regular U", fd.are_isomorphic(pastures["U(2,4)"], fd.near_regular()), True)
check("F(U(2,5)) ~ u25()", fd.are_isomorphic(pastures["U(2,5)"], fd.u25()), True)
check("F(Fano) ~ F2", fd.are_isomorphic(pastures["Fano"], fd.f2()), True)
check("F(non-Fano) ~ dyadic D", fd.are_isomorphic(pastures["non-Fano"], fd.dyadic()), True)
check("F(T8) ~ F3", fd.are_isomorphic(pastures["T8"], fd.f3()), True)
check("F(AG(2,3)) ~ hexagonal H", fd.are_isomorphic(pastures["AG(2,3)"], fd.hexagonal()), True)
check("F(BetsyRoss) ~ golden G", fd.are_isomorphic(pastures["BetsyRoss"], fd.golden()), True)
check("F(T_11) ~ t11_foundation()", fd.are_isomorphic(pastures["T_11"], fd.t11_foundation()), True)
check("gf(2) ~ F2", fd.are_isomorphic(fd.gf(2), fd.f2()), True)
check("gf(3) ~ F3", fd.are_isomorphic(fd.gf(3), fd.f3()), True)
check("F(U(2,4)) !~ dyadic", fd.are_isomorphic(pastures["U(2,4)"], fd.dyadic()), False)

# ---------------------------------------------------------------------------
# 3. Morphism counts (all verified against Macaulay2's `morphisms`).
#    |Mor(F_M, Q)| counts rescaling classes of representations of M over Q;
#    Q = S counts orientation (reorientation-plus-rescaling) classes.
# ---------------------------------------------------------------------------

MOR_COUNTS = [
    # (matroid, target builder, target label, expected count)
    ("U(2,4)", fd.gf(5), "GF(5)", 3),
    ("U(2,4)", fd.gf(8), "GF(8)", 6),
    ("U(2,4)", fd.sign(), "S", 3),
    ("U(2,4)", fd.dyadic(), "D", 3),
    ("U(2,4)", fd.hexagonal(), "H", 2),
    ("U(2,4)", fd.near_regular(), "U", 6),
    ("U(2,5)", fd.gf(7), "GF(7)", 20),
    ("U(2,5)", fd.sign(), "S", 12),
    ("U(2,6)", fd.gf(8), "GF(8)", 120),
    ("U(3,6)", fd.gf(8), "GF(8)", 390),
    ("U(3,6)", fd.sign(), "S", 372),
    ("Fano", fd.gf(2), "GF(2)", 1),
    ("Fano", fd.gf(4), "GF(4)", 1),
    ("Fano", fd.gf(5), "GF(5)", 0),
    ("Fano", fd.sign(), "S", 0),
    ("non-Fano", fd.gf(3), "GF(3)", 1),
    ("non-Fano", fd.gf(2), "GF(2)", 0),
    ("Pappus", fd.gf(8), "GF(8)", 18),
    ("Pappus", fd.sign(), "S", 18),
    ("non-Pappus", fd.gf(8), "GF(8)", 0),
    ("non-Pappus", fd.sign(), "S", 36),
    ("Vamos", fd.gf(8), "GF(8)", 0),
    ("Vamos", fd.sign(), "S", 2688),
    ("T8", fd.gf(3), "GF(3)", 1),
    ("T8", fd.gf(5), "GF(5)", 0),
    ("BetsyRoss", fd.gf(4), "GF(4)", 2),
    ("BetsyRoss", fd.gf(5), "GF(5)", 1),
    ("BetsyRoss", fd.sign(), "S", 2),
    ("AG(2,3)", fd.gf(3), "GF(3)", 1),
    ("AG(2,3)", fd.gf(4), "GF(4)", 2),
    ("AG(2,3)", fd.sign(), "S", 0),
    ("T_11", fd.gf(7), "GF(7)", 5),
    ("T_11", fd.sign(), "S", 5),
    ("T_13", fd.gf(7), "GF(7)", 2),
    ("T_13", fd.gf(8), "GF(8)", 3),
    ("T_13", fd.sign(), "S", 6),
]

print("== morphism counts (verified against Macaulay2) ==")
for name, Q, qlab, expected in MOR_COUNTS:
    t0 = time.time()
    got = len(fd.morphisms(pastures[name], Q))
    check(f"|Mor(F({name}), {qlab})| [{time.time()-t0:.1f}s]", got, expected)

if SLOW:
    print("== slow benchmarks ==")
    t0 = time.time()
    got = len(fd.morphisms(pastures["U(3,7)"], fd.gf(7)))
    check(f"|Mor(F(U(3,7)), GF(7))| [{time.time()-t0:.0f}s]", got, 120)
    t0 = time.time()
    got = len(fd.morphisms(pastures["U(3,7)"], fd.gf(8)))
    check(f"|Mor(F(U(3,7)), GF(8))| [{time.time()-t0:.0f}s]", got, 1200)
    for p, tors, free, nhex in [(17, (2,), 7, 66), (19, (2,), 8, 105)]:
        t0 = time.time()
        P = fd.Pasture.from_foundation(fd.foundation(fd.elliptic_matroid(p)))
        ht = P.hex_types()
        check(f"F(T_{p}) [{time.time()-t0:.0f}s]",
              (P.torsion_moduli, P.free_rank, len(P.hexagons)), (tors, free, nhex))

# ---------------------------------------------------------------------------
# 4. Orientability and representability helpers.
# ---------------------------------------------------------------------------

print("== orientability / representability ==")
check("is_orientable(Vamos)", fd.is_orientable(fd.vamos_matroid()), True)
check("is_orientable(Fano)", fd.is_orientable(fd.fano_matroid()), False)
check("is_orientable(non-Pappus)", fd.is_orientable(fd.nonpappus_matroid()), True)
check("is_representable(Fano, GF(2))", fd.is_representable(fd.fano_matroid(), fd.gf(2)), True)
check("non-Pappus not representable over GF(q<=8)",
      any(fd.is_representable(pastures["non-Pappus"], fd.gf(q)) for q in (2, 3, 4, 5, 7, 8)), False)
check("Mor(P, Krasner) always a single morphism", len(fd.morphisms(pastures["Pappus"], fd.krasner())), 1)

# ---------------------------------------------------------------------------
# 5. Internal linear algebra self-test (SNF with transform vs sympy).
# ---------------------------------------------------------------------------

print("== integer linear algebra self-test ==")
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
random.seed(20260706)
bad = 0
for _ in range(40):
    m = random.randint(1, 7)
    n = random.randint(1, 14)
    A = [[random.randint(-8, 8) for _ in range(n)] for _ in range(m)]
    diag, U = fd._snf_diag_with_row_transform(A)
    ref = smith_normal_form(sp.Matrix(A), domain=sp.ZZ)
    refd = sorted(abs(int(ref[i, i])) for i in range(min(m, n)))
    if sorted(d for d in diag if d) != sorted(d for d in refd if d) or abs(sp.Matrix(U).det()) != 1:
        bad += 1
check("randomized SNF cross-check (40 matrices)", bad, 0)

# ---------------------------------------------------------------------------
# 6. Parser and presentation round-trips.
# ---------------------------------------------------------------------------

print("== parser / presentations ==")
H1 = fd.presented_pasture(name="H'", generators=["z"], additive_relations=["z^2 - z + 1 = 0"],
                          multiplicative_relations=["z^3 = -1"])
check("z^2 - z + 1 = 0 with z^3 = -1 gives the hexagonal pasture", fd.are_isomorphic(H1, fd.hexagonal()), True)
H0 = fd.presented_pasture(name="H0", generators=["z"], additive_relations=["z^2 - z + 1 = 0"])
check("without z^3 = -1 the additive relation alone does NOT give H", fd.are_isomorphic(H0, fd.hexagonal()), False)
D1 = fd.presented_pasture(name="D'", generators=["x"], additive_relations=["x - 1 = 1"])
check("x - 1 = 1 gives the dyadic pasture", fd.are_isomorphic(D1, fd.dyadic()), True)
F3b = fd.presented_pasture(name="F3'", generators=[], additive_relations=["-1 - 1 - 1"])
check("-1 - 1 - 1 gives F_3", fd.are_isomorphic(F3b, fd.f3()), True)
check("specific_pasture('V') ~ F(U(2,5))", fd.are_isomorphic(fd.specific_pasture("V"), pastures["U(2,5)"]), True)
check("specific_pasture('S') has 2 fundamental elements", len(fd.sign().fundamental_elements), 2)

# ---------------------------------------------------------------------------
# 7. Reduced (T1) generating set: identities and lattice-equality gates.
# ---------------------------------------------------------------------------

print("== reduced (T1) generating set ==")
check("telescoping identities (symbolic, 200 random pencils)", fd.verify_t1_identities(200), True)
GATE = [("U(3,6)", fd.uniform_matroid(3, 6)), ("Pappus", fd.pappus_matroid()),
        ("Vamos", fd.vamos_matroid()), ("AG(2,3)", fd.ag23_matroid()),
        ("T_11", fd.elliptic_matroid(11))]
if SLOW:
    GATE.append(("T_13", fd.elliptic_matroid(13)))
for nm, M in GATE:
    check(f"lattice equality reduced == full: {nm}", fd.verify_t1_reduction(M), True)
for nm, M in [("non-Fano", fd.nonfano_matroid()), ("U(2,5)", fd.uniform_matroid(2, 5))]:
    Pr = fd.Pasture.from_foundation(fd.foundation(M, t1_mode="reduced"))
    Pf = fd.Pasture.from_foundation(fd.foundation(M, t1_mode="full"))
    check(f"reduced/full give isomorphic foundations: {nm}", fd.are_isomorphic(Pr, Pf), True)

# ---------------------------------------------------------------------------
# 8. Projection functionals: every relation must project to the identity.
# ---------------------------------------------------------------------------

print("== cokernel projection functionals ==")
for nm in ("U(3,6)", "Pappus", "Vamos", "AG(2,3)", "T_11", "T_13"):
    M = CORPUS[nm][0]()
    F = fd.foundation(M)
    G = fd.SmithCokernelGroup.from_sparse_relations(len(F.generators), F.relation_rows_sparse())
    one = G.one()
    ok = all(G.project_items(tuple(d.items())) == one for d in F.relation_rows_sparse())
    check(f"all relations project to 1: {nm}", ok, True)

if SLOW:
    print("== large elliptic benchmarks ==")
    for p, free, nhex in [(23, 10, 231), (29, 13, 595)]:
        t0 = time.time()
        CF = fd.canonical_foundation(fd.elliptic_matroid(p))
        check(f"F(T_{p}) [{time.time()-t0:.0f}s]",
              (tuple(CF.unit_group.torsion_moduli), CF.unit_group.free_rank, CF.num_hexagons()),
              ((2,), free, nhex))

# ---------------------------------------------------------------------------
# 9. Rich display layer: well-formedness of LaTeX/HTML output.
# ---------------------------------------------------------------------------

print("== rich display layer ==")

def balanced(s):
    return s.count("{") == s.count("}") and s.count("\\left") == s.count("\\right")

lx = pastures["U(2,4)"].latex()
check("F(U(2,4)) latex", balanced(lx) and "\\mathbb{F}_1^{\\pm}(x, y)" in lx and "x + y - 1" in lx, True)
lx = fd.hexagonal().latex()
check("hexagonal latex uses t^3 = -1", balanced(lx) and "^{3} = -1" in lx, True)
lx = fd.gf(7).latex()
check("gf(7) latex", balanced(lx) and "^{3} = -1" in lx, True)
lx = fd.canonical_foundation(fd.ag23_matroid()).latex()
check("F(AG(2,3)) latex balanced (Z/6 torsion)", balanced(lx), True)
lr = fd.foundation(fd.nonfano_matroid())._repr_latex_()
check("raw foundation _repr_latex_", lr is not None and "x + x - 1" in lr, True)
mor = fd.morphisms(pastures["U(2,4)"], fd.gf(5))[0]
check("morphism latex", balanced(mor.latex()) and "\\mapsto" in mor.latex(), True)
html = fd.foundation(fd.elliptic_matroid(13))._repr_html_()
check("large raw foundation renders a summary card", "Foundation of" in html, True)

# ---------------------------------------------------------------------------
# 10. Provenance, variable dictionary, multiline display.
# ---------------------------------------------------------------------------

print("== provenance and variable dictionary ==")
CFu = fd.canonical_foundation(fd.uniform_matroid(2, 4))
prov = CFu.hexagon_provenance(0)
check("U(2,4) hexagon provenance", (len(prov), prov[0]["hyperplanes"], sorted(prov[0]["flat"])), (1, (0, 1, 2, 3), []))
check("describe_hyperplanes lists H0", "H0 = {1}" in CFu.raw.describe_hyperplanes(), True)
expr = CFu.variable_expressions()
check("U(2,4) variable dictionary has x and y", sorted(expr) == ["x", "y"], True)
CF11 = fd.canonical_foundation(fd.elliptic_matroid(11))
e11 = CF11.variable_expressions()   # internal asserts re-verify every expression
check("F(T_11) variable dictionary: 4 entries, all single cross-ratios",
      (len(e11), all(len(t) == 1 for t, _res in e11.values())), (4, True))
ea = fd.canonical_foundation(fd.ag23_matroid()).variable_expressions()
check("F(AG(2,3)) torsion generator expressed in cross-ratios", "t" in ea and len(ea["t"][0]) >= 1, True)
lx = fd.canonical_foundation(fd.uniform_matroid(3, 6)).latex()
check("long presentations break into aligned lines",
      "\\begin{aligned}" in lx and lx.count("{") == lx.count("}"), True)
check("hexagon table shows provenance column", "from modular quadruple" in CF11._repr_html_(), True)

# ---------------------------------------------------------------------------
# 11. Explicit representations and chirotopes.
# ---------------------------------------------------------------------------

print("== representations and chirotopes ==")
reps = fd.representations(fd.fano_matroid(), 2)
check("fano over GF(2): one representation, fully verified", (len(reps), reps[0].verified), (1, "full"))
reps = fd.representations(fd.uniform_matroid(2, 4), 5)
check("U(2,4) over GF(5): 3 matrices, all verified", (len(reps), all(r.verified == "full" for r in reps)), (3, True))
reps = fd.representations(fd.t8_matroid(), 3)
check("T8 over GF(3): 1 matrix verified", (len(reps), reps[0].verified), (1, "full"))
reps = fd.representations(fd.ag23_matroid(), 4)
check("AG(2,3) over GF(4): 2 matrices verified", (len(reps), all(r.verified == "full" for r in reps)), (2, True))
chs = fd.orientations(fd.uniform_matroid(2, 4))
check("U(2,4): 3 chirotopes, exchange + GP verified",
      (len(chs), all(c.verified == "exchange + 3-term GP" for c in chs)), (3, True))
check("fano: no orientations", len(fd.orientations(fd.fano_matroid())), 0)
ch = fd.orientations(fd.vamos_matroid(), max_results=1)[0]
check("Vamos: verified chirotope on 65 bases", (len(ch.signs), ch.verified), (65, "exchange + 3-term GP"))
check("chirotope string length = C(8,4)", len(ch.chirotope_string()), 70)

# ---------------------------------------------------------------------------
# 12. JSON round trips.
# ---------------------------------------------------------------------------

print("== JSON serialization ==")
M = fd.pappus_matroid()
M2 = fd.from_json(fd.to_json(M))
check("matroid JSON round trip", sorted(map(sorted, M.bases)) == sorted(map(sorted, M2.bases)), True)
P = fd.hexagonal()
P2 = fd.from_json(fd.to_json(P))
check("pasture JSON round trip (exact + iso)",
      (P2.torsion_moduli, P2.fundamental_pairs == P.fundamental_pairs, fd.are_isomorphic(P, P2)),
      ((6,), True, True))
rec = fd.from_json(fd.to_json(fd.foundation(fd.elliptic_matroid(11))))
check("foundation JSON: pasture + provenance survive",
      (rec.pasture.free_rank, len(rec.hexagon_provenance), len(fd.morphisms(rec.pasture, fd.gf(7)))),
      (4, 10, 5))

# ---------------------------------------------------------------------------
# 13. Tropical Hom and the reduced Dressian.
# ---------------------------------------------------------------------------

print("== tropical Hom / reduced Dressian ==")
Ft = fd.tropical_hom(fd.near_regular())
check("Hom(U, T) is the tropical line",
      (Ft.f_vector(), sorted(Ft.rays())), ({1: 3}, [(-1, -1), (0, 1), (1, 0)]))
check("Hom(U, T) verifies", Ft.verify(), True)
Ft = fd.tropical_hom(fd.dyadic())
check("Hom(D, T) is the ray v(x) <= 0", (Ft.f_vector(), Ft.rays()), ({1: 1}, [(-1,)]))
for P in (fd.hexagonal(), fd.gf(7), fd.f2()):
    Ft = fd.tropical_hom(P)
    check(f"Hom({P.name}, T) is a point", (Ft.dim(), len(Ft.cones)), (0, 1))
t0 = time.time()
Ft = fd.reduced_dressian(fd.uniform_matroid(2, 5))
check(f"Dr^red(U(2,5)) = tree space on 5 leaves [{time.time()-t0:.1f}s]",
      (Ft.f_vector(), len(Ft.rays()), Ft.verify()), ({2: 15}, 10, True))
t0 = time.time()
Ft = fd.reduced_dressian(fd.uniform_matroid(2, 6))
check(f"Dr^red(U(2,6)) = tree space on 6 leaves [{time.time()-t0:.1f}s]",
      (Ft.f_vector(), len(Ft.rays()), Ft.verify()), ({3: 105}, 25, True))
for p, m in [(11, 5), (13, 6)]:
    t0 = time.time()
    Ft = fd.reduced_dressian(fd.elliptic_matroid(p))
    check(f"Dr^red(T_{p}): 1-dimensional fan with {m} rays [{time.time()-t0:.1f}s]",
          (Ft.dim(), Ft.f_vector(), len(Ft.rays()), Ft.verify()),
          (1, {1: m}, m, True))

if SLOW:
    for p, m in [(17, 8), (19, 9)]:
        t0 = time.time()
        Ft = fd.reduced_dressian(fd.elliptic_matroid(p))
        check(f"Dr^red(T_{p}): 1-dimensional fan with {m} rays [{time.time()-t0:.0f}s]",
              (Ft.dim(), len(Ft.rays()), Ft.verify()), (1, m, True))

# ---------------------------------------------------------------------------
# 14. Matroid operations (verified against Macaulay2).
# ---------------------------------------------------------------------------

print("== matroid operations ==")
def _bset(M): return {frozenset(B) for B in M.bases}
check("dual(dual(pappus)) == pappus", fd.matroids_are_equal(fd.dual_matroid(fd.dual_matroid(fd.pappus_matroid())), fd.pappus_matroid()), True)
check("dual(fano) has 28 bases of rank 4", (fd.dual_matroid(fd.fano_matroid()).rank_M, len(fd.dual_matroid(fd.fano_matroid()).bases)), (4, 28))
check("deletion(pappus,{0,1}): 31 bases (M2-verified)", len(fd.deletion(fd.pappus_matroid(), {0, 1}).bases), 31)
check("contraction(vamos,{0}): 32 bases (M2-verified)", len(fd.contraction(fd.vamos_matroid(), {0}).bases), 32)
check("contraction(fano,{3}): 12 bases (M2-verified)", len(fd.contraction(fd.fano_matroid(), {3}).bases), 12)
u36_0 = fd.Matroid.from_bases(ground=range(6), bases=[{a, b, c} for a in range(6) for b in range(a+1, 6) for c in range(b+1, 6)])
check("minor(U36, contract 2, delete 1) == U(2,4)-shaped (M2-verified)",
      (fd.minor(u36_0, contract={2}, delete={1}).rank_M, len(fd.minor(u36_0, contract={2}, delete={1}).bases)), (2, 6))
u23 = fd.uniform_matroid(2, 3)
ts = fd.two_sum(u23, u23, 1, 1)
check("two_sum(U23,U23) == U(3,4) (M2: iso to parallelConnection\\0)", (ts.rank_M, len(ts.ground), len(ts.bases)), (3, 4, 4))
check("flats(fano): 16 flats (M2-verified)", len(fd.flats(fd.fano_matroid())), 16)
check("circuits(vamos): 41 circuits (M2-verified)", len(fd.circuits(fd.vamos_matroid())), 41)
check("direct_sum ranks and sizes", (lambda D: (D.rank_M, len(D.ground), len(D.bases)))(fd.direct_sum(fd.uniform_matroid(1, 2), fd.uniform_matroid(1, 2))), (2, 4, 4))

# ---------------------------------------------------------------------------
# 15. Universal cross-ratios.
# ---------------------------------------------------------------------------

print("== universal cross-ratios ==")
for Mx in (fd.elliptic_matroid(11), fd.ag23_matroid()):
    CFx = fd.canonical_foundation(Mx)
    Gx = CFx.unit_group
    names = list(fd._cf_as_pasture(CFx).free_basis_names)
    ok = True
    for nm, (terms, residual) in CFx.variable_expressions().items():
        combo = Gx.one()
        for c, ((h1, h2, h3, h4), slot) in terms:
            cr = CFx.cross_ratio(h1, h2, h3, h4) if slot == 0 else CFx.cross_ratio(h1, h3, h2, h4)
            combo = Gx.add(combo, fd._g_scale(Gx, cr, c))
        combo = Gx.add(combo, residual)
        if nm in names:
            tgt = (0,) * Gx.ntors + tuple(1 if k == names.index(nm) else 0 for k in range(Gx.free_rank))
        else:
            i = Gx.torsion_basis_names.index(nm)
            tgt = tuple(1 if k == i else 0 for k in range(Gx.ntors)) + (0,) * Gx.free_rank
        ok &= (combo == tgt)
    check(f"cross_ratio inverts the variable dictionary: {Mx.name}", ok, True)
CFx = fd.canonical_foundation(fd.uniform_matroid(3, 6))
check("element form == hyperplane form (U(3,6))",
      CFx.cross_ratio(2, 3, 4, 5, J=[1]) == CFx.cross_ratio({1, 2}, {1, 3}, {1, 4}, {1, 5}), True)
CFq = fd.canonical_foundation(fd.elliptic_matroid(11))
Pq = fd.Pasture.from_foundation(CFq)
qd = CFq.raw.raw_pair_provenance[0][1]
check("(cr(H1,H2;H3,H4), cr(H1,H3;H2,H4)) is a fundamental pair",
      (CFq.cross_ratio(*qd), CFq.cross_ratio(qd[0], qd[2], qd[1], qd[3])) in set(Pq.fundamental_pairs), True)

# ---------------------------------------------------------------------------
# 16. Minor functoriality: induced morphisms F(N) -> F(M).
# ---------------------------------------------------------------------------

print("== minor functoriality ==")
phi = fd.minor_hom(fd.uniform_matroid(2, 5), delete={5})
check("F(U24) -> F(U25) is a pasture morphism", phi.is_pasture_morphism(), True)
phi2 = fd.minor_hom(fd.uniform_matroid(3, 6), contract={1})
check("F(U25) -> F(U36) is a pasture morphism", phi2.is_pasture_morphism(), True)
check("trivial minor induces an automorphism", fd.minor_hom(fd.pappus_matroid()).is_isomorphism(), True)
P25, P36 = phi2.source, phi2.target
sig25 = {tuple(m.torsion_generator_images) + tuple(m.free_generator_images) for m in fd.morphisms(P25, fd.gf(4))}
ok = True
for psi in fd.morphisms(P36, fd.gf(4)):
    timg = tuple(psi.apply(phi2.apply(tuple(1 if k == i else 0 for k in range(P25.ntors)) + (0,) * P25.free_rank)) for i in range(P25.ntors))
    fimg = tuple(psi.apply(phi2.apply((0,) * P25.ntors + tuple(1 if k == i else 0 for k in range(P25.free_rank)))) for i in range(P25.free_rank))
    ok &= (timg + fimg) in sig25
check("GF(4)-representations of U(3,6) restrict to U(2,5) through the induced hom", ok, True)

# ---------------------------------------------------------------------------
# 17. Matroid operations II (all M2-verified).
# ---------------------------------------------------------------------------

print("== matroid operations II ==")
fanoM = fd.fano_matroid()
check("nonbases(fano)", len(fd.nonbases(fanoM)), 7)
check("cocircuits(fano)", len(fd.cocircuits(fanoM)), 7)
check("fundamental_circuit(fano,{0,1},6)", sorted(fd.fundamental_circuit(fanoM, {0, 1}, 6)), [0, 1, 6])
B0 = sorted(fanoM.bases[0])
check("fundamental_cocircuit is a cocircuit", fd.fundamental_cocircuit(fanoM, B0, B0[0]) in set(fd.cocircuits(fanoM)), True)
check("is_matroid_bases(fano)", fd.is_matroid_bases(fanoM.ground, fanoM.bases), True)
check("is_matroid_bases(corrupted fano)", fd.is_matroid_bases(fanoM.ground, list(fanoM.bases)[:-3]), False)
check("is_matroid_circuits(U(2,4))", fd.is_matroid_circuits(fd.uniform_matroid(2, 4).ground, fd.circuits(fd.uniform_matroid(2, 4))), True)
check("dependence test", (fd.is_dependent(fanoM, {0, 1, 6}), fd.is_independent(fanoM, {0, 1, 2})), (True, True))
check("connectivity", (fd.is_connected(fanoM), fd.is_connected(fd.direct_sum(fd.uniform_matroid(1, 2), fd.uniform_matroid(1, 2))),
                        len(fd.components(fd.direct_sum(fd.uniform_matroid(1, 2), fd.uniform_matroid(1, 2))))), (True, False, 2))
check("3-connectivity (fano, wheel(3))", (fd.is_3_connected(fanoM), fd.is_3_connected(fd.wheel(3))), (True, True))
check("wheels and whirls (bases counts, M2-verified)",
      (len(fd.wheel(3).bases), len(fd.wheel(4).bases), len(fd.whirl(3).bases), len(fd.whirl(4).bases)), (16, 45, 17, 46))
check("PG(2,2) ~ fano", fd.matroids_are_isomorphic(fd.projective_geometry(2, 2), fanoM), True)
check("affine_geometry(2,3) ~ catalogue AG(2,3)", fd.matroids_are_isomorphic(fd.affine_geometry(2, 3), fd.ag23_matroid()), True)
check("quick iso test", (fd.quick_are_isomorphic(fd.pappus_matroid(), fd.nonpappus_matroid()),
                          fd.quick_are_isomorphic(fd.wheel(3), fd.graphic_matroid(4, [(a, b) for a in range(4) for b in range(a + 1, 4)]))), (False, True))
check("has_minor (M2-verified)", (fd.has_minor(fd.pappus_matroid(), fd.uniform_matroid(2, 4)),
                                   fd.has_minor(fanoM, fd.uniform_matroid(2, 4))), (True, False))
check("binary/ternary/regular", (fd.is_binary(fanoM), fd.is_ternary(fanoM), fd.is_binary(fd.nonfano_matroid()),
                                  fd.is_ternary(fd.nonfano_matroid()), fd.is_regular(fd.r10_matroid()), fd.is_regular(fd.uniform_matroid(2, 4))),
      (True, False, False, True, True, False))
check("positively orientable (M2-verified)", (fd.is_positively_orientable(fd.uniform_matroid(2, 4)),
                                               fd.is_positively_orientable(fanoM), fd.is_positively_orientable(fd.nonfano_matroid()),
                                               fd.is_positively_orientable(fd.wheel(3))), (True, False, False, False))
L = fd.lattice_of_flats(fanoM)
check("lattice of flats (fano): 16 flats, 35 covers, SVG",
      (L.num_flats(), len(L.covers), "<svg" in L._repr_html_()), (16, 35, True))
check("flats(pappus) count (M2-verified)", len(fd.flats(fd.pappus_matroid())), 29)

# ---------------------------------------------------------------------------
# 18. Pasture operations: counting, subpastures, products, tensor products,
#     universal rings, GRS lifts, rigidity.
# ---------------------------------------------------------------------------

print("== pasture operations ==")
U = fd.near_regular()
check("num_morphisms(U, GF(5)) / num_isomorphisms(U, U)",
      (fd.num_morphisms(U, fd.gf(5)), fd.num_isomorphisms(U, U), len(fd.automorphisms(fd.hexagonal()))), (3, 6, 2))
subU, inclU = fd.fundamental_sub_pasture(U)
check("FE-subpasture of a foundation is the foundation", (fd.are_isomorphic(subU, U), inclU.is_pasture_morphism()), (True, True))
FM = pastures["U(2,4)"]
FN = pastures["non-Fano"]
Tens = fd.tensor_product(FM, FN)
Fds = fd.Pasture.from_foundation(fd.foundation(fd.direct_sum(fd.uniform_matroid(2, 4), fd.nonfano_matroid())))
check("BJL: F(M (+) N) ~ F(M) (x) F(N)", fd.are_isomorphic(Tens, Fds), True)
u24a = fd.Matroid.from_bases(ground=range(4), bases=[{a, b} for a in range(4) for b in range(a + 1, 4)])
Fts = fd.Pasture.from_foundation(fd.foundation(fd.two_sum(fd.nonfano_matroid(), u24a, 0, 0)))
check("BJL: F(2-sum) ~ tensor product", fd.are_isomorphic(Fts, fd.tensor_product(FN, FM)), True)
PR = fd.pasture_product(fd.dyadic(), fd.sign())
FPk = fd.fiber_product(fd.morphisms(fd.dyadic(), fd.krasner())[0], fd.morphisms(fd.sign(), fd.krasner())[0])
check("product == fiber product over Krasner (M2-verified construction)",
      (fd.are_isomorphic(PR, FPk), PR.torsion_moduli, PR.free_rank, len(PR.hexagons)), (True, (2, 2), 1, 2))
f1P = fd.morphisms(fd.f1(), FM)[0]
f1Q = fd.morphisms(fd.f1(), FN)[0]
check("fiber coproduct over F1pm == tensor product", fd.are_isomorphic(fd.fiber_coproduct(f1P, f1Q), Tens), True)
for P, q, expect in [(U, 5, 3), (fd.hexagonal(), 7, 2), (fd.golden(), 5, 1)]:
    check(f"universal ring of {P.name}: GF({q})-points == |Mor|",
          (fd.universal_ring(P).count_points(q), fd.num_morphisms(P, fd.gf(q))), (expect, expect))
# Definition 2.5 of Baker--Lorscheid, "Lift theorems ...", keeps -1 = 1, so
# GF(4) is its own GRS lift.  (Versions before 2026.12.31.2 dropped (G1) and
# (G5), and this suite wrongly asserted that the lift is hexagonal.)
L4, c4 = fd.grs_lift(fd.gf(4))
check("GF(4) is its own GRS lift", (fd.are_isomorphic(L4, fd.gf(4)), c4.is_isomorphism()), (True, True))
L45, c45 = fd.grs_lift(fd.pasture_product(fd.gf(4), fd.gf(5)))
check("GRS lift of GF(4) x GF(5) is the golden ratio partial field (Example 2.6)",
      (fd.are_isomorphic(L45, fd.golden()), c45.is_pasture_morphism()), (True, True))
L3, _c = fd.grs_lift(fd.f3())
LU, _c = fd.grs_lift(U)
check("GRS lift fixes F3 and U", (fd.are_isomorphic(L3, fd.f3()), fd.are_isomorphic(LU, U)), (True, True))
check("rigidity", (fd.is_rigid(fd.gf(7)), fd.is_rigid(fd.hexagonal()), fd.is_rigid(U),
                    fd.is_rigid(fd.Pasture.from_foundation(fd.foundation(fd.fano_matroid())))), (True, True, False, True))
check("pasture orientability", (fd.is_orientable_pasture(U), fd.is_orientable_pasture(fd.f2())), (True, False))

# ---------------------------------------------------------------------------
# 19. Flats presentation (BLZ FP2 Thm 5.9), hexagon pictures, Oxley matroids,
#     and the optimized reduced Dressian.
# ---------------------------------------------------------------------------

print("== flats presentation and round 6 additions ==")
for nm, Mx in [("U(2,5)", fd.uniform_matroid(2, 5)), ("fano", fd.fano_matroid()),
               ("AG(2,3)", fd.ag23_matroid()), ("nonfano", fd.nonfano_matroid()),
               ("whirl(3)", fd.whirl(3))]:
    check(f"flats presentation ~ incidence presentation: {nm}",
          fd.are_isomorphic(fd.flats_foundation(Mx), fd.Pasture.from_foundation(fd.foundation(Mx))), True)
Pu = pastures["U(2,4)"]
check("hexagon SVG renders with BL cycle structure",
      ("<svg" in Pu.show_hexagons(), len(fd._hexagon_cycle(Pu, 0))), (True, 6))
check("small pasture cards embed hexagon pictures", "<svg" in Pu._repr_html_(), True)
Q6, P6 = fd.oxley_Q6(), fd.oxley_P6()
check("Oxley chain: Q6 relaxes to P6, P6 to U(3,6)",
      (fd.matroids_are_isomorphic(fd.relaxation(Q6, {1, 2, 3}), P6),
       fd.matroids_are_isomorphic(fd.relaxation(P6, {1, 2, 3}), fd.uniform_matroid(3, 6))), (True, True))
check("F(Q6) ~ V and F(P6) ~ F(U(2,6))  [BLZ FP2]",
      (fd.are_isomorphic(fd.Pasture.from_foundation(fd.foundation(Q6)), fd.u25()),
       fd.are_isomorphic(fd.Pasture.from_foundation(fd.foundation(P6)),
                          fd.Pasture.from_foundation(fd.foundation(fd.uniform_matroid(2, 6))))), (True, True))
check("Q6 and P6 are 3-connected", (fd.is_3_connected(Q6), fd.is_3_connected(P6)), (True, True))
check("oxley_AG32 is the binary affine cube",
      (fd.oxley_AG32().rank_M, len(fd.oxley_AG32().ground), fd.is_binary(fd.oxley_AG32())), (4, 8, True))
t0 = time.time()
Ft = fd.reduced_dressian(fd.uniform_matroid(2, 6))
check(f"optimized Dressian still exact: U(2,6) [{time.time()-t0:.1f}s]",
      (Ft.f_vector(), len(Ft.rays()), Ft.verify()), ({3: 105}, 25, True))

# ---------------------------------------------------------------------------
# 20. Oxley-appendix matroids (verified against the appendix's own facts).
# ---------------------------------------------------------------------------

print("== Oxley matroids ==")
R6 = fd.oxley_R6()
check("R6 = U24 +_2 U24; not 3-connected; relaxes to P6",
      (fd.matroids_are_isomorphic(R6, fd.two_sum(fd.uniform_matroid(2, 4), fd.uniform_matroid(2, 4), 1, 1)),
       fd.is_3_connected(R6), fd.matroids_are_isomorphic(fd.relaxation(R6, {1, 2, 3}), fd.oxley_P6())),
      (True, False, True))
AG = fd.oxley_AG32()
e0 = sorted(AG.ground)[0]
check("AG(3,2): deletion F7*, contraction F7",
      (fd.matroids_are_isomorphic(fd.deletion(AG, {e0}), fd.dual_matroid(fd.fano_matroid())),
       fd.matroids_are_isomorphic(fd.contraction(AG, {e0}), fd.fano_matroid())), (True, True))
R8 = fd.oxley_R8()
chs = [H for H in AG.hyperplanes() if len(H) == 4]
pr = next((a, b) for a in chs for b in chs if a != b and not (a & b))
check("R8 = AG(3,2) with two disjoint CHs relaxed; ternary; self-dual",
      (fd.matroids_are_isomorphic(fd.relaxation(fd.relaxation(AG, pr[0]), pr[1]), R8),
       fd.is_ternary(R8), fd.matroids_are_isomorphic(R8, fd.dual_matroid(R8))), (True, True, True))
S8 = fd.oxley_S8()
dels = [e for e in S8.ground if fd.matroids_are_isomorphic(fd.deletion(S8, {e}), fd.dual_matroid(fd.fano_matroid()))]
cons = [e for e in S8.ground if fd.matroids_are_isomorphic(fd.contraction(S8, {e}), fd.fano_matroid())]
check("S8: binary; unique x with S8\\x=F7*, unique y!=x with S8/y=F7",
      (fd.is_binary(S8), len(dels), len(cons), dels[0] != cons[0]), (True, 1, 1, True))
check("Q8 and AG(3,2)' non-representable over GF(2..4)",
      (all(not fd.is_representable(fd.oxley_Q8(), fd.gf(q)) for q in (2, 3, 4)),
       all(not fd.is_representable(fd.oxley_AG32_prime(), fd.gf(q)) for q in (2, 3, 4))), (True, True))
L8 = fd.oxley_L8()
check("L8: GF(5) yes, GF(3)/GF(4) no; self-dual",
      (fd.is_representable(L8, fd.gf(5)), fd.is_ternary(L8), fd.is_representable(L8, fd.gf(4)),
       fd.matroids_are_isomorphic(L8, fd.dual_matroid(L8))), (True, False, False, True))
P8 = fd.oxley_P8()
check("P8: ternary, GF(5) yes, not binary, not near-regular; P8= : GF(5) yes GF(4) no",
      (fd.is_ternary(P8), fd.is_representable(P8, fd.gf(5)), fd.is_binary(P8),
       fd.has_morphism(fd.Pasture.from_foundation(fd.foundation(P8)), fd.near_regular()),
       fd.is_representable(fd.oxley_P8_equal(), fd.gf(5)), fd.is_representable(fd.oxley_P8_equal(), fd.gf(4))),
      (True, True, False, False, True, False))
check("M(K5), M(K3,3), R12 regular; R10\\e = M(K3,3)",
      (fd.is_regular(fd.oxley_MK5()), fd.is_regular(fd.oxley_MK33()), fd.is_regular(fd.oxley_R12()),
       fd.matroids_are_isomorphic(fd.deletion(fd.r10_matroid(), {sorted(fd.r10_matroid().ground)[0]}), fd.oxley_MK33())),
      (True, True, True, True))
def _chs(Mx):
    return [H for H in Mx.hyperplanes() if fd.is_dependent(Mx, H) and all(fd.is_independent(Mx, H - {x}) for x in H)]
T12 = fd.oxley_T12()
cT = _chs(T12)
check("T12: binary with exactly two disjoint circuit-hyperplanes",
      (fd.is_binary(T12), len(cT), bool(cT[0] & cT[1])), (True, 2, False))
S12 = fd.oxley_S_5_6_12()
check("S(5,6,12): ternary-only (2,3,4), self-dual, /3 elts = AG(2,3)",
      (fd.is_ternary(S12), fd.is_binary(S12), fd.is_representable(S12, fd.gf(4)),
       fd.matroids_are_isomorphic(S12, fd.dual_matroid(S12)),
       fd.matroids_are_isomorphic(fd.contraction(S12, set(sorted(S12.ground)[:3])), fd.ag23_matroid())),
      (True, False, False, True, True))
check("O7 and P7 (complements in PG(2,3)): ternary, near-regular; P7 has no M(K4)-minor",
      (fd.is_ternary(fd.oxley_O7()), fd.is_ternary(fd.oxley_P7()), fd.has_minor(fd.oxley_P7(), fd.wheel(3))),
      (True, True, False))
check("Z_3 = F7; Z_4\\t = AG(3,2); Z_4\\e = S8",
      (fd.matroids_are_isomorphic(fd.binary_spike(3), fd.fano_matroid()),
       fd.matroids_are_isomorphic(fd.deletion(fd.binary_spike(4), {"t"}), AG),
       fd.matroids_are_isomorphic(fd.deletion(fd.binary_spike(4), {"x1"}), S8)), (True, True, True))
check("Theta_2 = U(1,2)+U(1,2); Theta_3 = M(K4); Psi_3 = U(3,6)",
      (fd.matroids_are_isomorphic(fd.theta_matroid(2), fd.direct_sum(fd.uniform_matroid(1, 2), fd.uniform_matroid(1, 2))),
       fd.matroids_are_isomorphic(fd.theta_matroid(3), fd.wheel(3)),
       fd.matroids_are_isomorphic(fd.free_swirl(3), fd.uniform_matroid(3, 6))), (True, True, True))

# ---------------------------------------------------------------------------
# 21. BLZ FP2 appendix pastures.
# ---------------------------------------------------------------------------

print("== BLZ appendix pastures ==")
HR = {"F20a": (2, 0), "F21a": (2, 1), "FGaussian": (2, 1), "FDowling": (2, 1), "F21d": (2, 1),
      "F21e": (2, 1), "F21f": (2, 1), "F21g": (2, 1), "F21h": (2, 1), "F22a": (2, 2),
      "F32a": (3, 2), "F32b": (3, 2), "F32c": (3, 2), "F2cyclotomic": (3, 3), "F42a": (4, 2),
      "FHydra3": (4, 3), "F53a": (5, 3), "F53b": (5, 3), "F53c": (5, 3), "F54a": (5, 4),
      "F63a": (6, 3), "F63b": (6, 3), "F63c": (6, 3), "F64a": (6, 4), "F74a": (7, 4),
      "F74b": (7, 4), "FPappus": (11, 7)}
check("BLZ (hexagons, rank) data matches the appendix headers",
      all((len(fd.blz(t).hexagons), fd.blz(t).free_rank) == hr for t, hr in HR.items()), True)
check("BLZ FHydra4: (9, 6) [appendix header says (9,7); 6 generators force rank <= 6]",
      (len(fd.blz("FHydra4").hexagons), fd.blz("FHydra4").free_rank), (9, 6))
check("BLZ library identities (K, S, H, D, G)",
      all(fd.are_isomorphic(fd.blz(t), ref) for t, ref in
          [("FKrasner", fd.krasner()), ("Fsign", fd.sign()), ("Fhexagonal", fd.hexagonal()),
           ("Fdyadic", fd.dyadic()), ("Fgoldenratio", fd.golden())]), True)

def _M_from(circ, rank, n):
    return fd.Matroid.from_circuits(ground=range(1, n + 1),
                                    circuits=[set(int(c) for c in s) for s in circ.split()], rank=rank)
def _F_of(M):
    return fd.Pasture.from_foundation(fd.foundation(M))

for tag, circ, r, n in [
        ("Fgoldenratio", "1234 1256 1357 1368 1478 2358 2457 2678 3456", 4, 8),
        ("F20a", "1234 1256 1289 1357 1368 1469 1478 2358 2379 2457 2678 3456 3489 5689", 4, 9),
        ("F21a", "1234 1235 1245 1267 1345 1368 1478 1579 2345 2369 2489 2568 3467 3789 4569", 4, 9),
        ("F32c", "1234 1256 1278 1357 1368 1458 2367 2457 3456 4678", 4, 8),
        ("F53a", "1234 1256 1357 1678 2378 2467 3456 4578", 4, 8),
        ("F74b", "1234 1256 1357 1468 2358 2457 2678 3456", 4, 8)]:
    check(f"F(minimal matroid) == BLZ_{tag}", fd.are_isomorphic(_F_of(_M_from(circ, r, n)), fd.blz(tag)), True)
check("BLZ_F32a is the foundation of Oxley's F8",
      fd.are_isomorphic(fd.Pasture.from_foundation(fd.foundation(fd.oxley_F8())), fd.blz("F32a")), True)
check("BLZ_FPappus is the foundation of the Pappus matroid",
      fd.are_isomorphic(fd.Pasture.from_foundation(fd.foundation(fd.pappus_matroid())), fd.blz("FPappus")), True)
check("D (x) F2 is the foundation of AG(3,2)'  [BLZ, Fdyadic entry]",
      fd.are_isomorphic(fd.Pasture.from_foundation(fd.foundation(fd.oxley_AG32_prime())),
                         fd.tensor_product(fd.dyadic(), fd.f2())), True)
Msp = _M_from("1256 1278 1357 1368 1458 1467 2367 2468 2358 2457 3456 3478", 4, 8)
check("D (x) D is the foundation of the BLZ rank-4 spike",
      fd.are_isomorphic(_F_of(Msp), fd.tensor_product(fd.dyadic(), fd.dyadic())), True)
check("BLZ flags spot checks (rigid F21a & F20a; orientable Hydra3; K2 over GF(4),GF(5))",
      (fd.is_rigid(fd.blz("F21a")), fd.is_rigid(fd.blz("F20a")), fd.is_orientable_pasture(fd.blz("FHydra3")),
       fd.has_morphism(fd.blz("F2cyclotomic"), fd.gf(4)), fd.has_morphism(fd.blz("F2cyclotomic"), fd.gf(5))),
      (True, True, True, True, True))
check("weak sign hyperfield W = F3 (x) S is available",
      fd.weak_sign().torsion_moduli == fd.tensor_product(fd.f3(), fd.sign()).torsion_moduli, True)

# ---------------------------------------------------------------------------
# 22. Coefficient-growth guards in the sparse cokernel engine (the F(T_31)
#     fix): deterministic fuzz against sympy Smith, including big-entry
#     columns that trigger the Bezout/deferral guards.
# ---------------------------------------------------------------------------

print("== cokernel growth guards ==")
import random as _rnd
_rnd.seed(2026)
def _sympy_coker(m, cols):
    A = sp.Matrix([[c.get(i, 0) for c in cols] for i in range(m)])
    D = sp.matrices.normalforms.smith_normal_form(A, domain=sp.ZZ)
    nz = [abs(int(D[i, i])) for i in range(min(D.rows, D.cols)) if D[i, i] != 0]
    return len(nz), sorted(d for d in nz if d > 1)
_ok = True
for _trial in range(15):
    m = _rnd.randint(3, 12); n = _rnd.randint(2, 30)
    cols = []
    for _ in range(n):
        c = {}
        for i in _rnd.sample(range(m), _rnd.randint(1, min(m, 5))):
            c[i] = _rnd.choice([1, -1, 2, -2, 3, 6]) * (_rnd.randint(1, 2**100) if _trial % 3 == 2 and _rnd.random() < 0.4 else 1)
        cols.append(c)
    r1, t1, tr, fr = fd._structured_cokernel(m, cols)
    r2, t2 = _sympy_coker(m, cols)
    _ok &= (r1, sorted(t1)) == (r2, t2)
    for c in cols:
        _ok &= all(sum(c.get(i, 0) * row[i] for i in c) % mod == 0 for row, mod in zip(tr, t1))
        _ok &= all(sum(c.get(i, 0) * row[i] for i in c) == 0 for row in fr)
check("guarded sparse cokernel == sympy Smith on 15 seeded fuzz matrices", _ok, True)
check("elliptic unit-group pattern Z/2 + Z^(m-1) at p=19 via guarded engine",
      fd.canonical_foundation(fd.elliptic_matroid(19)).unit_group.format_group(), "Z/2Z \u2295 Z^8")

# ---------------------------------------------------------------------------

print()
if FAILURES:
    print(f"*** {len(FAILURES)} FAILURES ***")
    for label, got, expected in FAILURES:
        print(f"  {label}: got {got}, expected {expected}")
    sys.exit(1)
print("ALL TESTS PASS")
