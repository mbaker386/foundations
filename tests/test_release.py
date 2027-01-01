"""Tests added with version 2026.12.31.2.

Wherever possible the package is compared with a computation that shares no
code with it (brute force, rank generating functions, matrices, linear
programming).  Needs only foundation.py; the linear programming check is
skipped if scipy is not installed.

Run with:  python3 tests/test_release.py
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import json
import math
import random
import re
import unittest
from fractions import Fraction
from itertools import combinations, permutations, product

import sympy as sp

import foundation as fd

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir)


def read(name):
    with open(os.path.join(ROOT, name), encoding="utf-8") as f:
        return f.read()


SMALL = [fd.uniform_matroid(2, 4), fd.uniform_matroid(2, 5), fd.uniform_matroid(3, 6), fd.fano_matroid(),
         fd.nonfano_matroid(), fd.ag23_matroid(), fd.betsy_ross_matroid(), fd.pappus_matroid(), fd.nonpappus_matroid(),
         fd.elliptic_matroid(11), fd.oxley_R8(), fd.oxley_F8(), fd.oxley_Q8(), fd.oxley_L8(), fd.oxley_AG32_prime(),
         fd.r9b_matroid(), fd.r10_matroid(), fd.projective_geometry(2, 4)]


def det_mod(m, p):
    m = [list(r) for r in m]
    d = 1
    for c in range(len(m)):
        k = next((i for i in range(c, len(m)) if m[i][c] % p), None)
        if k is None:
            return 0
        if k != c:
            m[c], m[k] = m[k], m[c]
            d = -d
        d = d * m[c][c] % p
        inv = pow(m[c][c], -1, p)
        for i in range(c + 1, len(m)):
            f = m[i][c] * inv % p
            m[i] = [(a - f * b) % p for a, b in zip(m[i], m[c])]
    return d % p


def representation_count(M, p):
    """Rescaling classes over GF(p), by enumerating all matrices [I|A] whose
    entries on a spanning forest are 1.  None if there are too many."""
    B = min(map(sorted, M.bases))
    rest = [e for e in M.ground if e not in B]
    bases = set(map(frozenset, M.bases))
    r = len(B)
    support = [(i, j) for j, e in enumerate(rest) for i, b in enumerate(B) if frozenset(set(B) - {b} | {e}) in bases]
    parent = {}

    def find(x):
        while parent.get(x, x) != x:
            x = parent[x]
        return x
    tree = set()
    for i, j in support:
        a, b = find(("r", i)), find(("c", j))
        if a != b:
            parent[a] = b
            tree.add((i, j))
    free = [s for s in support if s not in tree]
    if (p - 1) ** len(free) > 3000:
        return None
    index = {e: k for k, e in enumerate(B + rest)}
    tests = [([index[e] for e in S], frozenset(S) in bases) for S in combinations(M.ground, r)]
    count = 0
    for values in product(range(1, p), repeat=len(free)):
        A = [[0] * len(rest) for _ in range(r)]
        for i, j in tree:
            A[i][j] = 1
        for (i, j), v in zip(free, values):
            A[i][j] = v
        G = [[int(i == k) for k in range(r)] + A[i] for i in range(r)]
        count += all((det_mod([[G[i][c] for c in cs] for i in range(r)], p) != 0) == b for cs, b in tests)
    return count


def random_matroid(rng):
    if rng.random() < 0.6:
        p, r = rng.choice([2, 3, 5, 7]), rng.choice([2, 3, 3, 4])
        n = rng.randint(r + 2, 7)
        return fd.matroid_from_matrix([[rng.randrange(p) for _ in range(n)] for _ in range(r)], p)
    r = rng.choice([3, 3, 4])
    n = rng.randint(r + 3, 7)
    S = list(combinations(range(1, n + 1), r))
    rng.shuffle(S)
    chosen = []
    for s in S:
        if len(chosen) < rng.randint(1, 6) and all(len(set(s) & set(t)) < r - 1 for t in chosen):
            chosen.append(s)
    return fd.Matroid.from_nonbases(ground=range(1, n + 1), nonbases=[set(c) for c in chosen], rank=r)


class RandomMatroids(unittest.TestCase):
    def test_foundation_three_ways(self):
        """Incidence presentation = flats presentation = foundation of the
        dual, and morphisms to GF(p) = representations found by brute force."""
        rng = random.Random(2026)
        compared = 0
        for _ in range(120):
            M = random_matroid(rng)
            P = fd.as_pasture(M)
            with self.subTest(bases=M.bases):
                self.assertTrue(fd.are_isomorphic(P, fd.as_pasture(fd.dual_matroid(M))))
                if M.rank_M >= 2:
                    self.assertTrue(fd.are_isomorphic(P, fd.flats_foundation(M)))
                    for p in (3, 5, 7):
                        n = representation_count(M, p)
                        if n is not None:
                            compared += 1
                            self.assertEqual(n, fd.num_morphisms(M, p))
        self.assertGreater(compared, 200)

    def test_hyperplanes_and_flats(self):
        rng = random.Random(7)
        for _ in range(60):
            M = random_matroid(rng)
            closed = {k: set() for k in range(M.rank_M + 1)}
            for k in range(len(M.ground) + 1):
                for S in combinations(M.ground, k):
                    r = M.rank(S)
                    if all(M.rank(set(S) | {e}) > r for e in M.ground if e not in S):
                        closed[r].add(frozenset(S))
            self.assertEqual(set(M.hyperplanes()), closed[M.rank_M - 1])
            for r in closed:
                self.assertEqual(set(M.flats(r)), closed[r])


class Printing(unittest.TestCase):
    def test_printed_presentations_can_be_read_back(self):
        """Every presentation is parsed and compared with the original."""
        pastures = [fd.as_pasture(M) for M in SMALL] + list(fd.blz_pastures().values())
        pastures += [fd.gf(q) for q in (4, 5, 7, 8, 9, 11, 16)] + [fd.krasner(), fd.sign(), fd.weak_sign()]
        for P in pastures:
            text = P.presentation()
            with self.subTest(pasture=P.name, text=text):
                m = re.fullmatch(r"(F_1\^\u00b1|F_2|F_3)(?:\((.*?)\))?(?: / < (.*) >)?", text)
                self.assertIsNotNone(m)
                gens = [g.strip() for g in m.group(2).split(",")] if m.group(2) else []
                rels = m.group(3).split(", ") if m.group(3) else []
                mult = [r for r in rels if "=" in r]
                add = [r for r in rels if "=" not in r] + (["1 + 1 + 1"] if m.group(1) == "F_3" else [])
                if m.group(1) == "F_2":
                    mult.append("-1 = 1")
                Q = fd.presented_pasture(name="read back", generators=gens, additive_relations=add,
                                         multiplicative_relations=mult)
                self.assertTrue(fd.are_isomorphic(P, Q))

    def test_lattice_of_flats(self):
        """In the picture, the labels in each row do not overlap or leave the
        picture, and drawing it changes nothing."""
        for M in (fd.uniform_matroid(2, 4), fd.fano_matroid(), fd.wheel(4), fd.elliptic_matroid(11),
                  fd.uniform_matroid(0, 2), fd.uniform_matroid(1, 1), fd.betsy_ross_matroid()):
            L = fd.lattice_of_flats(M)
            before = [list(level) for level in L.by_rank]
            picture = L._repr_html_()
            self.assertEqual(before, L.by_rank)
            if L.num_flats() > 64:
                continue
            width = int(re.search(r"<svg width='(\d+)'", picture).group(1))
            rows = {}
            for x, y, label in re.findall(r"<text x='(\d+)' y='(\d+)'.*?>(.*?)</text>", picture):
                half = 3.3 * len(label.replace("&empty;", "0"))
                rows.setdefault(y, []).append((int(x) - half, int(x) + half))
            self.assertEqual(sum(map(len, rows.values())), L.num_flats())
            for row in rows.values():
                row.sort()
                self.assertGreaterEqual(row[0][0], 0)
                self.assertLessEqual(row[-1][1], width)
                self.assertTrue(all(a[1] < b[0] for a, b in zip(row, row[1:])))

    def test_displays(self):
        for M in SMALL:
            for X in (M, fd.foundation(M), fd.canonical_foundation(M), fd.as_pasture(M)):
                self.assertIsInstance(X._repr_html_(), str)
                self.assertTrue(str(X))
        self.assertTrue(hasattr(fd.foundation(fd.r10_matroid()).show_hexagons(), "_repr_html_"))


class Lifts(unittest.TestCase):
    def test_grs_lift(self):
        """Definition 2.5 and Example 2.6 of Baker--Lorscheid, "Lift theorems
        for representations of matroids over pastures"."""
        L, c = fd.grs_lift(fd.pasture_product(fd.gf(4), fd.gf(5)))
        self.assertTrue(fd.are_isomorphic(L, fd.golden()) and c.is_pasture_morphism())
        for P in (fd.f2(), fd.f3(), fd.gf(4), fd.gf(5), fd.near_regular(), fd.sign(), fd.krasner()):
            L, c = fd.grs_lift(P)
            self.assertTrue(c.is_isomorphism(), P.name)

    def test_wlum_lift(self):
        L, c = fd.wlum_lift(fd.gf(4))
        self.assertTrue(c.is_isomorphism())
        L, c = fd.ternary_lift(fd.pasture_product(fd.gf(3), fd.gf(4)))
        self.assertTrue(fd.are_isomorphic(L, fd.hexagonal()))
        L, c = fd.ternary_lift(fd.pasture_product(fd.gf(3), fd.gf(5)))
        self.assertTrue(fd.are_isomorphic(L, fd.dyadic()))


class Recognition(unittest.TestCase):
    def test_names(self):
        for M, name in [(fd.uniform_matroid(2, 4), "U"), (fd.fano_matroid(), "F_2"), (fd.nonfano_matroid(), "D"),
                        (fd.ag23_matroid(), "H"), (fd.betsy_ross_matroid(), "G"), (fd.oxley_R8(), "D \u2297 D"),
                        (fd.oxley_AG32_prime(), "D \u2297 F_2"), (fd.oxley_R6(), "U \u2297 U"),
                        (fd.uniform_matroid(2, 5), "V"), (fd.pappus_matroid(), "BLZ_FPappus"),
                        (fd.direct_sum(fd.betsy_ross_matroid(), fd.fano_matroid()), "G \u2297 F_2")]:
            result = fd.identify(M)
            with self.subTest(matroid=M.name):
                self.assertTrue(result)
                self.assertEqual(result.name, name)
                self.assertTrue(result.isomorphism.is_isomorphism())
        self.assertFalse(fd.identify(fd.elliptic_matroid(13)))
        self.assertEqual(fd.identify(fd.gf(9)).name, "GF(9)")

    def test_whole_catalogue(self):
        """Every pasture in the catalogue, and its tensor product with F_2."""
        for text, _latex, Q in fd._catalogue():
            for P in (Q, fd.tensor_product(Q, fd.f2())):
                result = fd.identify(P)
                with self.subTest(pasture=P.name):
                    self.assertTrue(result)
                    self.assertTrue(result.isomorphism.is_isomorphism())
                    self.assertIs(result.isomorphism.target, P)

    def test_blocks_against_all_partitions(self):
        """The finest tensor splitting, on random quotients of tensor
        products, compared with a search through all partitions."""
        def partitions(L):
            if not L:
                yield []
                return
            for p in partitions(L[1:]):
                yield [[L[0]]] + p
                for i in range(len(p)):
                    yield p[:i] + [[L[0]] + p[i]] + p[i + 1:]

        def splits(P, p):
            T, _maps = fd._tensor([fd._block_pasture(P, b)[0] for b in p], "T")
            return T.free_rank == P.free_rank and math.prod(T.torsion_moduli) == math.prod(P.torsion_moduli)

        rng = random.Random(3)
        sparse = lambda v: {i: x for i, x in enumerate(v) if x}
        proper = 0
        for _ in range(60):
            factors = [rng.choice([fd.dyadic(), fd.hexagonal(), fd.f3(), fd.near_regular(), fd.gf(5), fd.gf(7), fd.gf(4)])
                       for _ in range(rng.randint(2, 4))]
            T, _maps = fd._tensor(factors, "T")
            m = T.ntors + T.free_rank
            rels = [{i: d} for i, d in enumerate(T.torsion_moduli)]
            for _k in range(rng.randint(0, 2)):
                v = [rng.choice([0, 0, 0, 1, -1, 2, 3]) for _ in range(m)]
                if any(v):
                    rels.append(sparse(v))
            Q, _group = fd._quotient_pasture(m, rels, sparse(T.epsilon),
                                             [(sparse(a), sparse(b)) for a, b in T.representative_pairs], "Q")
            P = fd.fundamental_sub_pasture(Q)[0]
            if not 1 <= len(P.hexagons) <= 6:
                continue
            best = max((p for p in partitions(list(range(len(P.hexagons)))) if splits(P, p)), key=len)
            blocks = fd._tensor_blocks(P)
            proper += 1 < len(blocks)
            self.assertEqual(sorted(map(sorted, best)), blocks)
        self.assertGreater(proper, 10)

    def test_certificates(self):
        for M in (fd.vamos_matroid(), fd.nonpappus_matroid(), fd.v8plus_matroid()):
            c = fd.nonrepresentability_certificate(M)
            if c is None:
                self.assertEqual(M.name, "V8+")
                continue
            a, b, x, y = c.elements
            H = [M.closure(set(c.J) | {e}) for e in c.elements]
            self.assertEqual(len(set(H)), 4)
            self.assertTrue(all(M.rank(h) == M.rank_M - 1 for h in H))
            F, P = fd.canonical_foundation(M), fd.as_pasture(M)
            self.assertEqual(F.cross_ratio(a, b, x, y, J=c.J), P.one())
            self.assertFalse(any(fd.is_representable(M, q) for q in (2, 3, 4, 5, 7, 8, 9)))
        for M in (fd.pappus_matroid(), fd.uniform_matroid(2, 6)):
            self.assertIsNone(fd.nonrepresentability_certificate(M))
        # no cross-ratio equals 1, but there is a proof of the second kind
        self.assertIsNone(fd.nonrepresentability_certificate(fd.r9a_matroid(), method="cross_ratio"))
        self.assertEqual(fd.nonrepresentability_certificate(fd.r9a_matroid()).kind, "two_relations")


class R8(unittest.TestCase):
    """The real affine cube: F(R8) = D (x) D, and the two factors come from
    the two tetrahedra of alternate vertices."""

    def test_halves(self):
        M = fd.oxley_R8()
        F = fd.canonical_foundation(M)
        P = fd.as_pasture(F)
        halves = [next(x for x, y in h if x == y) for h in P.hexagons]
        self.assertEqual(len(halves), 2)

        def seen(**kw):
            phi = fd.minor_hom(F, **kw)
            self.assertTrue(fd.are_isomorphic(phi.source, fd.dyadic()))
            return halves.index(phi.apply(next(x for x, y in phi.source.hexagons[0] if x == y)))
        k = seen(contract={1})
        for e in M.ground:
            same = (e in (1, 2, 3, 4)) == (1 in (1, 2, 3, 4))
            self.assertEqual(seen(contract={e}), k if same else 1 - k)
            self.assertEqual(seen(delete={e}), 1 - k if same else k)
        self.assertEqual(fd.num_morphisms(M, fd.weak_sign()), 4)
        self.assertEqual([fd.num_morphisms(M, q) for q in (2, 3, 4, 5, 7, 8, 9)], [0, 1, 0, 1, 1, 0, 1])


class NewMatroids(unittest.TestCase):
    def test_gain_graphs_against_matrices(self):
        """Frame matroids over Z/6 and Z/3 against the columns
        e_v - zeta^g e_u over GF(7); extended lift matroids over Z/5 against
        (g, e_v - e_u) over GF(5)."""
        rng = random.Random(5)
        for _ in range(60):
            n = rng.randint(2, 4)
            edges = []
            for _k in range(rng.randint(3, 8)):
                if rng.random() < 0.12:
                    edges.append((rng.randrange(n),))
                else:
                    edges.append((rng.randrange(n), rng.randrange(n), rng.randrange(30)))
            m = len(edges)
            for k, zeta in ((6, 3), (3, 2)):
                cols = []
                for e in edges:
                    c = [0] * n
                    if len(e) == 1:
                        c[e[0]] = 1
                    else:
                        c[e[1]] += 1
                        c[e[0]] -= pow(zeta, e[2], 7)
                    cols.append(c)
                self.assertTrue(fd.matroids_are_equal(fd.frame_matroid(n, edges, group=k),
                                                      fd.matroid_from_matrix(list(zip(*cols)), 7, ground=range(m))))
            cols = []
            for e in edges:
                c = [0] * (n + 1)
                if len(e) == 1:
                    c[0] = 1
                else:
                    c[0] = e[2]
                    c[1 + e[1]] += 1
                    c[1 + e[0]] -= 1
                cols.append(c)
            cols.append([1] + [0] * n)
            self.assertTrue(fd.matroids_are_equal(fd.lift_matroid(n, edges, group=5, extended=True),
                                                  fd.matroid_from_matrix(list(zip(*cols)), 5, ground=list(range(m)) + ["e0"])))

    def test_dowling_geometries(self):
        same = fd.matroids_are_isomorphic
        self.assertTrue(same(fd.dowling_geometry(3, 2), fd.oxley_Q3_dowling()))
        self.assertTrue(same(fd.dowling_geometry(3, 3, joints=False), fd.ag23_matroid()))
        self.assertTrue(same(fd.dowling_geometry(3, 2, joints=False), fd.wheel(3)))
        self.assertTrue(same(fd.dowling_geometry(4, 1), fd.oxley_MK5()))
        S3 = [(0, 1, 2), (1, 2, 0), (2, 0, 1), (1, 0, 2), (0, 2, 1), (2, 1, 0)]
        D = fd.dowling_geometry(3, S3)
        self.assertTrue(D.is_well_defined())
        self.assertFalse(any(fd.is_representable(D, q) for q in (2, 3, 4, 5, 7, 8, 9)))
        self.assertEqual([q for q in (3, 4, 5, 7, 8, 9, 13) if fd.is_representable(fd.dowling_geometry(3, 4), q)], [5, 9, 13])

    def test_spikes(self):
        same = fd.matroids_are_isomorphic
        self.assertTrue(same(fd.spike(3, ["yxx", "xyx", "xxy", "yyy"]), fd.fano_matroid()))
        self.assertTrue(same(fd.spike(3, ["yxx", "xyx", "xxy"]), fd.nonfano_matroid()))
        odd = ["".join(w) for w in product("xy", repeat=4) if w.count("y") % 2]
        self.assertTrue(same(fd.spike(4, odd), fd.binary_spike(4)))
        self.assertTrue(same(fd.spike(4, odd, tipless=True), fd.oxley_AG32()))
        self.assertTrue(same(fd.spike(4, ["xxxx", "xxyy", "xyxy", "yxyx", "yyxx", "yyyy"], tipless=True), fd.oxley_R8()))
        with self.assertRaises(ValueError):
            fd.spike(3, ["xxx", "xxy"])

    def test_matrices(self):
        rng = random.Random(1)
        for _ in range(40):
            r, n = rng.randint(1, 3), rng.randint(3, 6)
            A = [[Fraction(rng.randint(-2, 2), rng.randint(1, 3)) for _ in range(n)] for _ in range(r)]
            M = fd.matroid_from_matrix(A)
            S = sp.Matrix(r, n, lambda i, j: sp.Rational(A[i][j].numerator, A[i][j].denominator))
            k = S.rank()
            expected = {frozenset(j + 1 for j in c) for c in combinations(range(n), k) if S[:, list(c)].rank() == k}
            self.assertEqual(set(M.bases), expected)
        for M, q in ((fd.projective_geometry(2, 4), 4), (fd.uniform_matroid(2, 9), 8), (fd.pappus_matroid(), 9)):
            for rep in fd.representations(M, q)[:3]:
                self.assertTrue(fd.matroids_are_equal(fd.matroid_from_matrix(rep.rows, q, ground=rep.ground), M))
        with self.assertRaises(ValueError):
            fd.matroid_from_matrix([[0.5, 1]])
        with self.assertRaises(ValueError):
            fd.matroid_from_matrix([[1, 2], [0, 3]], 4)


class Polynomials(unittest.TestCase):
    def test_against_rank_generating_function(self):
        x, y, t = sp.symbols("x y t")
        for M in (fd.uniform_matroid(0, 3), fd.uniform_matroid(1, 3), fd.uniform_matroid(2, 4), fd.uniform_matroid(3, 3),
                  fd.fano_matroid(), fd.vamos_matroid(), fd.wheel(3), fd.pappus_matroid(),
                  fd.direct_sum(fd.uniform_matroid(1, 1), fd.uniform_matroid(0, 2))):
            r = M.rank_M
            T = sp.expand(sum((x - 1) ** (r - M.rank(S)) * (y - 1) ** (k - M.rank(S))
                              for k in range(len(M.ground) + 1) for S in combinations(M.ground, k)))
            self.assertEqual(sp.expand(fd.tutte_polynomial(M) - T), 0)
            chi = (-1) ** r * T.subs({x: 1 - t, y: 0})
            self.assertEqual(sp.expand(fd.characteristic_polynomial(M) - chi), 0)


def independent_cells(P):
    """Maximal cells of Hom(P, T) by branching over the three alternatives of
    each hexagon, with linear programming.  Shares no code with the package.
    Yields interior points as integer vectors, and spanning vectors of rays."""
    import numpy as np
    from scipy.optimize import linprog
    d, n = P.free_rank, P.ntors
    H = [tuple(tuple(z[n:]) for z in pair) for pair in P.representative_pairs]
    dot = lambda a, b: sum(x * y for x, y in zip(a, b))

    def kernel(rows):
        R = [[Fraction(x) for x in r] for r in rows]
        piv, k = [], 0
        for c in range(d):
            p = next((i for i in range(k, len(R)) if R[i][c]), None)
            if p is None:
                continue
            R[k], R[p] = R[p], R[k]
            R[k] = [x / R[k][c] for x in R[k]]
            for i in range(len(R)):
                if i != k and R[i][c]:
                    f = R[i][c]
                    R[i] = [a - f * b for a, b in zip(R[i], R[k])]
            piv.append(c)
            k += 1
        out = []
        for f in (c for c in range(d) if c not in piv):
            v = [Fraction(0)] * d
            v[f] = Fraction(1)
            for i, c in enumerate(piv):
                v[c] = -R[i][f]
            L = math.lcm(*[x.denominator for x in v])
            w = [int(x * L) for x in v]
            g = math.gcd(*w)
            out.append([x // g for x in w])
        return out

    def tighten(eqs, ins):
        while True:
            K = kernel(eqs)
            if not K:
                return None
            A = [[dot(r, k) for k in K] for r in ins]
            keep = [i for i, a in enumerate(A) if any(a)]
            ins, A = [ins[i] for i in keep], [A[i] for i in keep]
            if not ins:
                return eqs, ins, K, None
            m, k = len(ins), len(K)
            res = linprog([0] * k + [-1] * m, A_ub=np.hstack([-np.array(A, float), np.eye(m)]), b_ub=[0] * m,
                          bounds=[(None, None)] * k + [(0, 1)] * m, method="highs")
            tight = [i for i in range(m) if res.x[k + i] < 1e-6]
            if not tight:
                return eqs, ins, K, res.x[:k]
            eqs = eqs + [ins[i] for i in tight]
            ins = [ins[i] for i in range(m) if i not in tight]

    todo = [([], [], frozenset(range(len(H))))]
    while todo:
        eqs, ins, left = todo.pop()
        cell = tighten(eqs, ins)
        if cell is None:
            continue
        eqs, ins, K, c = cell
        if len(K) == 1:
            for s in (1, -1):
                v = [s * x for x in K[0]]
                if all(dot(r, v) >= 0 for r in ins) and all(sorted((dot(a, v), dot(b, v), 0))[0] ==
                                                            sorted((dot(a, v), dot(b, v), 0))[1] for a, b in H):
                    yield "ray", tuple(v)
            continue
        if not left:
            if c is None:
                c = [1] * len(K)
            big = max(abs(x) for x in c)
            c = [round(x / big * 10 ** 4) for x in c]
            v = [sum(ci * k[i] for ci, k in zip(c, K)) for i in range(d)]
            if all(dot(r, v) >= 0 for r in ins):
                yield "point", tuple(v)
            continue
        h = min(sorted(left)[:12], key=lambda h: len(kernel(eqs + [[x - y for x, y in zip(*H[h])]])) + len(kernel(eqs + [H[h][0]])))
        a, b = H[h]
        neg = lambda r: [-x for x in r]
        rest = left - {h}
        todo += [(eqs + [[x - y for x, y in zip(a, b)]], ins + [neg(a)], rest),
                 (eqs + [list(a)], ins + [list(b)], rest), (eqs + [list(b)], ins + [list(a)], rest)]


class Dressians(unittest.TestCase):
    def test_known_fans(self):
        D = fd.reduced_dressian(fd.uniform_matroid(2, 6))      # trees with 6 leaves
        self.assertEqual((D.f_vector(), len(D.rays())), ({3: 105}, 25))
        self.assertTrue(D.verify())
        for p in (11, 13, 17, 19, 23):
            D = fd.reduced_dressian(fd.elliptic_matroid(p))
            self.assertEqual((D.f_vector(), len(D.rays())), ({1: (p - 1) // 2}, (p - 1) // 2))
            self.assertTrue(D.verify())

    def test_verify_detects_missing_cones(self):
        for M in (fd.uniform_matroid(2, 6), fd.elliptic_matroid(12), fd.elliptic_matroid(13)):
            D = fd.reduced_dressian(M)
            self.assertTrue(D.verify())
            for k in (0, len(D.cones) // 2):
                E = fd.reduced_dressian(M)
                E.cones = [c for i, c in enumerate(E.cones) if i != k]
                self.assertFalse(E.verify())

    def test_against_linear_programming(self):
        try:
            import scipy  # noqa: F401
        except ImportError:
            self.skipTest("scipy is not installed")
        for M in (fd.uniform_matroid(2, 5), fd.elliptic_matroid(11), fd.elliptic_matroid(13)):
            with self.subTest(matroid=M.name):
                D = fd.reduced_dressian(M)
                found = list(independent_cells(fd.as_pasture(M)))
                self.assertTrue(found)
                self.assertTrue(all(D.contains(v) for _kind, v in found))
                if set(D.f_vector()) == {1}:
                    self.assertEqual({v for kind, v in found if kind == "ray"}, set(map(tuple, D.rays())))


def cross_ratio_from_matrix(rep, J, a, b, c, d):
    """[a,b;c,d]_J of a matrix over GF(q), as (numerator, denominator), by
    expanding determinants."""
    FF = rep.field

    def det(cols):
        def minor(rows, cols):
            if not cols:
                return FF.one
            total = FF.zero
            for k, r in enumerate(rows):
                x = FF.mul(rep.rows[r][cols[0]], minor(rows[:k] + rows[k + 1:], cols[1:]))
                total = FF.sub(total, x) if k % 2 else FF.add(total, x)
            return total
        return minor(list(range(len(rep.rows))), [rep.ground.index(e) for e in cols])
    J = list(J)
    return (FF.mul(det(J + [a, c]), det(J + [b, d])), FF.mul(det(J + [a, d]), det(J + [b, c])))


def some_cross_ratios(M, number=8):
    out = []
    for J in combinations(M.ground, M.rank_M - 2):
        if M.rank(J) == M.rank_M - 2:
            for q in combinations([e for e in M.ground if M.rank(set(J) | {e}) > len(J)], 4):
                if len({M.closure(set(J) | {e}) for e in q}) == 4:
                    out.append((J, q))
    random.Random(1).shuffle(out)
    return out[:number]


class RescalingClasses(unittest.TestCase):
    """A matrix or chirotope made from a morphism has the cross-ratios that
    the morphism prescribes, in whatever coordinates the morphism is given."""

    def check(self, M, phi, values):
        """values: (J, (a, b, c, d), element of phi.source) triples"""
        for other in (M, fd.foundation(M, t1_mode="full"), fd.canonical_foundation(M)):
            if phi.target.free_rank == 0 and phi.target.name == "Sign":
                ch = fd.chirotope_from_morphism(other, phi)
                for J, (a, b, c, d), x in values:
                    got = ch.chi(*J, a, c) * ch.chi(*J, b, d) * ch.chi(*J, a, d) * ch.chi(*J, b, c)
                    self.assertEqual(got, fd._sign_value(phi.target, phi.apply(x)))
            else:
                rep = fd.representation_from_morphism(other, phi)
                for J, q, x in values:
                    top, bottom = cross_ratio_from_matrix(rep, J, *q)
                    image = phi.apply(x)
                    want = rep.field.exp_to_elem[image[0]] if image else rep.field.one
                    self.assertEqual(top, rep.field.mul(bottom, want))

    def test_all_presentations(self):
        for M in (fd.uniform_matroid(2, 4), fd.uniform_matroid(2, 5), fd.ag23_matroid(), fd.pappus_matroid(),
                  fd.oxley_R8(), fd.betsy_ross_matroid(), fd.oxley_F8(), fd.uniform_matroid(3, 6)):
            crs = some_cross_ratios(M)
            for mode in ("reduced", "full"):
                F = fd.foundation(M, t1_mode=mode).canonical()
                values = [(J, q, F.cross_ratio(*q, J=J)) for J, q in crs]
                saved = fd.from_json(fd.to_json(F))
                for source in (F, saved.pasture):
                    for target in (fd.gf(4), fd.gf(5), fd.gf(7), fd.sign()):
                        for phi in fd.morphisms(source, target, max_results=3):
                            with self.subTest(matroid=M.name, mode=mode, target=target.name):
                                self.check(M, phi, values)

    def test_files_saved_by_the_july_version(self):
        for item in json.loads(read("tests/saved_july_2026.json")):
            record = fd.from_json(json.dumps(item["foundation"]))
            values = [(tuple(J), tuple(q), tuple(x)) for J, q, x in item["cross_ratios"]]
            for target in (fd.gf(4), fd.gf(5), fd.gf(7), fd.sign()):
                for phi in fd.morphisms(record.pasture, target, max_results=4):
                    self.check(record.matroid, phi, values)

    def test_wrong_source_is_rejected(self):
        M = fd.ag23_matroid()
        with self.assertRaises(ValueError):        # no information about cross-ratios
            fd.representation_from_morphism(M, fd.morphisms(fd.hexagonal(), 7)[0])
        with self.assertRaises(ValueError):        # another matroid
            fd.representation_from_morphism(fd.pappus_matroid(), fd.morphisms(M, 7)[0])

    def test_composition_identifies_cross_ratios(self):
        M = fd.ag23_matroid()
        phi = fd.minor_hom(fd.foundation(M, t1_mode="full"), contract={0})
        for psi in fd.morphisms(M, 7):
            A = fd.representation_from_morphism(phi.minor, psi.compose(phi))
            B = fd.representation_from_morphism(M, psi)
            q = (1, 3, 4, 5)
            (t1, b1), (t2, b2) = cross_ratio_from_matrix(A, (), *q), cross_ratio_from_matrix(B, (0,), *q)
            self.assertEqual(A.field.mul(t1, b2), A.field.mul(t2, b1))


class Verification(unittest.TestCase):
    """The verify methods reject objects that have been tampered with."""

    def test_representations(self):
        M = fd.pappus_matroid()
        A, B = fd.representations(M, 8)[:2]
        self.assertTrue(A.verify() and B.verify())
        self.assertFalse(fd.Representation(M, 8, B.rows, morphism=A.morphism).verify())
        self.assertFalse(fd.Representation(M, 8, [row[:-1] for row in A.rows]).verify())
        rows = [list(row) for row in A.rows]
        rows[0][0], rows[0][1] = rows[0][1], rows[0][0]
        self.assertFalse(fd.Representation(M, 8, rows).verify())

    def test_chirotopes(self):
        M = fd.pappus_matroid()
        A, B = fd.orientations(M)[:2]
        self.assertTrue(fd.Chirotope(M, A.signs).verify())
        for basis in list(A.signs)[::10]:
            self.assertFalse(fd.Chirotope(M, {**A.signs, basis: -A.signs[basis]}).verify())
        mixed = fd.Chirotope(M, B.signs, morphism=A.morphism)
        mixed._cf = A._cf
        self.assertFalse(mixed.verify())
        reordered = {tuple(reversed(b)): -s for b, s in A.signs.items()}       # (a,b,c) -> (c,b,a) is odd
        self.assertEqual(fd.Chirotope(M, reordered).signs, A.signs)
        with self.assertRaises(ValueError):
            fd.Chirotope(M, {next(iter(A.signs)): 2})

    def test_morphisms(self):
        P = fd.tensor_product(fd.hexagonal(), fd.near_regular())
        for phi in fd.automorphisms(P)[:5]:
            self.assertTrue(phi.is_isomorphism())
            self.assertFalse(fd.PastureMorphism(P, P, phi.torsion_generator_images, phi.free_generator_images[:-1]).is_isomorphism())
            x = P.mul(phi.torsion_generator_images[0], phi.free_generator_images[0])
            self.assertFalse(fd.PastureMorphism(P, P, (x,), phi.free_generator_images).is_pasture_morphism())

    def test_repeated_cone(self):
        D = fd.reduced_dressian(fd.uniform_matroid(2, 5))
        D.cones = list(D.cones) + [D.cones[0]]
        self.assertFalse(D.verify())


class SeveralPresentations(unittest.TestCase):
    """One foundation in different coordinates: computed in two ways, with the
    ground set in two orders, and read back from files."""

    @staticmethod
    def presentations(M):
        N = fd.Matroid(ground=(M.ground[1], M.ground[0]) + tuple(M.ground[2:]), bases=M.bases, name=M.name)
        for X in (M, N):
            for mode in ("reduced", "full"):
                F = fd.foundation(X, t1_mode=mode).canonical()
                for P in (fd.as_pasture(F), fd.from_json(fd.to_json(F)).pasture):
                    yield F, P

    @staticmethod
    def identity(P):
        n = P.ntors + P.free_rank
        unit = tuple(tuple(int(i == j) for i in range(n)) for j in range(n))
        return fd.PastureMorphism(P, P, unit[:P.ntors], unit[P.ntors:])

    def test_compositions(self):
        """(phi o identity)(cross-ratio) = phi(the same cross-ratio)."""
        relabeled = fd.Matroid.from_bases([1, "1", 2, 3], combinations([1, "1", 2, 3], 2))
        nontrivial = 0
        for M in (relabeled, fd.ag23_matroid(), fd.uniform_matroid(2, 5), fd.oxley_R8(), fd.pappus_matroid()):
            crs = some_cross_ratios(M, 6)
            all_presentations = list(self.presentations(M))
            for F, P in all_presentations:
                for G, Q in all_presentations:
                    for phi in fd.morphisms(P, 7, max_results=3):
                        both = phi.compose(self.identity(Q))
                        self.assertIs(both.source, Q)
                        for J, q in crs:
                            self.assertEqual(both.apply(G.cross_ratio(*q, J=J)), phi.apply(F.cross_ratio(*q, J=J)))
                        nontrivial += P == Q and both.free_generator_images != phi.free_generator_images
        self.assertGreater(nontrivial, 0)          # equal in appearance, but not in meaning

    def test_fiber_products_and_coproducts(self):
        for M in (fd.ag23_matroid(), fd.uniform_matroid(2, 4)):
            P = fd.as_pasture(M)
            for _F, Q in self.presentations(M):
                f, g = self.identity(P), self.identity(Q)
                self.assertTrue(fd.are_isomorphic(fd.fiber_product(f, g), P))
                self.assertTrue(fd.are_isomorphic(fd.fiber_coproduct(f, g), P))

    def test_different_matroids(self):
        M, N = fd.uniform_matroid(2, 4), fd.whirl(3)
        self.assertTrue(fd.are_isomorphic(M, N))
        phi = fd.morphisms(M, 7)[0]
        with self.assertRaises(ValueError):
            phi.compose(self.identity(fd.as_pasture(N)))
        self.assertTrue(phi.compose(fd.isomorphisms(N, M)[0]).is_pasture_morphism())


class Monomials(unittest.TestCase):
    def test_against_python(self):
        """Random strings are either rejected or have the value that Python
        gives them, for x, y, z = 2, 3, 5 (so the value determines the
        exponents)."""
        rng = random.Random(8)
        accepted = 0
        pieces = ["x", "y", "z", "1", "eps", "*", "*", "/", "/", "(", ")", "^2", "^-1", "^(-3)", "-", "+", " "]
        for _ in range(60000):
            text = "".join(rng.choice(pieces) for _ in range(rng.randint(1, 9)))
            try:
                w = fd._parse_group_word_in_presentation(text, ["x", "y", "z"])
            except ValueError:
                continue
            accepted += 1
            value = Fraction(-1) ** w[0] * Fraction(2) ** w[1] * Fraction(3) ** w[2] * Fraction(5) ** w[3]
            env = {"x": Fraction(2), "y": Fraction(3), "z": Fraction(5), "eps": Fraction(-1)}
            python = re.sub(r"\b1\b", "Fraction(1)", text.replace("^", "**")).replace("**Fraction(1)", "**1")
            python = re.sub(r"\*\*-Fraction\(1\)", "**-1", python).strip()
            self.assertEqual(eval(python, {"Fraction": Fraction}, env), value, text)
        self.assertGreater(accepted, 3000)

    def test_particular_words(self):
        read_word = lambda t: fd._parse_group_word_in_presentation(t, ["x", "y"])
        for text, w in (("x/(1/x)", [0, 2, 0]), ("(x/y)^-2", [0, -2, 2]), ("x/y/y", [0, 1, -2]), ("-x^2", [1, 2, 0]),
                        ("(-x)^3", [3, 3, 0]), ("x*y/(x*y)", [0, 0, 0]), ("-1", [1, 0, 0]), ("--x", [2, 1, 0])):
            self.assertEqual(read_word(text), w, text)
        for text in ("x/y*x", "2*x", "x**2", "x^y", "x^1.5", "x,y", "(x+y)*x", "()", "xy", "x y"):
            with self.assertRaises(ValueError, msg=text):
                read_word(text)

    def test_names(self):
        for bad in (["x", "x"], ["eps"], ["epsilon"], ["2x"], ["x y"], ["x-1"], [""]):
            with self.assertRaises(ValueError, msg=str(bad)):
                fd.pasture(name="P", generators=bad)
        self.assertEqual(fd.pasture(name="P", generators=["\u03b6"], additive_relations=["\u03b6 + \u03b6^-1 = 1"],
                                    multiplicative_relations=["\u03b6^3 = -1"]).hex_types()["H"], 1)


class Input(unittest.TestCase):
    def test_circuits(self):
        rng = random.Random(4)
        for _ in range(80):
            r, n, p = rng.randint(1, 4), rng.randint(1, 8), rng.choice([2, 3, 5])
            M = fd.matroid_from_matrix([[rng.randrange(p) for _ in range(n)] for _ in range(r)], p)
            C = []
            for k in range(1, M.rank_M + 2):
                C += [frozenset(S) for S in combinations(M.ground, k)
                      if M.rank(S) < k and not any(c <= set(S) for c in C)]
            self.assertEqual(set(M.circuits()), set(C))
            self.assertTrue(fd.matroids_are_equal(fd.Matroid.from_circuits(M.ground, C), M))
            some = [c for c in C if len(c) <= M.rank_M]
            self.assertTrue(fd.matroids_are_equal(fd.Matroid.from_circuits(M.ground, some, rank=M.rank_M), M))
        with self.assertRaises(ValueError):
            fd.Matroid.from_circuits([1, 2, 3], [{1, 2}, {1, 3}])

    def test_field_elements(self):
        F = fd._field(9)
        for text, value in (("0", F.zero), ("g^2", F.pow(F.coerce("g"), 2)), ("g^(-1)", F.inv(F.coerce("g"))),
                            ("--g", F.coerce("g")), ("2*g", F.coerce("2g")), ("-g+1", F.sub(F.one, F.coerce("g")))):
            self.assertEqual(F.coerce(text), value)
        for text in ("", " ", "g+", "*", "g*", "3*", "g^", "^2", "gg", "2 g", "h", "(g"):
            with self.assertRaises(ValueError, msg=repr(text)):
                F.coerce(text)

    def test_relations(self):
        def pasture(*add, mult=()):
            return fd.presented_pasture(name="P", generators=["x", "y"], additive_relations=add, multiplicative_relations=mult)
        self.assertEqual(pasture("x -- y = 1").representative_pairs, pasture("x + y = 1").representative_pairs)
        self.assertEqual(pasture("x + -y = 1").representative_pairs, pasture("x - y = 1").representative_pairs)
        for bad in ("x + *y = 1", "x + y - 1 +", "x + y =", "x y + 1 = 0", ""):
            with self.assertRaises(ValueError, msg=bad):
                pasture(bad)
        for bad in ("x =", "x*y* = 1", "x y = 1", "= x"):
            with self.assertRaises(ValueError, msg=bad):
                pasture(mult=(bad,))

    def test_field_given_as_pasture(self):
        self.assertTrue(fd.matroids_are_equal(fd.matroid_from_matrix([[1, 0, "g"], [0, 1, 1]], fd.gf(4)),
                                              fd.matroid_from_matrix([[1, 0, "g"], [0, 1, 1]], 4)))
        self.assertEqual(fd.universal_ring(fd.golden()).count_points(fd.gf(11)), 2)

    def test_json(self):
        for M in (fd.dowling_geometry(3, 2), fd.Matroid(ground=range(40), bases=(frozenset(range(20)),))):
            self.assertTrue(fd.matroids_are_equal(fd.from_json(fd.to_json(M)), M))
        M = fd.dowling_geometry(3, 2)
        self.assertTrue(fd.are_isomorphic(fd.from_json(fd.to_json(fd.foundation(M))).pasture, M))


class Interface(unittest.TestCase):
    def test_minor_morphisms(self):
        """F(N) -> F(M) composed with representations of M gives
        representations of N; deleting a coloop gives an isomorphism."""
        rng = random.Random(11)
        for _ in range(25):
            M = random_matroid(rng)
            if len(M.ground) < 6 or M.rank_M < 3:
                continue
            c, d = rng.sample(list(M.ground), 2)
            phi = fd.minor_hom(M, contract={c}, delete={d})
            self.assertTrue(phi.is_pasture_morphism())
        M = fd.direct_sum(fd.uniform_matroid(2, 4), fd.uniform_matroid(1, 1))
        coloop = fd.coloops(M)
        phi = fd.minor_hom(M, delete=set(coloop))
        self.assertTrue(phi.is_isomorphism())

    def test_json_round_trip(self):
        for M in SMALL[:8]:
            rec = fd.from_json(fd.to_json(fd.foundation(M)))
            self.assertTrue(fd.are_isomorphic(rec.pasture, fd.as_pasture(M)))
            self.assertTrue(fd.matroids_are_equal(rec.matroid, M))

    def test_mixed_labels(self):
        M = fd.Matroid.from_nonbases(ground=[1, "a", 2, "b"], nonbases=[{1, "a"}], rank=2)
        self.assertEqual(len(M.hyperplanes()), 3)
        self.assertTrue(str(fd.foundation(M)))
        self.assertTrue(M._repr_html_())

    def test_blz_notes(self):
        for tag, note in fd._BLZ_NOTES.items():
            self.assertEqual(fd.blz(tag).metadata["note"], note)
        self.assertTrue(fd.are_isomorphic(fd.blz("FHydra4"), fd.as_pasture(fd.spike(3, ["yxx"]))))


class Documentation(unittest.TestCase):
    """The tutorial and the notebooks run, and every value that the tutorial
    states in a comment of the form  '# -> value'  is correct."""

    def test_tutorial(self):
        import contextlib
        import io
        import tempfile
        blocks = re.findall(r"```python\n(.*?)```", read("FOUNDATION_TUTORIAL.md"), re.S)
        self.assertGreater(len(blocks), 20)
        env, checked = {}, 0
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as tmp:
            os.chdir(tmp)
            try:
                for block in blocks:
                    for line in block.splitlines():
                        if re.match(r"\S.*# -> ", line):
                            code, value = line.split("# -> ", 1)
                            block = block.replace(line, f"_check(({code.strip()}), {value.strip()!r})")
                            checked += 1

                    def _check(got, expected, block=block):
                        self.assertEqual(str(got), expected)
                    env["_check"] = _check
                    with self.subTest(block=block[:300]), contextlib.redirect_stdout(io.StringIO()):
                        exec(block, env)
            finally:
                os.chdir(cwd)
        self.assertGreater(checked, 40)

    def test_tour(self):
        """The page "A quick tour" can be built (this runs its examples), and
        its picture of R8 is correct."""
        import tempfile
        env = {"__name__": "make_tour", "__file__": os.path.join(ROOT, "tour", "make_tour.py")}
        exec(compile(read("tour/make_tour.py"), "make_tour.py", "exec"), env)
        with tempfile.TemporaryDirectory() as tmp:
            with open(env["build"](tmp), encoding="utf-8") as f:
                page = f.read()
            self.assertTrue(os.path.exists(os.path.join(tmp, "foundation.py")))
        for text in ("2 0\n3 1\n4 2\n5 3\n7 5\n8 6\n9 7", "D \u2297 D", "[6, 7; 0, 2]_{4, 5}", "{2: 15}"):
            self.assertIn(text, page)
        self.assertEqual(page.count("</script>"), 3)
        cube = env["CUBE"]
        planes = {frozenset(S) for S in combinations(cube, 4)
                  if sp.Matrix([[1, *cube[v]] for v in S]).det() == 0}
        self.assertEqual(planes, set(map(frozenset, fd.nonbases(fd.oxley_R8()))))
        points = env["FANO"]
        lines = {frozenset(S) for S in combinations(points, 3)
                 if sp.Matrix([[1, *points[v]] for v in S]).det() == 0}
        self.assertEqual(lines, set(map(frozenset, env["FANO_LINES"])))
        self.assertEqual(lines, set(map(frozenset, fd.nonbases(fd.nonfano_matroid()))))
        self.assertEqual(lines | {frozenset({4, 5, 6})}, set(map(frozenset, fd.nonbases(fd.fano_matroid()))))

    def test_reference(self):
        """The reference page contains everything in the package, and its links work."""
        import tempfile
        env = {"__name__": "make_reference", "__file__": os.path.join(ROOT, "tour", "make_reference.py")}
        exec(compile(read("tour/make_reference.py"), "make_reference.py", "exec"), env)
        found, second = env["public_objects"]()
        self.assertEqual(sorted(env["assigned_names"]()), sorted(found), "Add new functions to TOPICS in tour/make_reference.py")
        with tempfile.TemporaryDirectory() as tmp:
            with open(env["build"](tmp), encoding="utf-8") as f:
                page = f.read()
        self.assertNotRegex(page, r"@[A-Z]+@")
        self.assertIn(fd.__version__, page)
        ids = re.findall(r" id='([^']+)'", page)
        self.assertEqual(len(ids), len(set(ids)))
        for target in re.findall(r"href='#([^']+)'", page):
            self.assertIn(target, ids)
        for name in [*found, *(n for names in second.values() for n in names)]:
            self.assertRegex(page, rf"data-name='[^']*\b{name}\b[^']*'")
        for name, rank, size, foundation in [("oxley_R8", 4, 8, "D \u2297 D"), ("fano_matroid", 3, 7, "F_2"), ("oxley_S_5_6_12", 6, 12, "F_3")]:
            self.assertRegex(page, rf"id='{name}' .*?</code></td><td>{rank}</td><td>{size}</td><td>{foundation}</td>")
        # tags are balanced
        for tag in ("details", "summary", "div", "section", "table", "tr", "dl", "ul", "code", "pre", "p", "span", "h4"):
            self.assertEqual(len(re.findall(rf"<{tag}[ >]", page)), page.count(f"</{tag}>"), tag)

    def test_descriptions(self):
        """Everything has a description, and the examples in them are right."""
        import doctest
        import inspect
        for name, o in vars(fd).items():
            if name.startswith("_") or getattr(o, "__module__", None) != fd.__name__:
                continue
            self.assertTrue((inspect.getdoc(o) or "").strip(), name)
            if inspect.isclass(o):
                for n, v in vars(o).items():
                    f = v.fget if isinstance(v, property) else getattr(v, "__func__", v)
                    if not n.startswith("_") and inspect.isfunction(f):
                        self.assertTrue((f.__doc__ or "").strip(), f"{name}.{n}")
        result = doctest.testmod(fd, extraglobs={"fd": fd})
        self.assertEqual(result.failed, 0)
        self.assertGreater(result.attempted, 15)
        M = fd.oxley_R8()
        self.assertEqual(str(M.show_hexagons()), str(fd.foundation(M).show_hexagons()))

    def test_macaulay2_table(self):
        """The Python side of the table in the last section of the tutorial."""
        table = read("FOUNDATION_TUTORIAL.md").split("## 14. Coming from Macaulay2")[1]
        rows = re.findall(r"^\| `.*` \| (.*) \|$", table, re.M)
        M, N = fd.uniform_matroid(2, 4), fd.uniform_matroid(2, 4)
        g = fd.minor_hom(fd.uniform_matroid(2, 5), delete={5})
        env = {"fd": fd, "M": M, "N": N, "P": fd.as_pasture(M), "Q": fd.as_pasture(N), "E": [1, 2, 3],
               "B": [{1, 2}, {1, 3}], "C": [{2, 3}], "X": [{2, 3}], "f": fd.morphisms(g.target, 5)[0], "g": g}
        self.assertGreater(len(rows), 25)
        for row in rows:
            for code in re.findall(r"`(.*?)`", row):
                with self.subTest(code=code):
                    if code == "fd.fiber_coproduct(f, g)":          # needs a common source
                        self.assertTrue(fd.fiber_coproduct(env["f"], env["f"]))
                    else:
                        self.assertIsNotNone(eval(code, env))

    def test_notebooks(self):
        """The notebooks are blank, except for a cell that loads the package and instructions that work."""
        installs = {"content/blank/matroids.ipynb": "%pip install -q matroid-foundations",
                    "notebooks/foundations_colab.ipynb":
                        "%pip install -q https://github.com/mbaker386/foundations/archive/refs/heads/main.zip"}
        for name, install in installs.items():
            with self.subTest(notebook=name):
                cells = [(c["cell_type"], "".join(c["source"])) for c in json.loads(read(name))["cells"]]
                self.assertEqual([kind for kind, _ in cells], ["markdown", "code", "markdown", "code"])
                self.assertEqual(cells[1][1].splitlines(),
                                 ['print("Loading the software, please wait ...")', install,
                                  "import foundation as fd", 'print("Ready. This is version", fd.__version__)'])
                self.assertEqual(cells[3][1], "")
                example = re.search(r"^    (fd\..*)$", cells[2][1], re.M).group(1)
                self.assertIn("<", eval(example, {"fd": fd})._repr_html_())

    def test_notebook_is_part_of_the_site(self):
        """Links lead to a notebook that exists, and the website offers the package to it."""
        for name in ("README.md", "FOUNDATION_TUTORIAL.md", "content/intro.ipynb", "tour/make_tour.py"):
            paths = re.findall(r"index\.html\?path=([\w/.]+\.ipynb)", read(name))
            self.assertTrue(paths, name)
            for path in paths:
                self.assertTrue(os.path.exists(os.path.join(ROOT, "content", path)), f"{name}: {path}")
        self.assertIn("pip wheel . --no-deps -w pypi", read(".github/workflows/deploy.yml"),
                      "In .github/workflows/deploy.yml, the line that copies foundation.py must end with "
                      "&& pip wheel . --no-deps -w pypi")


if __name__ == "__main__":
    unittest.main()
