"""Tests for counting and enumerating morphisms, certificates of
nonrepresentability, extensions from minors, and automorphisms of matroids
with their action on foundations.  Run:  python3 tests/test_symmetries.py
"""
import copy
import os
import random
import sys
import tracemalloc
import unittest
from collections import Counter
from itertools import combinations, islice, permutations, product

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import foundation as fd


def key(phi):
    return tuple(phi.torsion_generator_images), tuple(phi.free_generator_images)


def tensor_power_of_U(n):
    return fd.pasture(name="U_power", generators=[f"{c}{j}" for j in range(n) for c in "xy"],
                      hexagons=[(f"x{j}", f"y{j}") for j in range(n)])


def free_pasture(n):
    return fd.pasture(name="Free", generators=[f"x{j}" for j in range(n)])


def all_maps(P, Q):
    """Hom(P, Q) for a finite field or Sign, by trying all homomorphisms."""
    units = list(product(*map(range, Q.torsion_moduli)))
    images = [[u for u in units if Q.pow(u, d) == Q.one()] for d in P.torsion_moduli] + [units] * P.free_rank
    out = []
    for c in product(*images):
        phi = fd.PastureMorphism(P, Q, c[:P.ntors], c[P.ntors:])
        if phi.apply(P.epsilon) == Q.epsilon and all(Q.is_fundamental_pair((phi.apply(a), phi.apply(b)))
                                                     for a, b in P.fundamental_pairs):
            out.append(phi)
    return out


class Counting(unittest.TestCase):
    def sources(self):
        # The lattice used by the search has finite index > 1 in the last four.
        index2 = fd.Pasture(name="I", torsion_moduli=(2,), torsion_basis_names=("t",), free_basis_names=("x",),
                            epsilon=(1, 0), representative_pairs=(((0, 2), (0, 3)),))
        index2b = fd.Pasture(name="J", torsion_moduli=(2,), torsion_basis_names=("t",), free_basis_names=("x", "y"),
                             epsilon=(1, 0, 0), representative_pairs=(((0, 2, 0), (0, 3, 0)), ((0, 0, 2), (1, 0, 3)),
                                                                      ((0, 1, 2), (0, 0, 5))))
        return [fd.as_pasture(X) for X in (
            fd.f1_pm(), fd.f2(), fd.f3(), fd.dyadic(), fd.near_regular(), fd.sign(), fd.weak_sign(), free_pasture(2),
            fd.uniform_matroid(2, 5), fd.fano_matroid(), fd.oxley_R8(), fd.r9b_matroid(), fd.gf(4), fd.gf(5),
            fd.tensor_product(fd.dyadic(), fd.near_regular())[0] if isinstance(fd.tensor_product(fd.dyadic(), fd.near_regular()), tuple)
            else fd.tensor_product(fd.dyadic(), fd.near_regular()),
            fd.golden(), fd.blz("F21a"), index2, index2b)]

    def test_against_exhaustive_search(self):
        for P in self.sources():
            for Q in (fd.gf(2), fd.gf(3), fd.gf(4), fd.gf(5), fd.gf(7), fd.sign(), fd.krasner()):
                if (Q.group_size() or 1) ** P.free_rank > 2000:
                    continue
                with self.subTest(source=P.name, target=Q.name):
                    expected = {key(f) for f in all_maps(P, Q)}
                    listed = fd.morphisms(P, Q)
                    self.assertEqual({key(f) for f in listed}, expected)
                    self.assertEqual(len(listed), len(expected))
                    self.assertEqual([key(f) for f in fd.iter_morphisms(P, Q)], [key(f) for f in listed])
                    self.assertEqual(fd.num_morphisms(P, Q), len(expected))
                    self.assertEqual(fd.has_morphism(P, Q), bool(expected))

    def test_known_counts(self):
        for P, Q, n in [(fd.f2(), 5, 0), (fd.f2(), 4, 1), (fd.elliptic_matroid(11), 7, 5), (free_pasture(3), 5, 64),
                        (free_pasture(3), fd.sign(), 8), (fd.vamos_matroid(), fd.sign(), 2688),
                        (fd.uniform_matroid(2, 5), 7, 20), (fd.near_regular(), fd.near_regular(), 6)]:
            self.assertEqual(fd.num_morphisms(P, Q), n)
            self.assertEqual(len(fd.morphisms(P, Q)), n)
            self.assertEqual(sum(1 for _ in fd.iter_morphisms(P, Q)), n)
        self.assertEqual(fd.num_isomorphisms(fd.near_regular(), fd.near_regular()), 6)
        for n in range(1, 4):
            self.assertEqual(fd.num_morphisms(tensor_power_of_U(n), 7), 5 ** n)
        self.assertEqual(fd.num_morphisms(fd.uniform_matroid(2, 5), 101), 99 * 98)

    def test_counts_too_large_to_enumerate(self):
        """These would never end if the maps were enumerated."""
        self.assertEqual(fd.num_morphisms(free_pasture(60), fd.sign()), 2 ** 60)
        self.assertEqual(fd.num_morphisms(tensor_power_of_U(24), 7), 5 ** 24)
        self.assertEqual(fd.num_morphisms(tensor_power_of_U(24), fd.sign()), 3 ** 24)

    def test_limits(self):
        P, Q = fd.as_pasture(fd.uniform_matroid(2, 5)), fd.gf(7)
        everything = [key(f) for f in fd.morphisms(P, Q)]
        for k in (0, 1, 3, 100):
            self.assertEqual([key(f) for f in fd.iter_morphisms(P, Q, max_results=k)], everything[:k])
        with self.assertRaises(ValueError):
            fd.iter_morphisms(P, Q, max_results=-1)
        # the list interface has always taken 0 to mean "no limit"
        self.assertEqual(len(fd.morphisms(P, Q, max_results=0)), 20)
        self.assertEqual([key(f) for f in fd.morphisms(P, Q, max_results=3)], everything[:3])
        self.assertEqual([key(f) for f in fd.morphisms(P, Q, find_one=True, max_results=3)], everything[:1])
        self.assertEqual(fd.num_morphisms(P, Q), 20)

    def test_lazy_and_independent(self):
        P = tensor_power_of_U(24)                         # 5^24 maps
        first, second = fd.iter_morphisms(P, 7), fd.iter_morphisms(P, 7)
        a = [key(next(first)) for _ in range(5)]
        b = []
        for _ in range(5):
            b.append(key(next(second)))
            next(first)
        self.assertEqual(a, b)
        self.assertTrue(next(first).is_pasture_morphism())

    def test_errors_come_at_once(self):
        P = free_pasture(1)
        for f in (fd.iter_morphisms, fd.morphisms, fd.num_morphisms, fd.has_morphism):
            with self.assertRaisesRegex(ValueError, "not\\s+generated"):
                f(P, fd.near_regular())
            with self.assertRaisesRegex(ValueError, "candidates"):
                f(free_pasture(30), 5)

    def test_memory(self):
        P, Q = fd.as_pasture(fd.uniform_matroid(2, 5)), fd.gf(47)
        fd.num_morphisms(P, Q)
        tracemalloc.start()
        try:
            self.assertEqual(fd.num_morphisms(P, Q), 45 * 44)
            counting = tracemalloc.get_traced_memory()[1]
            tracemalloc.reset_peak()
            maps = fd.morphisms(P, Q)
            listing = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
        self.assertEqual(len(maps), 45 * 44)
        self.assertLess(5 * counting, listing)


class Certificates(unittest.TestCase):
    def test_kinds(self):
        for M in (fd.vamos_matroid(), fd.nonpappus_matroid(), fd.nondesargues_matroid()):
            for c in (fd.nonrepresentability_certificate(M), fd.nonrepresentability_certificate(M, method="cross_ratio")):
                self.assertEqual(c.kind, "cross_ratio")
                self.assertIsInstance(c, fd.NonrepresentabilityCertificate)
                self.assertTrue(c.verify())
                F = fd.canonical_foundation(M)
                self.assertEqual(F.cross_ratio(*c.elements, J=c.J), fd.as_pasture(F).one())
        for M in (fd.r9a_matroid(), fd.r9b_matroid()):
            for N in (M, M.dual()):
                self.assertIsNone(fd.nonrepresentability_certificate(N, method="cross_ratio"))
                c = fd.nonrepresentability_certificate(N)
                self.assertEqual(c.kind, "two_relations")
                self.assertIsInstance(c, fd.NonrepresentabilityCertificate)
                self.assertTrue(c.verify())
                self.assertEqual(str(c), str(fd.nonrepresentability_certificate(N)))
                self.assertIn("<svg", c.show_hexagons())
        for M in (fd.oxley_R8(), fd.pappus_matroid(), fd.uniform_matroid(2, 6)):
            self.assertIsNone(fd.nonrepresentability_certificate(M))
        with self.assertRaises(ValueError):
            fd.nonrepresentability_certificate(fd.vamos_matroid(), method="other")

    def test_printed_equations(self):
        """What is printed is true in the foundation, read from the text."""
        import re
        M = fd.r9b_matroid()
        text = str(fd.nonrepresentability_certificate(M))
        F = fd.foundation(M, t1_mode="full").canonical()
        P = fd.as_pasture(F)

        def value(s):
            m = re.fullmatch(r"\[(\d), (\d); (\d), (\d)\]_\{(\d), (\d)\}", s.strip())
            *q, j, k = map(int, m.groups())
            return F.cross_ratio(*q, J=[j, k])
        lines = {t.split("=", 1)[0].strip(): t.split("=")[1:] for t in text.splitlines() if re.match(r"  (a|b|ab) +=", t)}
        a, a2 = map(value, lines["a"])
        b, ab = value(lines["b"][0]), value(lines["ab"][0])
        self.assertEqual(a, a2)
        self.assertEqual(ab, P.mul(a, b))
        self.assertTrue(P.is_fundamental_pair((a, b)) and P.is_fundamental_pair((a, ab)))

    def test_altered_certificates_fail(self):
        c = fd.nonrepresentability_certificate(fd.r9a_matroid())
        J, (p, q, r, s) = c.first
        K = c.second[0]
        for name, value in [("first", (J, (p, r, q, s))), ("first", (J, (p, q, r, 99))), ("first", (J[:1], (p, q, r, s))),
                            ("first", (J, (p, q, r))), ("first", (J, (p, p, r, s))), ("first", (K, (p, q, r, s))),
                            ("first", c.second), ("matroid", fd.r9a_matroid().dual())]:
            d = copy.copy(c)
            setattr(d, name, value)
            self.assertFalse(d.verify(), (name, value))
        c = fd.nonrepresentability_certificate(fd.vamos_matroid())
        a, b, r, s = c.elements
        for name, value in [("elements", (a, r, b, s)), ("J", (0, 1)), ("matroid", fd.oxley_R8()),
                            ("hyperplanes", c.hyperplanes[::-1])]:
            d = copy.copy(c)
            setattr(d, name, value)
            self.assertFalse(d.verify(), (name, value))

    def test_no_false_certificates(self):
        """Matroids given by matrices never have a certificate."""
        rng = random.Random(3)
        for _ in range(40):
            q, r = rng.choice([2, 3, 4, 5, 7]), rng.choice([2, 3])
            A = [[rng.randrange(q) for _ in range(rng.choice([7]))] for _ in range(r)]
            try:
                M = fd.matroid_from_matrix(A, q)
            except ValueError:
                continue
            self.assertIsNone(fd.nonrepresentability_certificate(M))


class Extensions(unittest.TestCase):
    def test_reference_table(self):
        P, U = fd.pappus_matroid(), fd.uniform_matroid(2, 4)
        i, j = fd.minor_hom(P, delete={0}), fd.minor_hom(U, delete={4})
        for f, Q, histogram in [(i, 7, {0: 3, 1: 14}), (i, 8, {0: 6, 1: 18}), (i, 9, {0: 6, 1: 30}), (i, 11, {0: 9, 1: 54}),
                                (fd.minor_hom(P, contract={0}, delete={2, 5, 6, 7}), 7, {2: 2, 3: 2, 4: 1}),
                                (j, 2, {0: 1}), (j, fd.sign(), {3: 1}), (fd.minor_hom(U), 2, {}), (fd.minor_hom(U), 7, {1: 5})]:
            p = fd.extension_profile(f, Q)
            self.assertEqual(p.histogram, histogram)
            self.assertEqual(sum(histogram.values()), p.num_minor)
            self.assertEqual(sum(k * n for k, n in histogram.items()), p.num_matroid)
            self.assertEqual(p.is_injective, set(histogram) <= {0, 1})
            self.assertEqual(p.is_surjective, 0 not in histogram)
        self.assertEqual(str(fd.extension_profile(i, 7)),
                         "Of 17 minor classes over GF(7), 14 extend uniquely and 3 have no extension.")

    def test_fibers(self):
        """Against a filter of the complete list."""
        cases = [(fd.pappus_matroid(), {0}, set()), (fd.pappus_matroid(), {1}, {0}), (fd.uniform_matroid(3, 6), {6}, set()),
                 (fd.uniform_matroid(3, 6), {6}, {1}), (fd.oxley_P8(), {1}, {5}), (fd.r9b_matroid(), {0, 1}, set()),
                 (fd.oxley_R8(), set(), {1}), (fd.ag23_matroid(), {0, 4}, set()), (fd.elliptic_matroid(11), {0, 1}, set())]
        for M, D, C in cases:
            i = fd.minor_hom(M, delete=D, contract=C)
            for Q in (fd.gf(4), fd.gf(5), fd.gf(7), fd.sign(), fd.dyadic()):
                with self.subTest(matroid=M.name, delete=D, contract=C, target=Q.name):
                    fibers = {key(phi): [] for phi in fd.morphisms(i.source, Q)}
                    for psi in fd.morphisms(i.target, Q):
                        fibers[key(psi.compose(i))].append(key(psi))
                    p = fd.extension_profile(i, Q)
                    self.assertEqual({key(phi): n for phi, n in p.items()}, {k: len(v) for k, v in fibers.items()})
                    self.assertEqual(p.histogram, dict(sorted(Counter(map(len, fibers.values())).items())))
                    self.assertEqual(p.image_size, sum(1 for v in fibers.values() if v))
                    missing = p.missing_example()
                    self.assertEqual(missing is None, all(fibers.values()))
                    if missing is not None:
                        self.assertEqual(fibers[key(missing)], [])
                        self.assertIsNone(next(fd.iter_extensions(i, missing), None))
                    for phi in islice(fd.iter_morphisms(i.source, Q), 12):
                        found = [key(psi) for psi in fd.iter_extensions(i, phi)]
                        self.assertEqual(sorted(found), sorted(fibers[key(phi)]))
                        self.assertEqual(p.count(phi), len(found))
                        self.assertEqual(len(list(fd.iter_extensions(i, phi, max_results=1))), min(1, len(found)))

    def test_geometry(self):
        """In PG(2,7) the ten lines through pairs of five points in general
        position miss exactly seven points, for each such set of points."""
        i = fd.minor_hom(fd.uniform_matroid(3, 6), delete={6})
        self.assertEqual(fd.extension_profile(i, 7).histogram, {7: 20})

    def test_matrices(self):
        """An extension restricts to the given matrix, up to rescaling."""
        M = fd.pappus_matroid()
        i = fd.minor_hom(M, delete={0})
        phi, n = next((phi, n) for phi, n in fd.extension_profile(i, 7).items() if n)
        R = fd.representation_from_morphism(M, next(fd.iter_extensions(i, phi)))
        self.assertTrue(R.verify())
        S = fd.representation_from_morphism(i.minor, phi)
        FM, FN = fd.canonical_foundation(M), fd.canonical_foundation(i.minor)
        for quad, u, _v in fd.as_pasture(FN)._cross_ratio_labels().entries:
            J, (a, b, c, d) = fd._cross_ratio_columns(i.minor, quad)
            values = []
            for X in (R, S):
                det = lambda x, y: X._det(tuple(J) + (x, y))
                F = X.field if hasattr(X, "field") else None
                values.append((det(a, c), det(b, d), det(a, d), det(b, c)))
            (p, q, r, s), (p2, q2, r2, s2) = values
            G = fd._field(7)
            self.assertEqual(G.mul(G.mul(p, q), G.mul(r2, s2)), G.mul(G.mul(p2, q2), G.mul(r, s)))

    def test_successive_minors(self):
        M = fd.uniform_matroid(3, 6)
        a = fd.minor_hom(M, delete={6})
        b = fd.minor_hom(a.minor, contract={1})
        c = fd.minor_hom(M, delete={6}, contract={1})
        self.assertEqual(key(a.compose(b)), key(c))
        for Q in (7, fd.sign()):
            self.assertEqual(fd.extension_profile(a.compose(b), Q).histogram, fd.extension_profile(c, Q).histogram)

    def test_coloops(self):
        M = fd.direct_sum(fd.uniform_matroid(2, 4), fd.uniform_matroid(1, 1))
        p = fd.extension_profile(fd.minor_hom(M, delete=set(M.coloops())), 7)
        self.assertEqual(p.histogram, {1: 5})
        self.assertTrue(p.is_injective and p.is_surjective)

    def test_other_presentations(self):
        """Representations of the minor may come from another presentation of
        its foundation, or from a file."""
        M = fd.pappus_matroid()
        i = fd.minor_hom(M, delete={0})
        p = fd.extension_profile(i, 7)
        full = fd.foundation(i.minor, t1_mode="full")
        saved = fd.from_json(fd.to_json(full)).pasture
        for source in (full, saved):
            counts = Counter()
            for phi in fd.iter_morphisms(source, 7):
                counts[p.count(phi)] += 1
                self.assertEqual(sum(1 for _ in fd.iter_extensions(i, phi)), p.count(phi))
            self.assertEqual(counts, Counter(p.histogram))
        # and the parent as well
        j = fd.minor_hom(fd.foundation(M, t1_mode="full").canonical(), delete={0})
        self.assertEqual(fd.extension_profile(j, 7).histogram, p.histogram)
        for phi in fd.iter_morphisms(i.source, 7):
            self.assertEqual(sum(1 for _ in fd.iter_extensions(j, phi)), p.count(phi))

    def test_wrong_maps_are_rejected(self):
        M = fd.pappus_matroid()
        i, other = fd.minor_hom(M, delete={0}), fd.minor_hom(M, delete={1})
        p = fd.extension_profile(i, 7)
        good = next(fd.iter_morphisms(i.source, 7))
        broken = fd.PastureMorphism(good.source, good.target, good.torsion_generator_images,
                                    tuple((x[0] + 1,) for x in good.free_generator_images))
        for phi in (next(fd.iter_morphisms(other.source, 7)), next(fd.iter_morphisms(i.source, 8)),
                    next(fd.iter_morphisms(fd.near_regular(), 7)), broken):
            with self.assertRaises(ValueError):
                p.count(phi)
        with self.assertRaises(ValueError):
            fd.iter_extensions(i, next(fd.iter_morphisms(other.source, 7)))
        with self.assertRaises(ValueError):
            fd.iter_extensions(i, good, max_results=-1)


def all_automorphisms(M):
    """Backtracking on the ranks of small sets, without the search used by the
    package."""
    E, B, r = list(M.ground), {frozenset(b) for b in M.bases}, M.rank_M
    ranks = {}

    def rank(S):
        S = frozenset(S)
        if S not in ranks:
            ranks[S] = max(len(S & b) for b in B)
        return ranks[S]

    def extend(images):
        k = len(images)
        if k == len(E):
            g = dict(zip(E, images))
            if {frozenset(g[x] for x in b) for b in B} == B:
                yield g
            return
        for y in E:
            if y not in images and all(rank([E[i] for i in c] + [E[k]]) == rank([images[i] for i in c] + [y])
                                       for m in range(r) for c in combinations(range(k), m)):
                yield from extend(images + [y])
    return list(extend([]))


def parallel_pairs():
    return fd.Matroid.from_nonbases(range(1, 7), [{1, 2}, {3, 4}], rank=2, name="parallel pairs")


class Actions(unittest.TestCase):
    def test_reference_table(self):
        T = fd.elliptic_matroid(11)
        for M, generators, orders, orbits, rays in [
                (fd.pappus_matroid(), None, (108, 36, 3), {7: [2, 12], 8: [18], 9: [12, 18]}, None),
                (fd.oxley_R8(), None, (192, 2, 96), {"weak": [1, 1, 2]}, [2]),
                (fd.uniform_matroid(2, 4), None, (24, 6, 4), {"sign": [3]}, [3]),
                (parallel_pairs(), None, (16, 2, 8), {"sign": [1, 2]}, [1, 2]),
                (T, [{x: 2 * x % 11 for x in T.ground}], (10, 5, 2), {"sign": [5]}, [5]),
                (T, [], (1, 1, 1), {"sign": [1] * 5}, [1] * 5)]:
            with self.subTest(matroid=M.name, generators=generators):
                A = fd.foundation_action(M, generators)
                self.assertEqual((A.group_order, A.image_order, A.kernel_order), orders)
                for name, sizes in orbits.items():
                    Q = {"weak": fd.weak_sign(), "sign": fd.sign()}.get(name, name)
                    self.assertEqual([o.size for o in A.orbits(Q)], sizes)
                if rays is not None:
                    self.assertEqual([o.size for o in A.ray_orbits()], rays)

    def test_image_can_be_smaller_than_all_automorphisms(self):
        """The same foundation, but fewer relabelings."""
        U, N = fd.uniform_matroid(2, 4), parallel_pairs()
        self.assertTrue(fd.are_isomorphic(U, N))
        self.assertEqual([len(fd.automorphisms(U)), len(fd.automorphisms(N))], [6, 6])
        self.assertTrue(fd.foundation_action(U).is_surjective())
        self.assertFalse(fd.foundation_action(N).is_surjective())

    def test_known_groups(self):
        for M, order in [(fd.fano_matroid(), 168), (fd.ag23_matroid(), 432), (fd.oxley_S_5_6_12(), 95040),
                         (fd.projective_geometry(3, 2), 20160), (fd.uniform_matroid(3, 9), 362880),
                         (fd.vamos_matroid(), 64), (fd.uniform_matroid(0, 3), 6), (fd.uniform_matroid(0, 0), 1)]:
            self.assertEqual(fd.matroid_automorphism_group(M).order, order, M.name)

    def matroids(self):
        rng = random.Random(8)
        out = [fd.pappus_matroid(), fd.uniform_matroid(2, 4), fd.nonfano_matroid(), fd.r9b_matroid(), fd.vamos_matroid(),
               parallel_pairs(), fd.uniform_matroid(1, 3), fd.uniform_matroid(3, 3), fd.elliptic_matroid(11),
               fd.Matroid.from_nonbases([1, "1", 2, "2", "x"], [{1, "1"}], rank=2, name="mixed labels")]
        while len(out) < 30:                             # these have loops, coloops and parallel elements
            r, n, q = rng.choice([1, 2, 3, 3]), rng.randint(4, 7), rng.choice([2, 3, 5])
            A = [[rng.randrange(q) if rng.random() < .7 else 0 for _ in range(n)] for _ in range(r)]
            if r <= n and fd._int_matrix_rank(A) == r:
                try:
                    out.append(fd.matroid_from_matrix(A, q))
                except ValueError:
                    pass
        return out

    def test_group_law(self):
        rng = random.Random(1)
        for M in self.matroids():
            with self.subTest(matroid=M.name or str(M), bases=len(M.bases)):
                group = all_automorphisms(M)
                A = fd.foundation_action(M)
                P, F = A.pasture, A.foundation
                self.assertEqual(A.group_order, len(group))
                identity = {e: e for e in M.ground}
                self.assertEqual(key(A.induced(identity)), key(fd._identification(P, P)))
                if len(group) <= 120:
                    self.assertEqual({tuple(g[e] for e in M.ground) for g in A.group.elements()},
                                     {tuple(g[e] for e in M.ground) for g in group})
                    rho = [key(A.induced(g)) for g in group]
                    self.assertEqual(len(set(rho)), A.image_order)
                    trivial = {tuple(g[e] for e in M.ground) for g, f in zip(group, rho) if f == key(A.induced(identity))}
                    self.assertEqual({tuple(g[e] for e in M.ground) for g in A.kernel.elements()}, trivial)
                for _ in range(3):
                    g, h = rng.choice(group), rng.choice(group)
                    gh = {e: g[h[e]] for e in M.ground}
                    self.assertEqual(key(A.induced(gh)), key(A.induced(g).compose(A.induced(h))))
                    self.assertIn(g, A.group)
                    w = tuple(rng.randint(-3, 3) for _ in range(P.free_rank))
                    self.assertEqual(A.act(g, A.act(h, w)), A.act(gh, w))
                    for Q in (fd.sign(), fd.gf(7)):
                        for phi in islice(fd.iter_morphisms(P, Q), 2):
                            self.assertEqual(key(A.act(g, A.act(h, phi))), key(A.act(gh, phi)))
                            moved = A.act(g, phi)
                            for quad, u, v in P._cross_ratio_labels().entries[:6]:
                                a, b, c, d = [frozenset(g[e] for e in H) for H in quad]
                                self.assertEqual(moved.apply(F.cross_ratio(a, b, c, d)), phi.apply(u))
                                self.assertEqual(moved.apply(F.cross_ratio(a, c, b, d)), phi.apply(v))

    def test_noncommuting_example(self):
        M = fd.uniform_matroid(2, 4)
        g, h = {1: 2, 2: 1, 3: 3, 4: 4}, {1: 1, 2: 3, 3: 2, 4: 4}
        a, b = fd.induced_automorphism(M, g), fd.induced_automorphism(M, h)
        gh, hg = ({e: s[t[e]] for e in M.ground} for s, t in ((g, h), (h, g)))
        self.assertNotEqual(key(a.compose(b)), key(b.compose(a)))
        self.assertEqual(key(fd.induced_automorphism(M, gh)), key(a.compose(b)))
        self.assertEqual(key(fd.induced_automorphism(M, hg)), key(b.compose(a)))
        F = fd.canonical_foundation(M)
        for q in permutations(M.ground):
            self.assertEqual(a.apply(F.cross_ratio(*q, J=[])), F.cross_ratio(*map(g.get, q), J=[]))

    def test_minors(self):
        """An automorphism that preserves the deleted and the contracted set
        gives a commutative square."""
        for M, D, C in [(fd.pappus_matroid(), {0}, set()), (fd.uniform_matroid(3, 6), {6}, {1}), (fd.oxley_R8(), {1}, {2})]:
            i = fd.minor_hom(M, delete=D, contract=C)
            n = 0
            for g in fd.matroid_automorphism_group(M).elements():
                if {g[e] for e in D} == D and {g[e] for e in C} == C and n < 6:
                    n += 1
                    small = fd.induced_automorphism(i.minor, {e: g[e] for e in i.minor.ground})
                    self.assertEqual(key(fd.induced_automorphism(M, g).compose(i)), key(i.compose(small)))
            self.assertGreater(n, 1)

    def test_orbits(self):
        M = fd.pappus_matroid()
        A = fd.foundation_action(M)
        maps = {key(f) for f in fd.iter_morphisms(A.pasture, 7)}
        orbits = A.orbits(7)
        self.assertEqual(sorted(key(f) for o in orbits for f in o), sorted(maps))
        for o in orbits:
            self.assertEqual(len(o), o.size)
            members = {key(f) for f in o.members()}
            self.assertEqual({key(A.act(g, o.representative)) for g in A.group.elements()}, members)
            self.assertTrue(fd.representation_from_morphism(M, o.representative).verify())
        again = fd.foundation_action(fd.pappus_matroid()).orbits(7)
        self.assertEqual([key(o.representative) for o in again], [key(o.representative) for o in orbits])
        with self.assertRaisesRegex(RuntimeError, "max_maps"):
            A.orbits(7, max_maps=13)
        # signs: the orbits are the classes of orientations up to relabeling
        U = fd.foundation_action(fd.uniform_matroid(2, 5))
        self.assertEqual([o.size for o in U.orbits(fd.sign())], [12])
        self.assertTrue(fd.chirotope_from_morphism(U.matroid, U.orbits(fd.sign())[0].representative).verify())

    def test_ray_orbits(self):
        A = fd.foundation_action(fd.uniform_matroid(2, 5))
        fan = fd.reduced_dressian(A.foundation)
        orbits = A.ray_orbits(fan)
        self.assertEqual([o.size for o in orbits], [10])
        self.assertEqual(sorted(orbits[0]), sorted(fan.rays()))
        self.assertEqual([o.size for o in fd.foundation_action(fd.uniform_matroid(2, 6)).ray_orbits()], [10, 15])
        with self.assertRaises(ValueError):
            A.ray_orbits(fd.reduced_dressian(fd.foundation(fd.uniform_matroid(2, 5), t1_mode="full")))

    def test_presentations(self):
        """The induced automorphism does not depend on the presentation."""
        M = fd.r9b_matroid()
        g = fd.matroid_automorphism_group(M).generators[0]
        f = fd.induced_automorphism(M, g)
        for F in (fd.foundation(M, t1_mode="full"), fd.foundation(M, t1_mode="full").canonical()):
            A = fd.foundation_action(F)
            theta = fd._identification(A.pasture, f.source)
            self.assertEqual(key(theta.compose(A.induced(g))), key(f.compose(theta)))
            phi = next(fd.iter_morphisms(A.pasture, fd.weak_sign()))
            self.assertEqual(key(A.act(g, phi).compose(fd._identification(f.source, A.pasture))),
                             key(fd.foundation_action(M).act(g, phi)))

    def test_bad_permutations(self):
        M = fd.pappus_matroid()
        E = M.ground
        for g, text in [({0: 1, 1: 0}, "image for each"), ({e: 0 for e in E}, "not a permutation"),
                        (dict(zip(E, E[1:] + E[:1])), "preserve"), ({**{e: e for e in E}, 99: 99}, "nothing else")]:
            for f in (fd.induced_automorphism, lambda M, g: fd.foundation_action(M, [g]),
                      lambda M, g: fd.matroid_automorphism_group(M, [g])):
                with self.assertRaisesRegex(ValueError, text):
                    f(M, g)
            self.assertNotIn(g, fd.matroid_automorphism_group(M))
        with self.assertRaises(TypeError):
            fd.induced_automorphism(M, [1, 0])
        with self.assertRaisesRegex(RuntimeError, "node_budget"):
            fd.matroid_automorphism_group(M, node_budget=2)


if __name__ == "__main__":
    unittest.main()
