"""Behavior checks from an independent review of the July 2026 version.

Many of them failed on that version (commit 378f575) and describe bugs fixed
in 2026.12.31.2.  Written by GPT; only this header and the import path were
changed.  Run with:  python3 tests/test_review.py
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import unittest
from collections import Counter
from itertools import combinations, permutations

import sympy as sp
from sympy.core.random import seed
import foundation as fd


class Examples(unittest.TestCase):
    """Positive controls for the release, independent of display choices."""

    def test_small_foundations(self):
        for M, expected in [(fd.uniform_matroid(2, 4), fd.near_regular()),
                            (fd.fano_matroid(), fd.f2()),
                            (fd.nonfano_matroid(), fd.dyadic()),
                            (fd.ag23_matroid(), fd.hexagonal()),
                            (fd.elliptic_matroid(11), fd.t11_foundation())]:
            with self.subTest(name=M.name):
                self.assertTrue(fd.are_isomorphic(fd.Pasture.from_foundation(M), expected))

    def test_two_presentations_and_reduced_relations(self):
        for M in (fd.uniform_matroid(2, 4), fd.fano_matroid(), fd.ag23_matroid()):
            with self.subTest(name=M.name):
                self.assertTrue(fd.verify_t1_reduction(M))
                self.assertTrue(fd.are_isomorphic(fd.Pasture.from_foundation(M),
                                                  fd.flats_foundation(M)))

    def test_pappus_counts(self):
        for M, count, nsign in [(fd.pappus_matroid(), 18, 18),
                                (fd.nonpappus_matroid(), 0, 36)]:
            P = fd.Pasture.from_foundation(M)
            self.assertEqual(fd.num_morphisms(P, fd.gf(8)), count)
            self.assertEqual(fd.num_morphisms(P, fd.sign()), nsign)

    def test_field_obstructions(self):
        for M, J, a, b, c, d in [(fd.nonpappus_matroid(), [6], 2, 5, 7, 8),
                                  (fd.vamos_matroid(), [4, 5], 6, 7, 0, 2)]:
            C = fd.canonical_foundation(M)
            P = fd.Pasture.from_foundation(C)
            u = C.cross_ratio(a, b, c, d, J=J)
            v = C.cross_ratio(a, c, b, d, J=J)
            self.assertEqual(u, P.one())
            self.assertTrue(P.is_fundamental_pair((u, v)))

    def test_prime_power_with_unique_modulus(self):
        reps = fd.representations(fd.ag23_matroid(), 4)
        self.assertEqual(len(reps), 2)
        self.assertTrue(all(r.verified == "full" for r in reps))

    def test_fans(self):
        for M, dim, rays, maximal in [(fd.uniform_matroid(2, 5), 2, 10, 15),
                                       (fd.elliptic_matroid(11), 1, 5, 5)]:
            D = fd.reduced_dressian(M)
            self.assertEqual((D.dim(), len(D.rays()), len(D.cones)), (dim, rays, maximal))
            self.assertTrue(all(D.contains(w) for w in D.rays()))

    def test_extension_fibers(self):
        f = fd.minor_hom(fd.elliptic_matroid(11), contract={0}, delete=set(range(6, 11)))
        self.assertTrue(f.is_pasture_morphism())
        for Q, total in [(fd.sign(), 12), (fd.gf(7), 20)]:
            targets = {h.torsion_generator_images + h.free_generator_images
                       for h in fd.morphisms(f.source, Q)}
            images = f.torsion_generator_images + f.free_generator_images
            fibers = Counter(tuple(g.apply(x) for x in images)
                             for g in fd.morphisms(f.target, Q))
            self.assertEqual(len(targets), total)
            self.assertTrue(set(fibers) <= targets)
            self.assertEqual(sorted(fibers.values()), [1]*5)


class Arithmetic(unittest.TestCase):
    def test_extension_field_reconstruction(self):
        # The current module samples several incompatible field models.
        seed(0)
        matrices = fd.representations(fd.pappus_matroid(), 8)
        self.assertEqual(len(matrices), 18)
        self.assertTrue(all(A.verified == 'full' for A in matrices))

    def test_grs_keeps_characteristic_two(self):
        L, counit = fd.grs_lift(fd.f2())
        self.assertEqual(L.epsilon, L.one())
        self.assertTrue(counit.is_isomorphism())

    def test_grs_fixes_foundations(self):
        L, counit = fd.grs_lift(fd.u25())
        self.assertEqual(L.free_rank, 5)
        self.assertTrue(counit.is_isomorphism())

    def test_grs_golden(self):
        P = fd.pasture_product(fd.gf(4), fd.gf(5))
        L, counit = fd.grs_lift(P)
        self.assertTrue(counit.is_pasture_morphism())
        self.assertTrue(fd.are_isomorphic(L, fd.golden()))

    def test_characteristic_two_universal_ring(self):
        R = fd.universal_ring(fd.f2())
        self.assertEqual((R.count_points(2), R.count_points(3)), (1, 0))
        # For F2 there are no variables. The constants must generate (2).
        rels = [int(sp.sympify(s)) for s in R.relations()]
        from math import gcd
        self.assertEqual(gcd(*rels), 2)

    def test_fundamental_subpasture_with_identity(self):
        for P in (fd.f2(), fd.krasner(), fd.sign(), fd.gf(4)):
            with self.subTest(pasture=P.name):
                _, inclusion = fd.fundamental_sub_pasture(P)
                self.assertTrue(inclusion.is_isomorphism())

    def test_presentation_distinguishes_fields(self):
        values = [fd.f1(), fd.gf(8), fd.Pasture.from_foundation(fd.fano_matroid())]
        self.assertEqual(len({str(x) for x in values}), 3)


class MatroidsAndOutput(unittest.TestCase):
    def test_relation_matrix_matches_sparse_columns(self):
        F = fd.foundation(fd.uniform_matroid(2, 4))
        A = F.multiplicative_relation_matrix()
        self.assertEqual(A.shape, (len(F.generators), F.num_relations()))
        for j, col in enumerate(F.relation_rows_sparse()):
            self.assertEqual(list(A[:, j]), [col.get(i, 0) for i in range(A.rows)])

    def test_chirotope_string_uses_ground_order(self):
        M = fd.elliptic_matroid(11)
        ch = fd.orientations(M, max_results=1)[0]
        symbols = {-1: "-", 0: "0", 1: "+"}
        expected = "".join(symbols[ch.chi(*B)] for B in combinations(M.ground, M.rank_M))
        self.assertEqual(ch.chirotope_string(), expected)

    def test_uniform_positive_in_every_order(self):
        M = fd.uniform_matroid(2, 3)
        failed = [o for o in permutations(M.ground) if not fd.is_positively_oriented(M, o)]
        self.assertEqual(failed, [])

    def test_coloop_deletion(self):
        M = fd.direct_sum(fd.uniform_matroid(2, 4), fd.uniform_matroid(1, 1))
        f = fd.minor_hom(M, delete=fd.coloops(M))
        self.assertTrue(f.is_isomorphism())

    def test_low_ranks(self):
        for r in (0, 1):
            with self.subTest(rank=r):
                P = fd.Pasture.from_foundation(fd.uniform_matroid(r, 3))
                self.assertTrue(fd.are_isomorphic(P, fd.f1()))

    def test_loops_from_hyperplanes(self):
        M = fd.Matroid.from_hyperplanes(ground=[0, 1, 2], hyperplanes=[{0}])
        self.assertEqual(M.rank_M, 1)
        self.assertEqual(set(M.loops()), {0})

    def test_fan_vector_length(self):
        D = fd.reduced_dressian(fd.uniform_matroid(2, 5))
        for w in ([], [0]*D.ambient_dim + [900]):
            with self.subTest(vector=w):
                try:
                    result = D.contains(w)
                except ValueError:
                    continue
                self.assertFalse(result)


if __name__ == "__main__":
    unittest.main(verbosity=2)
