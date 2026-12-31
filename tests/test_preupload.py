"""Tests from a second independent review, of the first candidate for the December release.

On that candidate 11 of the 14 tests failed; the errors were corrected before
the release.  Written by GPT; only this header was changed.  The overflow test
needs NumPy and is skipped without it.
Run with:  python3 tests/test_preupload.py
"""
from pathlib import Path
import sys
import unittest

# Also work if placed in the release's tests/ directory.
here = Path(__file__).resolve().parent
if here.name == "tests" and (here.parent / "foundation.py").exists():
    sys.path.insert(0, str(here.parent))

import foundation as fd

try:
    import numpy as np
except ImportError:
    np = None


def ag_cross_ratio(rep):
    """Compute [1,3;4,5]_{0} from the three-row matrix over GF(7)."""
    def column(e):
        j = rep.ground.index(e)
        return tuple(row[j][0] for row in rep.rows)

    def det(i, j):
        a, b, c = column(0)
        d, e, f = column(i)
        g, h, k = column(j)
        return (a * (e*k - f*h) - b * (d*k - f*g) + c * (d*h - e*g)) % 7

    return det(1, 4) * det(3, 5) * pow(det(1, 5) * det(3, 4), -1, 7) % 7


def residue_7(phi, cr):
    """In the package's prime field model, g is the smallest primitive root."""
    return pow(3, phi.apply(cr)[0], 7)


class CrossRatios(unittest.TestCase):
    def test_matched_presentations(self):
        M = fd.ag23_matroid()
        for mode in ("reduced", "full"):
            F = fd.foundation(M, t1_mode=mode).canonical()
            cr = F.cross_ratio(1, 3, 4, 5, J=[0])
            maps = fd.morphisms(F, 7)
            self.assertEqual(len(maps), 2)
            for phi in maps:
                A = fd.representation_from_morphism(F, phi)
                self.assertEqual(ag_cross_ratio(A), residue_7(phi, cr))

    def test_mixed_presentations_convert_or_reject(self):
        M = fd.ag23_matroid()
        F = fd.foundation(M, t1_mode="full").canonical()
        phi = fd.morphisms(F, 7)[0]
        cr = F.cross_ratio(1, 3, 4, 5, J=[0])
        try:
            A = fd.representation_from_morphism(M, phi)
        except ValueError:
            return  # Explicit rejection is a safe alternative to conversion.
        self.assertEqual(ag_cross_ratio(A), residue_7(phi, cr),
                         "A verified column matroid can belong to the wrong rescaling class.")


class Recognition(unittest.TestCase):
    def test_characteristic_two_catalogue_products(self):
        failures = []
        for tag in ("F42a", "F53b", "F63a"):
            P = fd.blz(tag)
            Q = fd.tensor_product(P, fd.f2())
            self.assertTrue(fd.identify(P))
            self.assertFalse(fd.are_isomorphic(P, Q))
            self.assertFalse(fd.are_isomorphic(fd.f2(), Q))
            result = fd.identify(Q)
            if not result.recognized:
                failures.append(tag)
                continue
            self.assertTrue(result.isomorphism.is_isomorphism())
            self.assertTrue(fd.are_isomorphic(result.model, Q))
        self.assertEqual(failures, [], "Compare hexagon types after tensoring with F_2.")

    def test_blog_examples(self):
        result = fd.identify(fd.oxley_R8())
        self.assertEqual(result.factors, ["D", "D"])
        self.assertTrue(result.isomorphism.is_isomorphism())
        self.assertEqual(len(fd.representations(fd.pappus_matroid(), 8)), 18)
        self.assertIsNotNone(fd.nonrepresentability_certificate(fd.vamos_matroid()))


class Matroids(unittest.TestCase):
    def test_restriction_accepts_iterators(self):
        M = fd.uniform_matroid(2, 4)
        keep = [2, 3, 4]
        actual = M.restrict(iter(keep))
        self.assertEqual(actual.ground, tuple(keep))
        self.assertTrue(fd.matroids_are_equal(actual, M.restrict(keep)))

    def test_rank_zero_representation(self):
        for n in (3, 0):
            M = fd.uniform_matroid(0, n)
            self.assertTrue(fd.is_representable(M, 3))
            (rep,) = fd.representations(M, 3)
            self.assertEqual((len(rep.rows), len(rep.ground)), (0, n))
            self.assertTrue(rep.verify())

    def test_complete_circuits_without_rank(self):
        C = [{1, 2}, {1, 3}]
        for ground in ([1, 2, 3], [2, 3, 1]):
            self.assertFalse(fd.is_matroid_circuits(ground, C))
            with self.assertRaises(ValueError):
                fd.Matroid.from_circuits(ground, C)

    def test_partial_circuits_with_explicit_rank(self):
        M = fd.Matroid.from_circuits([1, 2, 3, 4], [{3, 4}], rank=2)
        self.assertEqual(len(M.bases), 5)

    def test_labels_with_equal_strings(self):
        M = fd.Matroid.from_bases([1, "1"], [{1, "1"}])
        (ch,) = fd.orientations(M)
        self.assertEqual(abs(ch.chi(1, "1")), 1)
        self.assertEqual(ch.chi(1, "1"), -ch.chi("1", 1))

    @unittest.skipIf(np is None, "NumPy is optional")
    def test_matrix_over_rationals_uses_unbounded_integers(self):
        a = np.int64(2 ** 32)
        # The determinant over Q is -2**64.
        self.assertEqual(fd.matroid_from_matrix([[1, a], [a, 0]]).rank_M, 2)

    def test_malformed_field_entries(self):
        accepted = []
        for value in ("", "g+", "*"):
            try:
                fd.matroid_from_matrix([[value]], 4)
            except ValueError:
                continue
            accepted.append(value)
        self.assertEqual(accepted, [])


class Verification(unittest.TestCase):
    def test_torsion_generator_cannot_map_to_infinite_order(self):
        P = fd.pasture(name="P", generators=["x", "y"],
                       multiplicative_relations=["x^2=1"])
        # In the candidate's basis (-1, x, y), x goes to x*y.
        self.assertEqual(tuple(P.torsion_moduli), (2, 2))
        try:
            h = fd.PastureMorphism(P, P, ((1, 0, 0), (0, 1, 1)), ((0, 0, 1),))
        except ValueError:
            return
        self.assertEqual((h.is_pasture_morphism(), h.is_isomorphism()), (False, False))

    def test_empty_chirotope_support(self):
        try:
            ch = fd.Chirotope(fd.uniform_matroid(2, 4), {})
        except ValueError:
            return
        self.assertFalse(ch.verify())

    def test_wrong_total_rank(self):
        try:
            A = fd.Representation(fd.uniform_matroid(1, 2), 3,
                                  [[(1,), (0,)], [(0,), (1,)]])
        except ValueError:
            return
        self.assertFalse(A.verify())


if __name__ == "__main__":
    unittest.main()
