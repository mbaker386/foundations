"""Tests from a third independent review, of version 2026.12.31.1.

On that version nine of the 13 tests failed; the errors were corrected in
2026.12.31.2.  Written by GPT; only this header was changed.
Run with:  python3 tests/test_december_revision.py
"""
import sys
import unittest
from itertools import combinations
from pathlib import Path

here = Path(__file__).resolve().parent
if here.name == "tests" and (here.parent / "foundation.py").exists():
    sys.path.insert(0, str(here.parent))
import foundation as fd


def identity(P):
    n = P.ntors + P.free_rank
    images = tuple(tuple(int(i == j) for i in range(n)) for j in range(n))
    return fd.PastureMorphism(P, P, images[:P.ntors], images[P.ntors:])


def U(E):
    return fd.Matroid.from_bases(E, combinations(E, 2), name="U24")


class SavedIntermediate(unittest.TestCase):
    def check_round_trip(self, M, F, q):
        # Precompose with the identity of this particular presentation,
        # before and after serializing it. No choice of catalogue maps.
        P = fd.as_pasture(F)
        saved = fd.from_json(fd.to_json(F)).pasture
        self.assertEqual(P, saved)
        for psi in fd.morphisms(M, q):
            before = psi.compose(identity(P))
            after = psi.compose(identity(saved))
            self.assertEqual(after.torsion_generator_images, before.torsion_generator_images)
            self.assertEqual(after.free_generator_images, before.free_generator_images)

    def test_same_presentation(self):
        M = fd.ag23_matroid()
        self.check_round_trip(M, fd.foundation(M), 7)

    def test_alternate_presentation(self):
        M = fd.ag23_matroid()
        self.check_round_trip(M, fd.foundation(M, t1_mode="full"), 7)

    def test_equal_labelled_matroids(self):
        M = U([1, "1", 2, 3])
        N = U(["1", 1, 2, 3])
        self.assertTrue(fd.matroids_are_equal(M, N))
        self.check_round_trip(M, fd.foundation(N), 7)


def present(relation):
    return fd.presented_pasture(name="P", generators=["x"],
                                multiplicative_relations=[relation])


class Relations(unittest.TestCase):
    def test_known_syntax(self):
        self.assertEqual(present("x^2=1").torsion_moduli, (2, 2))
        self.assertEqual(present("x=x").free_rank, 1)

    def test_nested_division(self):
        # The syntax may be unsupported, in which case reject it explicitly.
        try:
            P = present("x/(1/x)=1")
        except ValueError:
            return
        self.assertEqual((P.free_rank, P.torsion_moduli), (0, (2, 2)))

    def test_incomplete_or_unbalanced(self):
        for word in ("x/=1", "x//x=1", "(x=1", "x)=1", "x^2)=1"):
            with self.subTest(word=word), self.assertRaises(ValueError):
                present(word)

    def test_product_after_quotient(self):
        # With * and / left-associative, the equation becomes 1+x=1.
        try:
            P = fd.pasture(name="P", generators=["x"], additive_relations=["1/x*x+x=1"])
        except ValueError:
            return
        self.assertEqual(fd.num_morphisms(P, 5), 0)

    def test_duplicate_generators(self):
        with self.assertRaises(ValueError):
            fd.pasture(name="P", generators=["x", "x"], additive_relations=["x+x=1"])


class Validation(unittest.TestCase):
    def test_morphism_exponents(self):
        P = fd.pasture(name="P", generators=["x"])
        try:
            phi = fd.PastureMorphism(P, P, ((1, 0),), ((0, 1.5),))
        except (ValueError, TypeError):
            return
        self.assertFalse(phi.is_well_defined())
        self.assertFalse(phi.is_isomorphism())

    def test_repeated_elements(self):
        try:
            C = fd.Chirotope(fd.uniform_matroid(2, 3), {(1, 1, 2): 1, (1, 3): 1, (2, 3): 1})
        except ValueError:
            return
        self.assertFalse(C.verify(), C.chirotope_string())

    def test_target_of_orientation(self):
        M = fd.uniform_matroid(2, 4)
        with self.assertRaises((ValueError, TypeError)):
            fd.chirotope_from_morphism(M, fd.morphisms(M, 7)[-1])


class Examples(unittest.TestCase):
    def test_sign_hexagon(self):
        P = fd.sign()
        self.assertEqual(P.hex_types()["D"], 1)
        h, = P.hexagons
        self.assertEqual((len(h), len({v for pair in h for v in pair})), (3, 2))

    def test_gain_graph(self):
        edges = [(0, 1, 0), (0, 1, 1), (1, 2, 0), (1, 2, 1), (0, 2, 0), (0, 2, 1)]
        edges += [(0,), (2,)]
        self.assertEqual(fd.identify(fd.frame_matroid(3, edges, group=2)).name, "D")
        self.assertEqual(fd.identify(fd.lift_matroid(3, edges, group=2)).name, "F_2")


if __name__ == "__main__":
    unittest.main()
