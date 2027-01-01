"""Checks from independent reviews of versions 2026.12.31.6 and .7, which were never published.
Run next to foundation.py or from tests/."""
from fractions import Fraction
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

here = Path(__file__).resolve().parent
for root in (here, here.parent, Path.cwd()):
    if (root / "foundation.py").is_file():
        sys.path.insert(0, str(root))
        break
import foundation as fd


class Labels(unittest.TestCase):
    def test_original_label_is_not_shadowed(self):
        row = ("a", "b", "t1", "d", "e", "f")
        P = fd.pasture(name="P", generators=row, hexagons=[row])
        self.assertEqual(P.element("t1"), P.inv(P.element("b")))
        self.assertTrue(P.is_hexagon(row))
        for name, image in P.generator_images.items():
            self.assertEqual(P.element(name), image)

    def test_printed_names_are_unambiguous(self):
        P = fd.pasture(name="P", generators=["t1", "b"], hexagons=[("t1", "b")],
                       multiplicative_relations=["b^3=1"])
        self.assertEqual(len(set(P.generator_names())), P.ntors + P.free_rank)
        for image in P.basis_dict().values():
            self.assertEqual(P.element(P.element_to_string(image)), image)

    def test_generated_free_name(self):
        P = fd.pasture(name="P", generators=["z1", "b"], multiplicative_relations=["z1^3=b^2"])
        self.assertEqual(P.element("z1"), P.generator_images["z1"])
        self.assertEqual(P.element("z1^3"), P.element("b^2"))

    def test_conflicting_explicit_names(self):
        for names in (["x", "x"], ["b", "a"], ["a", "epsilon"]):
            with self.subTest(names=names), self.assertRaises(ValueError):
                fd.pasture(name="P", generators=["a", "b"], free_basis_names=names)

    def test_json_preserves_six_labels(self):
        row = tuple("abcdef")
        P = fd.pasture(name="P", generators=row, hexagons=[row])
        Q = fd.from_json(fd.to_json(P))
        self.assertEqual(Q.generator_images, P.generator_images)
        self.assertTrue(Q.is_hexagon(row))

    def test_older_json_without_names(self):
        d = fd.pasture_to_dict(fd.near_regular())
        d.pop("generator_images", None)
        Q = fd.pasture_from_dict(d)
        self.assertEqual(Q.generator_images, Q.basis_dict())
        self.assertTrue(Q.is_hexagon(Q.hexagon_cycle(0)))

    def test_no_fractional_exponents(self):
        P = fd.sign()
        bad = list(P.hexagon_cycle(0))
        bad[0] = (Fraction(1, 2),)
        with self.assertRaises((TypeError, ValueError)):
            P.is_hexagon(bad)
        for f in (P.normalize, P.order, P.partners, P.element_to_string, lambda x: P.is_fundamental_pair((x, (0,)))):
            with self.assertRaises(TypeError):
                f((0.5,))

    def test_overlap_with_room_for_one(self):
        display = fd.weak_sign().show_hexagons(max_hexagons=1, overlap=True)
        self.assertEqual(str(display).count("<svg"), 1)
        self.assertIn("(+1 more)", str(display))


    def test_other_rounding(self):
        P = fd.near_regular()
        x = P.element("x")
        for bad in (0.5, 2.0, Fraction(1, 2)):
            with self.assertRaises(TypeError):
                P.pow(x, bad)
            with self.assertRaises(TypeError):
                P.scal(bad, x)
        with self.assertRaises(TypeError):
            fd.Pasture(name="P", torsion_moduli=(2.5,), epsilon=(1,))
        with self.assertRaises(TypeError):                   # with a trivial factor, which is removed
            fd.Pasture(name="P", torsion_moduli=(1, 2), free_basis_names=("x",), epsilon=(0, 1, 0),
                       representative_pairs=(((0, 0, 0.5), (0, 0, 1)),))

    def test_names_as_lists(self):
        P = fd.Pasture(name="P", torsion_moduli=[2, 3], torsion_basis_names=["p", "q"], free_basis_names=["x"],
                       epsilon=[1, 0, 0], representative_pairs=[((0, 1, 0), (0, 0, 1)), ((0, 1, 0), (0, 2, 1))])
        self.assertEqual(P.generator_names(), ("p", "q", "x"))
        S, eta = fd.slim_reflection(P)
        self.assertEqual(eta.apply(P.element("q")), S.one())


class Extensions(unittest.TestCase):
    def test_bad_map_of_foundations(self):
        i = fd.minor_hom(fd.uniform_matroid(2, 4), delete={4})
        broken = fd.PastureMorphism(i.source, i.target, (), ())
        phi = next(fd.iter_morphisms(i.source, 5))
        self.assertFalse(broken.is_pasture_morphism())
        with self.assertRaises(ValueError):
            fd.extension_profile(broken, 5)
        with self.assertRaises(ValueError):
            list(fd.iter_extensions(broken, phi))
        self.assertEqual(fd.extension_profile(i, 5).count(phi), 3)

    def test_bad_minor_representation(self):
        i = fd.minor_hom(fd.uniform_matroid(2, 4))
        profile = fd.extension_profile(i, 5)
        phi = next(fd.iter_morphisms(i.source, 5))
        self.assertEqual(profile.count(phi), 1)
        phi.free_generator_images += ((2,),)
        self.assertFalse(phi.is_pasture_morphism())
        with self.assertRaises(ValueError):
            profile.count(phi)
        with self.assertRaises(ValueError):
            list(fd.iter_extensions(i, phi))


class CountingAndActions(unittest.TestCase):
    def test_finite_field_count_without_tensor_search(self):
        # Check the expensive branch directly instead of relying on a time limit.
        P = fd.gf(101)
        with patch.object(fd, "_tensor_blocks", side_effect=AssertionError("unneeded tensor search")):
            self.assertEqual(fd.num_morphisms(P, P), 1)
            self.assertEqual(fd.num_morphisms(P, 2), 0)

    def test_exact_vectors(self):
        A = fd.foundation_action(fd.uniform_matroid(2, 4))
        g = {1: 2, 2: 1, 3: 3, 4: 4}
        ray = (-1, -1)
        self.assertEqual(A.act(g, ray), (1, 0))
        self.assertEqual(A.act(g, (Fraction(-1, 3),) * 2), (Fraction(1, 3), 0))
        try:
            import numpy as np
        except ImportError:
            self.skipTest("NumPy is optional")
        self.assertEqual(A.act(g, np.array([-128, -128], dtype="int8")), (128, 0))
        self.assertEqual(A.act(g, np.array([1, 0], dtype="uint8")), ray)


if __name__ == "__main__":
    print("Checking", fd.__version__, fd.__file__, flush=True)
    unittest.main(verbosity=2)
