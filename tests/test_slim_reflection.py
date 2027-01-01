"""Tests for the slim reflection.  Run:  python3 tests/test_slim_reflection.py
"""
import os
import random
import sys
import unittest
from collections import Counter

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import foundation as fd


def key(f):
    return tuple(f.torsion_generator_images), tuple(f.free_generator_images)


class TestSlim(unittest.TestCase):
    def check_projection(self, pi):
        P, Q = pi.source, pi.target
        self.assertTrue(pi.is_pasture_morphism() and pi.is_group_surjective())
        self.assertEqual(pi.apply(P.epsilon), Q.epsilon)
        self.assertEqual({(pi.apply(a), pi.apply(b)) for a, b in P.fundamental_pairs},
                         set(Q.fundamental_pairs))

    def check(self, X):
        r = fd.slim_reflection_trace(X)
        self.check_projection(r.eta)
        self.assertTrue(fd.is_slim(r.target))
        self.assertEqual(fd.is_utc(r.target), r.obstruction_stage is None)
        self.assertEqual(len(r.stages), 1 + len(r.rounds))
        for i, step in enumerate(r.rounds):
            pi = step.projection
            self.check_projection(pi)
            P, Q = pi.source, pi.target
            self.assertIs(P, r.stages[i])
            self.assertIs(Q, r.stages[i + 1])
            self.assertLess(len(Q.fundamental_elements), len(P.fundamental_elements))
            self.assertEqual(len(step.equalities),
                             len(P.fundamental_pairs) - len(P.fundamental_elements))
            for a, b, c in step.equalities:
                self.assertNotEqual(b, c)
                self.assertTrue({b, c} <= set(P.partners(a)))
                self.assertEqual(pi.apply(b), pi.apply(c))
            # Independently compute the exact quotient invariants. Use all
            # partner differences here, rather than the recorded witnesses.
            n = P.ntors + P.free_rank
            rels = [[d if i == j else 0 for j in range(n)]
                    for i, d in enumerate(P.torsion_moduli)]
            rels += [P.div(b, c) for a, b in P.fundamental_pairs
                     for c in P.partners(a) if b < c]
            D = smith_normal_form(sp.Matrix(rels), domain=sp.ZZ)
            diag = [abs(int(d)) for d in D.diagonal() if d]
            self.assertEqual(Q.free_rank, n - len(diag))
            self.assertEqual(Q.torsion_moduli, tuple(d for d in diag if d > 1))
        S, double = fd.slim_reflection(r.target)
        self.assertIs(S, r.target)
        self.assertTrue(double.is_isomorphism())
        self.assertEqual(key(r.factor(r.eta)), key(double))
        return r

    def check_maps(self, r, K):
        actual = fd.morphisms(r.eta.source, K)
        reflected = fd.morphisms(r.target, K)
        self.assertEqual(len(actual), len(reflected))
        self.assertEqual({key(f) for f in actual}, {key(g.compose(r.eta)) for g in reflected})
        self.assertEqual({key(r.factor(f)) for f in actual}, {key(g) for g in reflected})

    def test_identities(self):
        for P in (fd.f1(), fd.f2(), fd.gf(4), fd.dyadic(), fd.krasner()):
            r = self.check(P)
            self.assertIs(r.target, P)
            self.assertEqual(r.rounds, ())
            self.assertEqual(r.obstruction_stage, 0 if P.partners(P.one()) else None)
        self.assertTrue(fd.is_slim(fd.krasner()))
        self.assertFalse(fd.is_utc(fd.krasner()))
        self.assertFalse(fd.is_slim(fd.sign()))
        self.assertEqual(len(fd.sign().hexagons), 1)
        self.assertEqual(self.check(fd.sign()).target.group_size(), 1)

    def test_cube_and_input_conversions(self):
        M = fd.oxley_R8()
        F = fd.foundation(M)
        for P in (M, F, F.canonical(), fd.as_pasture(F)):
            S, eta = fd.slim_reflection(P)
            self.assertIs(eta.target, S)
            self.assertTrue(fd.isomorphisms(S, fd.dyadic()))
            self.assertFalse(fd.is_slim(P))
        r = self.check(fd.as_pasture(F))
        # Independent presentations of the same labelled matroid.
        other = fd.foundation(fd.oxley_R8(), t1_mode="full")
        f = fd.morphisms(other, 5)[0]
        self.assertIsNot(f.source, r.eta.source)
        self.assertEqual(key(r.factor(f).compose(r.eta)), key(fd.morphisms(F, 5)[0]))
        # A non-slim target can lose morphisms.
        W = fd.weak_sign()
        self.assertEqual(len(fd.morphisms(M, W)), 4)
        self.assertEqual(len(fd.morphisms(r.target, W)), 2)
        with self.assertRaises(ValueError):
            r.factor(fd.morphisms(F, W)[0])
        with self.assertRaises(ValueError):
            r.factor(fd.PastureMorphism(r.eta.source, fd.f3(), (), ()))
        with self.assertRaises(ValueError):
            r.factor(fd.slim_reflection(fd.f3())[1])

    def test_no_saturation_or_discarded_units(self):
        P = fd.pasture(name="Keep torsion", generators=list("abcd"),
                       additive_relations=["a+b=1", "a+b*c^2=1"])
        self.assertFalse(P.fe_generates())
        r = self.check(P)
        self.assertEqual(len(r.rounds), 1)
        S, eta = r.target, r.eta
        self.assertEqual((S.torsion_moduli, S.free_rank), ((2, 2), 3))
        c, d = (eta.apply(P.basis_dict()[x]) for x in "cd")
        self.assertEqual(S.order(c), 2)
        self.assertNotEqual(c, S.epsilon)
        self.assertIsNone(S.order(d))
        # Choose c=-1, d=1 in F3, without relying on search for this source.
        f = fd.PastureMorphism(P, fd.f3(), ((1,),), ((1,), (1,), (1,), (0,)))
        self.assertEqual(r.factor(f).compose(eta), f)

    def test_delayed_obstruction(self):
        delayed = fd.pasture(name="Delayed", generators=list("abcd"),
                 additive_relations=["a+b=1", "a+c=1", "b^2+d=1", "c^2+b^2*d=1"])
        for X, rounds, first in [(delayed, 4, 2), (fd.r9a_matroid(), 3, 1),
                                 (fd.r9b_matroid(), 2, 1)]:
            r = self.check(X)
            self.assertEqual((len(r.rounds), r.obstruction_stage), (rounds, first))
            if X is delayed:
                # A UTC obstruction need not force the Krasner pasture.
                self.assertEqual((r.target.free_rank, r.target.torsion_moduli), (1, ()))
            else:
                self.assertTrue(fd.isomorphisms(r.target, fd.krasner()))
        # No UTC obstruction need not imply representability over a field.
        self.assertTrue(fd.is_utc(fd.tensor_product(fd.f3(), fd.blz("FDowling"))))

    def test_blz(self):
        table = dict(fd.blz_pastures())
        self.assertIs(table.pop("FnonGersonides"), table["F32c"])
        self.assertEqual(len(table), 33)
        dist = Counter()
        fields = [fd.gf(q) for q in (2, 3, 4, 5)] + [fd.krasner()]
        for name, P in table.items():
            with self.subTest(name=name):
                r = self.check(P)
                dist[len(r.rounds)] += 1
                for K in fields:
                    self.check_maps(r, K)
        self.assertEqual(dist, {0: 18, 1: 10, 2: 5})
        for name, model in [("F21d", fd.gf(4)), ("F32b", table["FDowling"])]:
            self.assertTrue(fd.isomorphisms(fd.slim_reflection(table[name])[0], model))

    def test_elliptic(self):
        for n, rank, new_rank, old_h, new_h in [(8, 3, 3, 3, 3), (9, 4, 3, 7, 4), (10, 4, 4, 8, 8),
                                                (12, 7, 5, 37, 17), (15, 8, 6, 79, 39)]:
            r = self.check(fd.elliptic_matroid(n))
            P, S = r.eta.source, r.target
            self.assertEqual((P.free_rank, len(P.hexagons)), (rank, old_h))
            self.assertEqual((S.free_rank, len(S.hexagons)), (new_rank, new_h))
            self.assertEqual(S.torsion_moduli, (2,))
            self.assertEqual(len(r.rounds), int(old_h != new_h))
            if n == 9:
                self.assertTrue(fd.isomorphisms(S, fd.blz("FHydra3")))
                self.check_maps(r, fd.gf(5))


def one_at_a_time(P, rng):
    """The reflection computed differently: add one relation b = c at a time, in
    random order, to a presentation in words."""
    while True:
        found = [(b, c) for a in P.fundamental_elements for b in P.partners(a) for c in P.partners(a) if b != c]
        if not found:
            return P
        names = P.generator_names()

        def word(x):
            return "*".join(f"{nm}^{e}" for nm, e in zip(names, x) if e) or "1"
        b, c = map(word, rng.choice(found))
        orders = [f"{nm}^{d} = 1" for nm, d in zip(names, P.torsion_moduli)]
        P = fd.pasture(name=P.name, generators=names,
                       multiplicative_relations=orders + [f"{word(P.epsilon)} = -1", f"{b} = {c}"],
                       additive_relations=[f"{word(x)} + {word(y)} = 1" for x, y in P.representative_pairs])


def random_pasture(rng):
    names = ["a", "b", "c", "d"][:rng.randint(1, 4)]

    def word():
        return rng.choice(["", "-"]) + "*".join(f"{rng.choice(names)}^{rng.choice([-2, -1, 1, 1, 2])}"
                                                for _ in range(rng.randint(1, 2)))
    first = [f"{x} + {word()} = 1" for x in names]               # often several partners of one element
    return fd.pasture(name="random", generators=names, additive_relations=first + [f"{rng.choice(names)} + {word()} = 1"
                                                                                   for _ in range(rng.randint(0, 3))],
                      multiplicative_relations=[f"{word()} = {word()}" for _ in range(rng.randint(0, 1))])


class TestUniversalProperty(unittest.TestCase):
    """Composition with eta is a bijection Hom(S, T) -> Hom(P, T) for every
    slim pasture T."""

    def sources(self):
        rng = random.Random(4)
        out = [fd.as_pasture(M) for M in (fd.oxley_R8(), fd.elliptic_matroid(9), fd.r9a_matroid(), fd.r9b_matroid(),
                                          fd.nonpappus_matroid(), fd.uniform_matroid(2, 5))]
        out += [P for tag, P in fd.blz_pastures().items() if not fd.is_slim(P)]
        while len(out) < 70:
            P = random_pasture(rng)
            if P.fe_generates():
                out.append(P)
        return out

    def test_maps_to_slim_pastures(self):
        targets = [T for tag, T in fd.blz_pastures().items() if fd.is_slim(T)]
        targets += [fd.gf(q) for q in (2, 3, 4, 5, 7)] + [fd.f1_pm(), fd.krasner(), fd.near_regular(), fd.golden()]
        self.assertTrue(all(map(fd.is_slim, targets)))
        changed = total = 0
        for P in self.sources():
            S, eta = fd.slim_reflection(P)
            r = fd.slim_reflection_trace(P)
            changed += S is not P
            for T in targets:
                direct = fd.morphisms(P, T)
                through = [g.compose(eta) for g in fd.morphisms(S, T)]
                self.assertEqual(len(through), len(direct))
                self.assertEqual({key(f) for f in through}, {key(f) for f in direct}, (P.name, T.name))
                for f in direct:
                    self.assertEqual(key(r.factor(f).compose(r.eta)), key(f))
                total += len(direct)
            if r.obstruction_stage is not None:
                self.assertFalse(any(fd.has_morphism(P, q) for q in (2, 3, 4, 5, 7, 8, 9, 11)))
        self.assertGreater(changed, 40)
        self.assertGreater(total, 2000)

    def test_order_does_not_matter(self):
        rng = random.Random(6)
        strict = 0
        for P in self.sources()[:50] + [random_pasture(rng) for _ in range(20)]:
            S, _eta = fd.slim_reflection(P)
            Q = one_at_a_time(P, rng)
            strict += S is not P
            self.assertEqual((S.torsion_moduli, S.free_rank, len(S.fundamental_pairs), S.hex_types()),
                             (Q.torsion_moduli, Q.free_rank, len(Q.fundamental_pairs), Q.hex_types()), P)
            if S.fe_generates():
                self.assertTrue(fd.are_isomorphic(S, Q))
        self.assertGreater(strict, 30)


class TestDetails(unittest.TestCase):
    def test_names(self):
        """A generator that keeps its name is the image of the generator with
        this name."""
        kept = 0
        for P in TestUniversalProperty().sources():
            for step in fd.slim_reflection_trace(P).rounds:
                Q, S = step.projection.source, step.projection.target
                old, new = Q.basis_dict(), S.basis_dict()
                self.assertEqual(len(new), S.ntors + S.free_rank)
                for name in set(old) & set(new):
                    self.assertEqual(step.projection.apply(old[name]), new[name])
                    kept += 1
        self.assertGreater(kept, 30)
        S, eta = fd.slim_reflection(fd.oxley_R8())
        self.assertEqual(str(S), "F_1^\u00b1(x) / < x + x - 1 >")
        x, y = (eta.apply(v) for v in list(eta.source.basis_dict().values())[-2:])
        self.assertEqual(x, y)

    def check_names(self, P):
        """Each name of P stands for the image of the same element in every
        stage, also after saving, and no name is used twice."""
        r = fd.slim_reflection_trace(P)
        P, f = r.eta.source, None
        for step in r.rounds:
            f = step.projection if f is None else step.projection.compose(f)
            S = step.projection.target
            for Q in (S, fd.from_json(fd.to_json(S))):
                self.assertEqual(len(set(Q.generator_names())), Q.ntors + Q.free_rank)
                for name in {*P.generator_images, *P.basis_dict()}:
                    self.assertEqual(Q.element(name), f.apply(P.element(name)), (name, S.name))
                for x in Q.basis_dict().values():
                    self.assertEqual(Q.element(Q.element_to_string(x)), x)
        return r

    def test_names_through_several_rounds(self):
        """The name s is not needed after the first round, and must not be
        used for the new element of order 6 in the second."""
        P = fd.pasture(name="P", generators=list("absc"),
                       additive_relations=["a+b=1", "a+s=1", "b^2+c=1", "s^2+c^4=1"])
        r = self.check_names(P)
        S = r.target
        self.assertEqual(len(r.rounds), 2)
        self.assertEqual(S.element("s"), S.element("b"))
        self.assertIsNone(S.order(S.element("s")))
        self.assertEqual(S.order(S.element("c")), 3)
        self.assertNotIn("s", S.generator_names())

    def test_names_eliminated_before(self):
        """Here u = x^2 is not a generator of P to begin with."""
        P = fd.pasture(name="P", generators=list("axyu"), multiplicative_relations=["u=x^2"],
                       additive_relations=["a+x^2=1", "a+y^3=1"])
        self.assertNotIn("u", P.generator_names())
        S = self.check_names(P).target
        self.assertEqual(S.element("u"), S.element("x^2"))
        self.assertEqual(S.element("u"), S.element("y^3"))
        self.assertNotIn("u", S.generator_names())

    def test_names_of_random_pastures(self):
        rng = random.Random(9)
        for P in TestUniversalProperty().sources()[:45] + [random_pasture(rng) for _ in range(60)]:
            self.check_names(P)

    def test_long_names(self):
        names = [c * 98 for c in "tsrmn"]
        P = fd.pasture(name="P", generators=names + ["a", "b"],
                       additive_relations=["a+b^2=1", "a+b^5=1"], multiplicative_relations=[f"{x} = 1" for x in names])
        S = self.check_names(P).target
        self.assertEqual(S.order(S.element("b")), 3)

    def test_representations(self):
        """Morphisms from the reflection give representations of the matroid."""
        M = fd.elliptic_matroid(9)
        S, eta = fd.slim_reflection(M)
        found = {key(g.compose(eta)) for g in fd.iter_morphisms(S, 5)}
        self.assertEqual(found, {key(f) for f in fd.iter_morphisms(M, 5)})
        self.assertEqual(len(found), 3)
        for g in fd.iter_morphisms(S, 5):
            self.assertTrue(fd.representation_from_morphism(M, g.compose(eta)).verify())

    def test_stronger_than_certificates(self):
        """The characteristic would be 3 and 5."""
        P = fd.tensor_product(fd.f3(), fd.gf(5))
        self.assertFalse(P.partners(P.one()))
        self.assertFalse(any(P.is_fundamental_pair((a, P.mul(a, b))) for a, b in P.fundamental_pairs))
        self.assertEqual(fd.slim_reflection_trace(P).obstruction_stage, 1)
        # A matroid: T8 is representable only in characteristic 3, and N only in other characteristics.
        N = fd.matroid_from_matrix([[1, 1, 1, 1, 1, 1, 0, 0, 0], [0, 1, 2, 0, 1, 2, 1, 0, 1], [0, 0, 0, 1, 1, 1, 0, 1, 1]])
        self.assertFalse(fd.is_representable(N, 3) or fd.is_representable(N, 9) or fd.is_representable(N, 27))
        M = fd.direct_sum(fd.t8_matroid(), N)
        self.assertIsNone(fd.nonrepresentability_certificate(M))
        self.assertEqual(fd.slim_reflection_trace(M).obstruction_stage, 1)

    def test_orientations_can_get_lost(self):
        """L8: of the 52 reorientation classes, 16 factor through the
        reflection, namely whole orbits of sizes 4 and 12."""
        M = fd.oxley_L8()
        S, eta = fd.slim_reflection(M)
        seen = {key(g.compose(eta)) for g in fd.iter_morphisms(S, fd.sign())}
        self.assertEqual(len(seen), 16)
        A = fd.foundation_action(M)
        self.assertEqual(A.pasture, eta.source)
        sizes = []
        for orbit in A.orbits(fd.sign()):
            members = {key(f) for f in orbit}
            self.assertIn(len(members & seen), (0, len(members)))
            sizes.append((orbit.size, bool(members & seen)))
        self.assertEqual(sorted(sizes), [(4, True), (12, False), (12, True), (24, False)])

    def test_text(self):
        r = fd.slim_reflection_trace(fd.r9a_matroid())
        self.assertIn("after 3 rounds", str(r))
        self.assertIn("no morphisms", str(r))
        self.assertEqual(r.describe().count("Round "), 3)
        self.assertIn("is slim", str(fd.slim_reflection_trace(fd.dyadic())))

    def test_foundation_is_not_changed(self):
        F = fd.foundation(fd.oxley_R8())
        before = str(F), fd.to_json(F)
        S, _eta = fd.slim_reflection(F)
        self.assertEqual((str(F), fd.to_json(F)), before)
        self.assertIsNone(S._cross_ratio_labels())
        with self.assertRaises(ValueError):                        # S is not the foundation of the matroid
            fd.representation_from_morphism(fd.oxley_R8(), fd.morphisms(S, 5)[0])


if __name__ == "__main__":
    unittest.main()
