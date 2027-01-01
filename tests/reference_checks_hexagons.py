"""Reference checks for drawing and presenting labeled pasture hexagons.

Run beside foundation.py with Python 3.10+ and the package's dependencies.
    python hexagon_reference_checks.py
    python hexagon_reference_checks.py --check-renderer
The first command checks the mathematics and reports current display errors.
The second also requires the package's _hexagon_cycle to pass. It should
fail before the fix on v2026.12.31.3. No new public methods are required.
"""
from collections import defaultdict
from pathlib import Path
import sys
import unittest

here = Path(__file__).resolve().parent
if here.name == "tests" and (here.parent / "foundation.py").is_file():
    sys.path.insert(0, str(here.parent))

import foundation as fd


def cycle(P, pair):
    """Six positions, beginning with the given ordered additive pair."""
    a, b = pair
    return (a, b, P.inv(b), P.mul(P.epsilon, P.div(a, b)),
            P.mul(P.epsilon, P.div(b, a)), P.inv(a))


def readings(c):
    """All starting points and directions in which the first edge is additive."""
    result = set()
    for start in range(6):
        step = 1 if start % 2 == 0 else -1
        result.add(tuple(c[(start + j * step) % 6] for j in range(6)))
    return result


def incidence(P):
    """Index each inverse class by the distinct hexagons containing it."""
    links = defaultdict(set)
    for i, h in enumerate(P.hexagons):
        for x in cycle(P, h[0]):
            links[frozenset((x, P.inv(x)))].add(i)
    return {edge: ids for edge, ids in links.items() if len(ids) > 1}


def diagram(generators, rows, extra=()):
    """Translate the literal example labels below to old-style relations.

    This is an oracle for these fixtures, not a parser for user input.
    """
    sums, products = [], list(extra)
    for a, b, c, d, e, f in rows:
        sums.append(f"{a}+{b}=1")
        products.extend([f"{b}*{c}=1", f"{d}*{e}=1", f"{f}*{a}=1",
                         f"{a}*{c}*{e}=-1"])
    return fd.pasture(name="Diagram", generators=list(generators),
                      additive_relations=sums, multiplicative_relations=products)


class Hexagons(unittest.TestCase):
    def test_blz(self):
        wrong = []
        count = ordered = 0
        table = fd.blz_pastures()
        for tag, P in table.items():
            for i, h in enumerate(P.hexagons):
                count += 1
                ordered += len(h)
                with self.subTest(tag=tag, number=i+1):
                    c = cycle(P, h[0])
                    self.assertEqual({cycle(P, pair) for pair in h}, readings(c))
                    self.assertEqual({w[:2] for w in readings(c)}, set(h))
                    for j in (1, 3, 5):
                        self.assertEqual(P.mul(c[j], c[(j+1) % 6]), P.one())
                    for x, y, z in (c[::2], c[1::2]):
                        self.assertEqual(P.mul(P.mul(x, y), z), P.epsilon)
                    if tuple(fd._hexagon_cycle(P, i)) not in readings(c):
                        wrong.append((tag, i+1))
        print(f"{len(table)} BLZ keys (including alias), {count} hexagons, {ordered} ordered pairs.")
        print(f"Incorrect display cycles ({len(wrong)}, one-based numbers): {wrong}")
        if self.check_renderer:
            self.assertEqual(wrong, [])

    def test_sign_and_weak_sign(self):
        P = fd.sign()
        u, m = P.one(), P.epsilon
        self.assertEqual(cycle(P, (u, u)), (u, u, u, m, m, u))
        self.assertEqual(incidence(P), {})
        W = fd.weak_sign()
        self.assertEqual(incidence(W), {frozenset([W.epsilon]): {0, 1}})

    def test_same_picture_different_multiplicative_relations(self):
        row = tuple("abcdef")
        U = diagram("abcdef", [row])
        G = diagram("abcdef", [row], extra=["b=a^2"])
        pair = fd.pasture(name="By pair", generators=["a"], additive_relations=["a+a^2=1"])
        self.assertEqual((U.free_rank, G.free_rank), (2, 1))
        self.assertTrue(fd.are_isomorphic(U, fd.near_regular()))
        self.assertTrue(fd.are_isomorphic(G, pair))
        self.assertTrue(fd.are_isomorphic(G, fd.golden()))
        self.assertFalse(fd.are_isomorphic(U, G))
        self.assertEqual(len(readings(row)), 6)
        self.assertNotIn(row[1:]+row[:1], readings(row))
        self.assertEqual(len(diagram("abcdef", sorted(readings(row))).hexagons), 1)

    def test_glued_edge(self):
        P = diagram("abcdefghij", ["abcdef", "aghijf"])
        pairs = fd.pasture(name="Two pairs", generators=["a", "b", "g"],
                           additive_relations=["a+b=1", "a+g=1"])
        self.assertTrue(fd.are_isomorphic(P, pairs))
        self.assertEqual(P.free_rank, 3)
        self.assertEqual(len(P.fundamental_elements), 10)
        self.assertEqual(len(incidence(P)), 1)
        edge, ids = next(iter(incidence(P).items()))
        self.assertEqual(len(edge), 2)
        self.assertEqual(ids, {0, 1})

    def test_foundations(self):
        R = fd.as_pasture(fd.oxley_R8())
        self.assertEqual(incidence(R), {frozenset([R.epsilon]): {0, 1}})
        V = fd.as_pasture(fd.vamos_matroid())
        self.assertEqual(len(incidence(V)[frozenset([V.one()])]), 20)
        P = fd.as_pasture(fd.r9b_matroid())
        where = {pair: i for i, h in enumerate(P.hexagons) for pair in h}
        shared = incidence(P)
        self.assertTrue(any((a, P.mul(a, b)) in where
                            and where[a, b] != where[a, P.mul(a, b)]
                            and frozenset([a, P.inv(a)]) in shared
                            for a, b in P.fundamental_pairs))

    check_renderer = False


if __name__ == "__main__":
    if "--check-renderer" in sys.argv:
        Hexagons.check_renderer = True
        sys.argv.remove("--check-renderer")
    unittest.main(verbosity=2)
