"""Tests for the labels and pictures of hexagons, pastures presented by
hexagons, and overlaps.  Run:  python3 tests/test_hexagons.py
"""
import itertools
import math
import os
import re
import sys
import unittest
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import foundation as fd

SVG = "{http://www.w3.org/2000/svg}"
RED, BLUE = "#c0392b", "#2980b9"


def pictures(display):
    """The SVG pictures in an HTML display."""
    return [ET.fromstring(t) for t in re.findall(r"<svg.*?</svg>", str(display), re.S)]


def texts(svg, mono=None):
    return [(t.text, float(t.get("x")), float(t.get("y"))) for t in svg.iter(SVG + "text")
            if mono is None or (t.get("font-family") == "monospace") == mono]


def drawn_graph(svg):
    """The vertices of a picture of hexagons with their labels, and the edges
    by color, read off from coordinates."""
    dots = [(float(c.get("cx")), float(c.get("cy"))) for c in svg.iter(SVG + "circle")]
    labels = {}
    for text, x, y in texts(svg, mono=True):
        # a label is next to its vertex; its anchor point is on the side of the vertex
        labels[min(dots, key=lambda p: math.hypot(p[0] - x, p[1] - y))] = text
    edges = {RED: set(), BLUE: set()}
    for line in svg.iter(SVG + "line"):
        if line.get("stroke-opacity"):
            continue                                                  # the highlight
        ends = [(float(line.get(a)), float(line.get(b))) for a, b in (("x1", "y1"), ("x2", "y2"))]
        p, q = [min(dots, key=lambda d: math.dist(d, e)) for e in ends]
        assert math.dist(p, ends[0]) + math.dist(q, ends[1]) < .5
        edges[line.get("stroke")].add(frozenset((p, q)))
    return dots, labels, edges


def glued():
    return fd.pasture(name="Glued", generators=list("abcdefghij"), hexagons=[tuple("abcdef"), tuple("aghijf")])


class Labels(unittest.TestCase):
    def test_cycles(self):
        pastures = list(fd.blz_pastures().values()) + [fd.sign(), fd.weak_sign(), fd.krasner(), fd.gf(4), fd.gf(7), fd.gf(9)]
        pastures += [fd.as_pasture(M) for M in (fd.vamos_matroid(), fd.r9a_matroid(), fd.oxley_R8(), fd.uniform_matroid(2, 5))]
        for P in pastures:
            for i, pairs in enumerate(P.hexagons):
                c = P.hexagon_cycle(i)
                self.assertTrue(P.is_hexagon(c))
                sums = [(c[k], c[k + 1]) for k in (0, 2, 4)]
                self.assertEqual(set(sums) | {(b, a) for a, b in sums}, set(pairs))
                for k in (1, 3, 5):
                    self.assertEqual(P.mul(c[k], c[(k + 1) % 6]), P.one())
                for k in (0, 1):
                    self.assertEqual(P.mul(P.mul(c[k], c[k + 2]), c[k + 4]), P.epsilon)

    def test_sign(self):
        """All labels were 1 until version 2026.12.31.5."""
        S = fd.sign()
        self.assertEqual([S.element_to_string(x) for x in S.hexagon_cycle(0)], ["1", "1", "1", "-1", "-1", "1"])
        self.assertEqual(Counter(t for t, _x, _y in texts(pictures(S.hexagon_svg(0))[0], mono=True)), {"1": 4, "-1": 2})

    def test_pictures(self):
        """In every picture, red edges join elements with sum 1 and blue edges
        join inverse elements, according to the printed labels."""
        for P in list(fd.blz_pastures().values()) + [fd.sign(), fd.as_pasture(fd.r9b_matroid())]:
            shown = pictures(P.show_hexagons(max_hexagons=20))
            self.assertEqual(len(shown), min(20, len(P.hexagons)))
            if len(P.hexagons) <= 6:                            # the small cards in notebooks
                self.assertEqual([ET.tostring(s) for s in pictures(P._repr_html_())], [ET.tostring(s) for s in shown])
            for i, svg in enumerate(shown):
                dots, labels, edges = drawn_graph(svg)
                self.assertEqual((len(dots), len(labels), len(edges[RED]), len(edges[BLUE])), (6, 6, 3, 3))
                value = {p: P.element(t) for p, t in labels.items()}
                pairs = set()
                for p, q in map(tuple, edges[RED]):
                    self.assertTrue(P.is_fundamental_pair((value[p], value[q])))
                    pairs |= {(value[p], value[q]), (value[q], value[p])}
                self.assertEqual(pairs, set(P.hexagons[i]))
                for p, q in map(tuple, edges[BLUE]):
                    self.assertEqual(P.mul(value[p], value[q]), P.one())

    def test_escaping(self):
        P = fd.Pasture(name="<b>", torsion_moduli=(2,), free_basis_names=("x<y", "z&"), epsilon=(1, 0, 0),
                       representative_pairs=(((0, 1, 0), (0, 0, 1)), ((0, 1, 0), (0, 0, 2))))
        for display in (P.show_hexagons(), P.show_hexagons(overlap=True), P.hexagon_incidence_graph()):
            for svg in pictures(display):
                self.assertTrue(any("x<y" in (t or "") for t, _x, _y in texts(svg)))


class Input(unittest.TestCase):
    def test_pairs(self):
        G = fd.pasture(name="Golden", generators=["x"], hexagons=[("x", "x^2")])
        self.assertTrue(fd.are_isomorphic(G, fd.golden()))
        old = fd.pasture(name="Golden", generators=["x"], additive_relations=["x + x^2 = 1"])
        self.assertEqual((G.torsion_moduli, G.epsilon, set(G.fundamental_pairs)),
                         (old.torsion_moduli, old.epsilon, set(old.fundamental_pairs)))
        P = fd.pasture(name="P", generators=["x", "y"], additive_relations=["x + y = 1"],
                       hexagons=[("-x*y^-1", "(x/y)^2"), ("-x*y^-1", "(x/y)^2"), ("1", "-1"), ("y", "x")])
        self.assertEqual(len(P.hexagons), 3)
        self.assertTrue(P.is_fundamental_pair((P.element("-x/y"), P.element("x^2*y^-2"))))

    def test_six_labels(self):
        row = tuple("abcdef")
        U = fd.pasture(name="U", generators=row, hexagons=[row])
        self.assertTrue(fd.are_isomorphic(U, fd.near_regular()))
        G = fd.pasture(name="G", generators=row, hexagons=[row], multiplicative_relations=["b = a^2"])
        self.assertTrue(fd.are_isomorphic(G, fd.golden()))
        self.assertEqual(str(U), "F_1^\u00b1(a, b) / < a + b - 1 >")
        self.assertEqual(str(G), "F_1^\u00b1(a) / < a + a^2 - 1 >")
        for P in (U, G):
            self.assertEqual(len(P.hexagons), 1)
            self.assertTrue(P.is_hexagon(row))
            images = P.generator_images
            self.assertEqual(set(images), set(row))
            self.assertEqual({P.hexagon_cycle(0)[k] for k in range(6)}, {images[x] for x in row})
        # all six readings define the same pasture, but not the ones that start at a product edge
        for start, step in itertools.product(range(6), (1, -1)):
            reading = tuple(row[(start + step * k) % 6] for k in range(6))
            allowed = (start % 2 == 0) == (step == 1)
            self.assertEqual(U.is_hexagon(reading), allowed, reading)
            if allowed:
                again = fd.pasture(name="U", generators=row, hexagons=[row, reading])
                self.assertEqual((again.free_rank, len(again.hexagons)), (2, 1))

    def test_against_relations(self):
        """relation_strings is the same presentation in the older syntax."""
        rows = {"glued": (list("abcdefghij"), [tuple("abcdef"), tuple("aghijf")], []),
                "words": (["x", "y"], [("x", "y", "y^-1", "-x/y", "-y*x^-1", "x^-1")], []),
                "quotient": (list("abcdef"), [tuple("abcdef")], ["a*b = -1"]),
                "torsion": (["x", "y"], [("x", "x^2*y")], ["y^3 = 1"])}
        for name, (gens, hexagons, more) in rows.items():
            P = fd.pasture(name=name, generators=gens, hexagons=hexagons, multiplicative_relations=more)
            Q = fd.pasture(name=name, generators=gens,
                           additive_relations=[r for r in P.relation_strings if " + " in r],
                           multiplicative_relations=[r for r in P.relation_strings if " + " not in r])
            self.assertTrue(fd.are_isomorphic(P, Q), name)
            for row in hexagons:
                if len(row) == 6:
                    self.assertTrue(P.is_hexagon(row))
                    self.assertTrue(Q.is_hexagon(row))

    def test_glued(self):
        P = glued()
        self.assertEqual((P.free_rank, len(P.hexagons), len(P.fundamental_elements)), (3, 2, 10))
        self.assertEqual(str(P), "F_1^\u00b1(a, b, g) / < a + b - 1, a + g - 1 >")
        universal = fd.pasture(name="", generators=["a", "b", "g"], additive_relations=["a + b = 1", "a + g = 1"])
        self.assertTrue(fd.are_isomorphic(P, universal))
        x = P.generator_images
        self.assertNotEqual(x["b"], x["g"])                            # two partners of a
        self.assertEqual(set(P.partners(x["a"])), {x["b"], x["g"]})
        self.assertFalse(P.is_hexagon(tuple("abhijf")))

    def test_errors(self):
        good = ("x", "x")
        for bad, text in [("ab", "expected a tuple"), (("x",), "expected a tuple"), (("x",) * 5, "expected a tuple"),
                          (("x", "0"), "got '0'"), (("x", 2), "got 2"), (("x", "z"), "unknown generator 'z'"),
                          (("x", "x+1"), r"unexpected '\+'"), (("x", "2*x"), "coefficient 2"), (("x", ""), "missing"), (3, "expected")]:
            with self.assertRaisesRegex(ValueError, r"hexagons\[1\]: .*" + text):
                fd.pasture(name="B", generators=["x"], hexagons=[good, bad])
        with self.assertRaises(ValueError):
            fd.near_regular().is_hexagon("abcde")

    def test_element(self):
        F = fd.as_pasture(fd.uniform_matroid(2, 5))
        for x in F.fundamental_elements:
            self.assertEqual(F.element(F.element_to_string(x).replace(" ", "")), x)
        self.assertEqual(F.generator_images, F.basis_dict())


class Overlaps(unittest.TestCase):
    def check(self, P):
        """Against the definition."""
        occurs = defaultdict(set)
        for i, h in enumerate(P.hexagons):
            for pair in h:
                for x in pair:
                    occurs[frozenset((x, P.inv(x)))].add(i)
        expected = {k: v for k, v in occurs.items() if len(v) > 1}
        overlaps = P.hexagon_overlaps()
        self.assertEqual({frozenset((o["element"], o["inverse"])): set(o["hexagons"]) for o in overlaps}, expected)
        self.assertEqual(len(overlaps), len(expected))
        for o in overlaps:
            u, v = o["element"], o["inverse"]
            self.assertEqual(P.mul(u, v), P.one())
            self.assertEqual(tuple(o["positions"]), o["hexagons"])
            for i, where in o["positions"].items():
                c = P.hexagon_cycle(i)
                self.assertTrue(where)
                self.assertTrue(all({c[j], c[k]} == {u, v} and j % 2 and k == (j + 1) % 6 for j, k in where))
                self.assertEqual(len(where), sum({c[j], c[(j + 1) % 6]} == {u, v} for j in (1, 3, 5)))
        return overlaps

    def test_incidences(self):
        for P in fd.blz_pastures().values():
            self.check(P)
        for M in (fd.r9a_matroid(), fd.r9b_matroid(), fd.nonpappus_matroid(), fd.uniform_matroid(3, 6)):
            self.check(fd.as_pasture(M))
        self.assertEqual(self.check(fd.sign()), [])                    # repeated labels, but only one hexagon
        W = fd.weak_sign()
        self.assertEqual([(o["element"], o["hexagons"]) for o in self.check(W)], [(W.epsilon, (0, 1))])
        R = fd.as_pasture(fd.oxley_R8())
        self.assertEqual([(o["element"], o["hexagons"]) for o in self.check(R)], [(R.epsilon, (0, 1))])
        V = fd.as_pasture(fd.vamos_matroid())
        self.assertEqual([(o["element"], len(o["hexagons"])) for o in self.check(V)], [(V.one(), 20)])

    def check_pair(self, P, svg, i, j):
        dots, labels, edges = drawn_graph(svg)
        self.assertEqual((len(dots), len(labels), len(edges[RED]), len(edges[BLUE])), (10, 10, 6, 5))
        value = {p: P.element(t) for p, t in labels.items()}
        common = [e for e in edges[BLUE] if all(sum(p in f for f in edges[RED]) == 2 for p in e)]
        self.assertEqual(len(common), 1)
        self.assertTrue(all(P.is_fundamental_pair(tuple(value[p] for p in e)) for e in map(tuple, edges[RED])))
        for p, q in map(tuple, edges[BLUE]):
            self.assertEqual(P.mul(value[p], value[q]), P.one())
        middle = next(iter(common[0]))[0]
        for side, h in ((-1, i), (1, j)):
            pairs = set()
            for p, q in map(tuple, edges[RED]):
                if side * ((p[0] + q[0]) / 2 - middle) > 0:
                    pairs |= {(value[p], value[q]), (value[q], value[p])}
            self.assertEqual(pairs, set(P.hexagons[h]))

    def test_common_edge(self):
        for P in (glued(), fd.weak_sign(), fd.as_pasture(fd.oxley_R8()), fd.blz("F21d"), fd.blz("F21g")):
            shown = P.show_hexagons(overlap=True)
            svg, = pictures(shown)
            self.assertEqual(ET.tostring(svg), ET.tostring(ET.fromstring(shown.svg)))
            self.check_pair(P, svg, 0, 1)
        P = fd.as_pasture(fd.r9b_matroid())
        for o in P.hexagon_overlaps():
            for i, j in itertools.permutations(o["hexagons"], 2):
                self.check_pair(P, pictures(P.show_hexagon_pair(i, j))[0], i, j)

    def test_two_relations(self):
        """The two sum edges at a in the certificate for R9B."""
        P = fd.as_pasture(fd.r9b_matroid())
        where = {pair: i for i, h in enumerate(P.hexagons) for pair in h}
        found = [(a, b) for a, b in P.fundamental_pairs if (a, P.mul(a, b)) in where]
        self.assertTrue(found)
        for a, b in found:
            ab = P.mul(a, b)
            i, j = where[a, b], where[a, ab]
            svg, = pictures(P.show_hexagon_pair(i, j, bold=[(a, b), (a, ab)]))
            self.check_pair(P, svg, i, j)
            strong = [e for e in svg.iter(SVG + "line") if e.get("stroke-width") == "3.2"]
            self.assertGreaterEqual(len(strong), 2)

    def test_incidence_diagram(self):
        for P, hexagons, shared in [(fd.as_pasture(fd.r9b_matroid()), 15, 12), (fd.blz("F42a"), 3, 1), (fd.blz("F63b"), 4, 2),
                                    (fd.as_pasture(fd.vamos_matroid()), 20, 1)]:
            overlaps = P.hexagon_overlaps()
            svg, = pictures(P.hexagon_incidence_graph())
            self.assertEqual(sum(1 for _ in svg.iter(SVG + "circle")), hexagons)
            self.assertEqual(sum(1 for _ in svg.iter(SVG + "rect")), shared)
            self.assertEqual(sum(1 for _ in svg.iter(SVG + "line")), sum(len(o["hexagons"]) for o in overlaps))
        few = P.hexagon_incidence_graph(max_hexagons=8)
        self.assertIn("and 12 more hexagons", str(few))
        self.assertIn("Not shown: 12 of the 20", str(few))
        self.assertIn("(16 more)", str(few))                             # 56 hexagons without overlaps, 40 of them listed
        self.assertEqual(str(few), str(fd.as_pasture(fd.vamos_matroid()).hexagon_incidence_graph(max_hexagons=8)))
        none = fd.foundation(fd.uniform_matroid(2, 5)).hexagon_incidence_graph()
        self.assertIn("no element occurs", repr(none))

    def test_grid_with_overlaps(self):
        P = fd.as_pasture(fd.r9a_matroid())                              # groups of size 1, 1, 2, 2 and 4
        self.assertEqual(len(pictures(P.show_hexagons(overlap=True))), 2 + 2 + 1 + 4)
        few = P.show_hexagons(overlap=True, max_hexagons=5)
        self.assertTrue("(+5 more)" in few and "and 3 more hexagons" in few)
        for F in (fd.foundation(fd.r9a_matroid()), fd.canonical_foundation(fd.r9a_matroid())):
            self.assertEqual(str(F.show_hexagons()), str(fd.as_pasture(F).show_hexagons()))
            self.assertEqual(F.hexagon_overlaps(), fd.as_pasture(F).hexagon_overlaps())
            self.assertIn("<svg", F.show_hexagons(4, overlap=True))
            self.assertIn("<svg", F.hexagon_incidence_graph())
        for i, j in ((0, 0), (0, 1), (0, 99), (-1, 0)):
            with self.assertRaises(ValueError):
                P.show_hexagon_pair(i, j)

    def test_labels_do_not_collide(self):
        """Labels in one picture do not overlap each other (11px monospace)."""
        for P in (glued(), fd.as_pasture(fd.r9a_matroid()), fd.as_pasture(fd.r9b_matroid()), fd.blz("F63b")):
            shown = pictures(P.show_hexagons(max_hexagons=30, overlap=True))
            shown += [pictures(P.show_hexagon_pair(*o["hexagons"][:2]))[0] for o in P.hexagon_overlaps()]
            for svg in shown:
                boxes = []
                for t in svg.iter(SVG + "text"):
                    w = 6.7 * len(t.text)
                    x, y = float(t.get("x")), float(t.get("y"))
                    x -= {"start": 0, "middle": w / 2, "end": w}[t.get("text-anchor")]
                    if t.get("font-family") == "monospace":
                        boxes.append((x, x + w, y - 8, y + 2, t.text))
                for a, b in itertools.combinations(boxes, 2):
                    self.assertFalse(a[0] < b[1] and b[0] < a[1] and a[2] < b[3] and b[2] < a[3], (P.name, a, b))


if __name__ == "__main__":
    unittest.main()
