"""Small reference computations for the next mbaker386/foundations release.

Run with Python 3.10+ beside foundation.py, or put this file in tests/.
Works on v2026.12.31.3. Uses the existing API and no forthcoming method.
No files, network, benchmarks or very large searches. The permutation
search is deliberately limited to the small test cases below.
"""
from collections import Counter
from itertools import permutations
from pathlib import Path
import sys
import unittest

here = Path(__file__).resolve().parent
if here.name == "tests" and (here.parent / "foundation.py").is_file():
    sys.path.insert(0, str(here.parent))

import foundation as fd


def small_group(M):
    """Reference only. Enumerate permutations on at most nine labels."""
    E = tuple(M.ground)
    if len(E) > 9:
        raise ValueError("Use supplied generators for larger examples.")
    bases = set(M.bases)
    nonbases = set(fd.nonbases(M))
    family = min((bases, nonbases), key=len)
    for image in permutations(E):
        g = dict(zip(E, image))
        if all(frozenset(map(g.get, b)) in family for b in family):
            yield g


def translated_words(F, g):
    """Two ordered cross-ratios per hexagon, pulled back along g inverse."""
    inv = {y: x for x, y in g.items()}
    words = []
    for j in range(F.num_hexagons()):
        H = F.hexagon_provenance(j)[0]["hyperplane_sets"]
        a,b,c,d = [frozenset(inv[x] for x in h) for h in H]
        words.extend((F.cross_ratio(a,b,c,d), F.cross_ratio(a,c,b,d)))
    return tuple(words)


def orbit_sizes(items, base, actions, signature):
    """Partition by the action of a complete small group."""
    table = {signature(x, base): x for x in items}
    assert len(items) == len(table)
    left = set(table)
    sizes = []
    while left:
        x = table[next(iter(left))]
        orbit = {signature(x, words) for words in actions}
        assert orbit and orbit <= left
        sizes.append(len(orbit))
        left -= orbit
    return sorted(sizes)


def action_check(M, targets, group=None, check_rays=False, full_order=True):
    F = fd.canonical_foundation(M)
    P = fd.as_pasture(F)
    base = translated_words(F, {x:x for x in M.ground})
    if group is None:
        group = small_group(M)
    actions = Counter(translated_words(F, g) for g in group)
    orders = sum(actions.values()), len(actions), actions[base]
    assert orders[0] == orders[1] * orders[2]
    result = {"orders": orders}
    if full_order:
        result["full"] = len(fd.automorphisms(P))
    for label, target in targets.items():
        result[label] = orbit_sizes(fd.morphisms(P, target), base, actions,
                                    lambda phi, words: tuple(map(phi.apply, words)))
    if check_rays:
        def values(ray, words):
            return tuple(sum(a*b for a,b in zip(x[P.ntors:], ray)) for x in words)
        result["rays"] = orbit_sizes(fd.reduced_dressian(F).rays(), base, actions, values)
    return result


def two_relation_witness(P):
    """Search over ordered pairs. Taking a=1 includes the old obstruction."""
    return next(((a,b) for a,b in P.fundamental_pairs
                 if P.is_fundamental_pair((a,P.mul(a,b)))), None)


def locate(F, pair):
    """Recover the four labeled hyperplanes for a specified ordered pair."""
    P = fd.as_pasture(F)
    i = next(i for i,h in enumerate(P.hexagons) if pair in h)
    H = F.hexagon_provenance(i)[0]["hyperplane_sets"]
    for a,b,c,d in permutations(H):
        if (F.cross_ratio(a,b,c,d), F.cross_ratio(a,c,b,d)) == pair:
            return a,b,c,d
    raise AssertionError("No labeled witness")


def read_pair(F, quad):
    a,b,c,d = quad
    return F.cross_ratio(a,b,c,d), F.cross_ratio(a,c,b,d)


def key(phi):
    # This is valid only because each comparison uses one fixed source and target.
    return phi.torsion_generator_images, phi.free_generator_images


def profile(i, target):
    """Complete truth table by enumeration, including all empty fibers."""
    keys = {key(f) for f in fd.morphisms(i.source, target)}
    counts = Counter(key(g.compose(i)) for g in fd.morphisms(i.target, target))
    assert counts.keys() <= keys
    return dict(Counter(counts[k] for k in keys))


def tensor_power_U(n):
    return fd.pasture(name="U_power", generators=[f"{c}{j}" for j in range(n) for c in "xy"],
                      additive_relations=[f"x{j}+y{j}=1" for j in range(n)])


class Action(unittest.TestCase):
    def test_pappus(self):
        result = action_check(fd.pappus_matroid(), {q:q for q in (7,8,9)})
        self.assertEqual(result, {"orders":(108,36,3), "full":36,
                                  7:[2,12], 8:[18], 9:[12,18]})

    def test_same_foundation_different_image(self):
        U = fd.uniform_matroid(2,4)
        N = fd.Matroid.from_nonbases(range(1,7), [{1,2},{3,4}], rank=2)
        for M, orders, sizes in ((U,(24,6,4),[3]), (N,(16,2,8),[1,2])):
            result = action_check(M, {"sign":fd.sign()}, check_rays=True)
            self.assertEqual(result, {"orders":orders, "full":6,
                                      "rays":sizes, "sign":sizes})

    def test_cube(self):
        result = action_check(fd.oxley_R8(), {"weak":fd.weak_sign()}, check_rays=True)
        self.assertEqual(result, {"orders":(192,2,96), "full":2,
                                  "weak":[1,1,2], "rays":[2]})

    def test_multiplier_subgroup(self):
        M = fd.elliptic_matroid(11)
        group = [{i:k*i % 11 for i in M.ground} for k in range(1,11)]
        self.assertTrue(all({frozenset(g[e] for e in b) for b in M.bases}
                            == set(M.bases) for g in group))
        result = action_check(M, {"sign":fd.sign()}, group, True, False)
        self.assertEqual(result, {"orders":(10,5,2), "sign":[5], "rays":[5]})


class Certificates(unittest.TestCase):
    def test_labeled_proofs_across_presentations(self):
        for M in (fd.r9a_matroid(), fd.r9b_matroid()):
            for N in (M, M.dual()):
                F = fd.canonical_foundation(N)
                P = fd.as_pasture(F)
                self.assertFalse(P.partners(P.one()))
                a,b = two_relation_witness(P)
                h = locate(F, (a,b))
                k = locate(F, (a,P.mul(a,b)))
                # Recompute from the labels in another presentation.
                other = fd.foundation(N, t1_mode="full").canonical()
                Q = fd.as_pasture(other)
                u,v = read_pair(other,h)
                w,z = read_pair(other,k)
                self.assertTrue(Q.is_fundamental_pair((u,v)))
                self.assertTrue(Q.is_fundamental_pair((w,z)))
                self.assertEqual((w,z), (u,Q.mul(u,v)))

    def test_controls(self):
        V = fd.as_pasture(fd.vamos_matroid())
        self.assertTrue(V.partners(V.one()))
        self.assertIsNotNone(two_relation_witness(V))
        for M in (fd.oxley_R8(),fd.pappus_matroid(),fd.uniform_matroid(2,6)):
            self.assertIsNone(two_relation_witness(fd.as_pasture(M)))


class Fibers(unittest.TestCase):
    def test_pappus(self):
        M = fd.pappus_matroid()
        i = fd.minor_hom(M, delete={0})
        for q, hist in [(7,{0:3,1:14}), (8,{0:6,1:18}), (9,{0:6,1:30}),
                        (11,{0:9,1:54})]:
            self.assertEqual(profile(i,q), hist)
        j = fd.minor_hom(M, contract={0}, delete={2,5,6,7})
        self.assertEqual(profile(j,7), {2:2,3:2,4:1})

    def test_empty_and_singleton_cases(self):
        M = fd.uniform_matroid(2,4)
        self.assertEqual(profile(fd.minor_hom(M), 2), {})
        self.assertEqual(profile(fd.minor_hom(M, delete={4}), 2), {0:1})
        self.assertEqual(profile(fd.minor_hom(M), 7), {1:5})
        self.assertEqual(profile(fd.minor_hom(M, delete={4}), fd.sign()), {3:1})

    def test_saved_coordinate_change(self):
        M = fd.ag23_matroid()
        i = fd.minor_hom(M, contract={0})
        full = fd.foundation(M,t1_mode="full")
        saved = fd.from_json(fd.to_json(full))
        def restrictions(source):
            return Counter(key(psi.compose(i)) for psi in fd.morphisms(source,7))
        self.assertEqual(restrictions(i.target), restrictions(saved.pasture))


class Counting(unittest.TestCase):
    def test_known_counts(self):
        free = fd.pasture(name="Free", generators=["x","y","z"])
        for P,Q,n in [(fd.f2(),5,0), (fd.f2(),4,1), (fd.elliptic_matroid(11),7,5),
                      (fd.vamos_matroid(),fd.sign(),2688), (free,5,64), (free,fd.sign(),8),
                      (fd.uniform_matroid(2,5),7,20)]:
            self.assertEqual(len(fd.morphisms(P,Q)), n)
            self.assertEqual(fd.num_morphisms(P,Q), n)
        U = fd.near_regular()
        self.assertEqual(fd.num_isomorphisms(U,U),6)
        for n in range(1,4):
            self.assertEqual(fd.num_morphisms(tensor_power_U(n),7),5**n)


if __name__ == "__main__":
    print("Testing reference computations with", fd.__file__, fd.__version__, flush=True)
    unittest.main(verbosity=2)
