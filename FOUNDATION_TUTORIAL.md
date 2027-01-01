# Tutorial

This tutorial assumes you know what a matroid is. It introduces pastures
and foundations as you need them.

You can paste the Python blocks into a notebook in order. Comments of the
form `# -> ...` show the value of the expression. The tests run these blocks
and compare the values with the comments. A notebook displays only the last
expression in a cell. To see an earlier result, put it in a cell of its own
or wrap it in `print(...)`.

On a first visit, try the [non-Fano matroid](#1-getting-started) and the
[cube](#5-recognizing-foundations). To try your own matroid, start with
[Section 2](#2-constructing-matroids).

**Contents**

1. [Getting started](#1-getting-started)
2. [Constructing matroids](#2-constructing-matroids)
3. [Working with matroids](#3-working-with-matroids)
4. [The foundation of a matroid](#4-the-foundation-of-a-matroid)
5. [Recognizing foundations](#5-recognizing-foundations)
6. [Representations and orientations](#6-representations-and-orientations)
7. [Pastures and their morphisms](#7-pastures-and-their-morphisms)
8. [Constructions with pastures](#8-constructions-with-pastures)
9. [Minors and foundations](#9-minors-and-foundations)
10. [Reduced Dressians](#10-reduced-dressians)
11. [Saving results](#11-saving-results)
12. [Speed, correctness, troubleshooting](#12-speed-correctness-troubleshooting)
13. [Exercises](#13-exercises)
14. [Coming from Macaulay2](#14-coming-from-macaulay2)

---

## 1. Getting started

The [quick tour](https://mbaker386.github.io/foundations/tour/) lets you
run and change examples immediately. To try the examples of this tutorial, and
your own, open a **[blank notebook](https://mbaker386.github.io/foundations/notebooks/index.html?path=blank/matroids.ipynb)**.
It runs in your browser, with nothing to install and no account. If you prefer
Google Colab, there is a [blank Colab notebook](https://colab.research.google.com/github/mbaker386/foundations/blob/main/notebooks/foundations_colab.ipynb)
too.

If you have never used a notebook, this is all you need to know:

1. Click in the first gray box (a "cell"), hold down Shift and press Enter. This
   runs the cell, which loads the package as `fd`. Wait until the word "Ready"
   appears below it. This can take up to a minute on your first visit. A star
   `[*]` at the left of a cell means that the computer is still working.
2. Click in the empty cell at the bottom, type or paste an example, and press
   Shift+Enter again. The result appears below the cell.
3. If there is no empty cell for your next command, make one with the **+** button
   at the top (**+ Code** in Colab).

Later cells can use what earlier ones have defined. The examples within a section
of this tutorial build on each other, so run them in order. The text after `#` is a
comment, which Python ignores. Here it usually shows the result to expect.

If you have [installed the package locally](https://github.com/mbaker386/foundations#how-to-run-it),
start with the following line.

```python
import foundation as fd
```

A **pasture** has an abelian group of units, an absorbing zero adjoined to it,
a distinguished unit −1 whose square is 1, and a collection of relations
a + b + c = 0. These relations are preserved by permuting the terms and
multiplying all three by a common factor. We require a + b + 0 = 0 exactly
when b = (−1)a. We write a + b = c for a + b + (−1)c = 0. A morphism
preserves 0, 1, multiplication and all the specified relations.

Fields, partial fields and hyperfields are examples. The **foundation** F(M)
of a matroid M is a pasture characterized by a universal property. For every
pasture P, the representations of M over P, up to rescaling, are in bijection
with the morphisms F(M) → P. So the foundation knows over which fields M is
representable, how many inequivalent representations there are, whether M is
orientable, and more. The theory is developed in a number of places,
including the papers *Foundations of matroids*, [Part 1](https://arxiv.org/abs/2008.00014) by Baker and Lorscheid, and
[Part 2](https://arxiv.org/abs/2310.19952) by Baker, Lorscheid and Zhang.

Here is the non-Fano matroid:

```python
M = fd.nonfano_matroid()
print(fd.foundation(M))      # F_1^±(x) / < x + x - 1 >
print(fd.identify(M))        # Foundation(F_7^-) ≅ D
```

Its foundation has one generator x with x + x = 1. A field contains such an x
exactly when 2 is invertible, so the non-Fano matroid is representable over
all fields of characteristic different from 2. This foundation is called the
dyadic partial field D.

### Frequently used functions

| Call | Result |
|---|---|
| `fd.foundation(M)` | the foundation, by generators and relations |
| `fd.identify(M)` | a description by known factors, with a checked isomorphism when recognized |
| `fd.is_representable(M, 9)` | is M representable over GF(9)? |
| `fd.representations(M, 9)` | one matrix for each rescaling class |
| `fd.is_orientable(M)`, `fd.orientations(M)` | orientability, and one chirotope per reorientation class |
| `fd.nonrepresentability_certificate(M)` | looks for a proof that M is not representable over any field, and returns it or `None` |
| `fd.slim_reflection(M)` | a quotient of the foundation, often smaller, with the same representations over fields |
| `fd.foundation_action(M)` | how the automorphisms of M act on its representations, orientations and Dressian |
| `fd.extension_profile(i, 9)` | which representations of a minor over GF(9) extend to M, and in how many ways |
| `fd.reduced_dressian(M)` | the fan of valuations of M modulo rescaling |

The **[reference](https://mbaker386.github.io/foundations/tour/reference.html)**
lists all functions by topic, with a search box. You can also read the description of
a function in Python:

```python
help(fd.identify)
```

In a notebook, make an object the last line of a cell to see it typeset, with
its table of hexagons:

```python
fd.foundation(fd.uniform_matroid(2, 5))
```

---

## 2. Constructing matroids

### From bases, circuits, and so on

The uniform matroid U_{2,4} has four elements, and any two of them form a
basis.

```python
from itertools import combinations
ground = [1, 2, 3, 4]
U24 = fd.Matroid.from_bases(ground, combinations(ground, 2))
fd.matroids_are_equal(U24, fd.uniform_matroid(2, 4))      # -> True
```

You can also give the nonbases, the circuits or the hyperplanes. Here are four
descriptions of another matroid, in which 3 and 4 are parallel.

```python
M1 = fd.Matroid.from_bases(ground, [{1, 2}, {1, 3}, {1, 4}, {2, 3}, {2, 4}])
M2 = fd.Matroid.from_nonbases(ground, [{3, 4}], rank=2)
M3 = fd.Matroid.from_circuits(ground, [{3, 4}, {1, 2, 3}, {1, 2, 4}])
M4 = fd.Matroid.from_hyperplanes(ground, [{1}, {2}, {3, 4}])
all(fd.matroids_are_equal(M1, N) for N in (M2, M3, M4))   # -> True
```

Ground-set elements can be numbers or strings. The input is checked, and an
error message says what is wrong if it does not define a matroid.

### From a matrix

The columns are labeled 1, 2, ..., unless you give other labels. Without a
second argument the matrix is over the rational numbers.

```python
M = fd.matroid_from_matrix([[1, 0, 1, 1],
                            [0, 1, 1, 2]])                  # over Q
len(M.bases)                                                # -> 6

M = fd.matroid_from_matrix([[1, 0, 1, 1],
                            [0, 1, 1, 2]], 3)               # over GF(3)
M = fd.matroid_from_matrix([[1, 0, 1, 1],
                            [0, 1, 1, "g"]], 4, ground="abcd")    # over GF(4)
```

Over GF(q) with q not prime, `g` stands for a fixed primitive element, and
entries can be strings such as `"g"`, `"g^2"` or `"g+1"`. The element is
specified by its minimal polynomial:

```python
fd.gf(8).metadata["modulus"]                                # -> x^3 + x + 1
```

### From a graph

```python
K4 = fd.graphic_matroid(4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
fd.matroids_are_isomorphic(K4, fd.wheel(3))                 # -> True
```

### From a gain graph: frame and lift matroids

In a gain graph every edge carries an element of a group. Edges are written
`(u, v, gain)`, with vertices numbered from 0, or `(v,)` for a half-edge. The
group is given by an integer k, meaning ℤ/k, or by a tuple of integers for a
product of cyclic groups, or by a list of permutations.

```python
edges = [(0, 1, 0), (0, 1, 1), (1, 2, 0), (1, 2, 1), (0, 2, 0), (0, 2, 1)]
edges += [(0,), (2,)]                 # half-edges at vertices 0 and 2
frame = fd.frame_matroid(3, edges, group=2)
lift = fd.lift_matroid(3, edges, group=2)
fd.identify(frame).name, fd.identify(lift).name             # -> ('D', 'F_2')
```

The two half-edges are parallel in the lift matroid and independent in the
frame matroid. Try removing the line that adds them. In this example the two
constructions then give the same labeled matroid.

```python
Q = fd.dowling_geometry(3, 4)                               # Dowling geometry of Z/4
[q for q in (3, 4, 5, 7, 8, 9, 13) if fd.is_representable(Q, q)]    # -> [5, 9, 13]
```

The Dowling geometry of ℤ/4 is representable over GF(q) when 4 divides q − 1,
as it should be.

### Spikes

A rank-r spike has a tip t and legs {t, x_i, y_i}. Its transversal circuits
are written as words: `"xxy"` is {x1, x2, y3}.

```python
fano = fd.spike(3, ["yxx", "xyx", "xxy", "yyy"])
fd.matroids_are_isomorphic(fano, fd.fano_matroid())         # -> True
print(fd.identify(fd.spike(3, ["yxx"])))
fd.free_spike(4, tipless=True)
```

### Families and named matroids

```python
fd.uniform_matroid(2, 5)          # U_{2,5} on 1, ..., 5
fd.elliptic_matroid(11)           # T_11: on Z/11, three elements are dependent iff their sum is 0
fd.projective_geometry(2, 4)      # PG(2,4)
fd.affine_geometry(2, 3)          # AG(2,3)
fd.whirl(4); fd.binary_spike(4); fd.free_swirl(4); fd.theta_matroid(4)

fd.fano_matroid(); fd.nonfano_matroid()
fd.pappus_matroid(); fd.nonpappus_matroid(); fd.nondesargues_matroid()
fd.vamos_matroid(); fd.v8plus_matroid(); fd.t8_matroid()
fd.ag23_matroid(); fd.betsy_ross_matroid(); fd.r10_matroid()
fd.r9a_matroid(); fd.r9b_matroid()        # from the paper of Chen and Zhang
```

These use the same labels as `specificMatroid` in Macaulay2. The matroids in
the appendix of Oxley's *Matroid Theory* are available as `fd.oxley_R8()`,
`fd.oxley_P8()`, `fd.oxley_S_5_6_12()`, and so on. For the complete list:

```python
print(sorted(fd.matroid_library()))
print([name for name in dir(fd) if name.startswith("oxley_")])
```

---

## 3. Working with matroids

```python
M = fd.pappus_matroid()
M.rank_M                                       # -> 3
M.rank({0, 1, 2})                              # -> 2
M.closure({0, 1})                              # -> frozenset({0, 1, 2})
len(M.hyperplanes()), len(M.circuits())
M.flats(1)                                     # flats of rank 1; M.flats() gives all

M.dual(); M.delete({0, 1}); M.contract({0}); M.minor(delete={1}, contract={2})
fd.direct_sum(M, fd.uniform_matroid(2, 4))
fd.two_sum(fd.uniform_matroid(2, 4), fd.uniform_matroid(2, 4), 1, 1)

fd.fundamental_circuit(M, {0, 1}, 2)           # -> frozenset({0, 1, 2})
fd.has_minor(M, fd.uniform_matroid(2, 4))      # -> True
fd.is_3_connected(M)                           # -> True
fd.is_binary(M), fd.is_ternary(M), fd.is_regular(M)    # -> (False, False, False)
```

The Tutte and characteristic polynomials:

```python
fd.tutte_polynomial(fd.uniform_matroid(2, 4))  # -> x**2 + 2*x + y**2 + 2*y
fd.characteristic_polynomial(fd.wheel(3))      # -> t**3 - 6*t**2 + 11*t - 6
```

In a notebook, `fd.lattice_of_flats(M)` draws the lattice of flats.

---

## 4. The foundation of a matroid

```python
F = fd.foundation(fd.uniform_matroid(2, 4))
print(F)                                       # F_1^±(x, y) / < x + y - 1 >
```

This is read as follows. The unit group is generated by −1 and by x and y;
there are no relations between them except (−1)² = 1. The only additive
relation, apart from its consequences, is x + y = 1. The matroid U_{2,4} is
therefore representable over any field with an element x different from 0
and 1 (take y = 1 − x). Such an x is the cross-ratio of four different points on
a line. Over GF(q) there are q − 2 choices:

```python
U24 = fd.uniform_matroid(2, 4)
[fd.num_morphisms(U24, q) for q in (2, 3, 4, 5, 7, 8, 9)]     # -> [0, 1, 2, 3, 5, 6, 7]
```

### Hexagons

An ordered pair of units (x, y) satisfying x + y = 1 is called a
**fundamental pair**. Dividing the relation by x or by y gives the pairs
(1/x, −y/x) and (1/y, −x/y). Include the reverses of all three pairs and
you get a **hexagon**. Some of the pairs can coincide. A presentation gives
just one pair from each hexagon.

The type counts the distinct **ordered pairs** in this orbit.

| Type | Ordered pairs | Example |
|---|---:|---|
| U | 6 | (x, y) in the near-regular partial field |
| D | 3 | (1/2, 1/2) in the dyadic partial field |
| H | 2 | (z, z⁻¹) in the hexagonal partial field, where z + z⁻¹ = 1 and z³ = −1 |
| F_3 | 1 | (−1, −1) in GF(3) |

For example, the sign hyperfield has only two units. Its three fundamental
pairs (1, 1), (1, −1) and (−1, 1) form a hexagon of type D.

```python
F = fd.foundation(fd.uniform_matroid(2, 4))
F.num_hexagons()                               # -> 1
F.canonical().num_hexagons()                   # -> 1
F.show_hexagons()
```

Every pasture has this method, and so has every matroid, where it shows the
hexagons of the foundation. Pictures only appear in a notebook, and only if the
command is the last line of its cell. At most 12 hexagons are drawn, unless you ask
for more:

```python
fd.gf(7).show_hexagons()
fd.vamos_matroid().show_hexagons()                     # 12 of the 76 hexagons
fd.vamos_matroid().show_hexagons(max_hexagons=76)      # all of them
```

In the picture, a solid line joins two elements whose sum is 1, and a dashed
line joins inverses. The label of a vertex can occur more than once. For
example, the labels for the sign hyperfield are 1, 1, 1, −1, −1, 1 in cyclic order.

Two hexagons can have an element u in common. They then have the whole dashed
edge between u and 1/u in common, and can be drawn side by side. If more
hexagons are involved, a diagram gives an overview.

```python
fd.weak_sign().show_hexagons(overlap=True)     # two hexagons with a common edge
R = fd.foundation(fd.r9b_matroid())
R.hexagon_incidence_graph()                    # which hexagons have which elements in common?
len(R.hexagon_overlaps())                      # -> 12
```

The pictures number the hexagons from 1. In Python, counting starts from 0, so the
picture of `P.hexagons[0]` is called hexagon 1. With these numbers, you can look at
particular hexagons, get their labels as text, or save a picture to use it somewhere
else:

```python
P = fd.as_pasture(fd.r9b_matroid())
i, j = P.hexagon_overlaps()[0]["hexagons"][:2]
P.show_hexagon_pair(i, j)                      # two hexagons with their common edge
Q = fd.gf(7)
[Q.element_to_string(x) for x in Q.hexagon_cycle(0)]   # -> ['g^2', 'g^3', 'g^3', 'g^2', 'g^4', 'g^4']
with open("hexagon.svg", "w") as file:
    file.write(Q.hexagon_svg(0).svg)           # a picture file
```

### What do the variables mean?

The generators are cross-ratios wherever possible. The cross-ratio
`cr(H0,H1;H2,H3)` belongs to four hyperplanes that contain a common flat of
corank 2, and `describe_variables` lists them:

```python
F = fd.foundation(fd.elliptic_matroid(11))
print(F.describe_variables())
print(F.describe_hyperplanes())                # all hyperplanes with their labels
print(F.describe_hexagon(0))                   # which hyperplanes give this hexagon?
```

Conversely, you can evaluate cross-ratios in the foundation, either by
elements or by hyperplanes. Below, `[2,3;4,5]` over the set J = {1} means the
cross-ratio of the hyperplanes spanned by 1 and one of 2, 3, 4, 5.

```python
F = fd.foundation(fd.uniform_matroid(3, 6))
u = F.cross_ratio(2, 3, 4, 5, J=[1])
v = F.cross_ratio({1, 2}, {1, 3}, {1, 4}, {1, 5})
u == v                                         # -> True
F.cross_ratio_string(2, 3, 4, 5, J=[1])
```

### Several forms of the foundation

`fd.foundation(M)` returns the presentation that the algorithm works with; it
is large, but printing it shows a simplified form. `F.canonical()` or
`fd.canonical_foundation(M)` is the simplified form itself, which remembers
the hyperplanes. `fd.as_pasture(M)` is the foundation as a pasture and nothing
else. You will rarely have to convert by hand, because functions that expect a
pasture also accept a foundation or a matroid.

```python
CF = fd.canonical_foundation(fd.ag23_matroid())
CF.unit_group.format_group()                   # -> Z/6Z
print(CF.latex())                              # for papers
P = fd.as_pasture(fd.ag23_matroid())
P.format_group()                               # -> Z/6Z
```

Large foundations are displayed as a summary. If you want to see the whole
presentation anyway, use `print(F.canonical().pretty_presentation())`.

---

## 5. Recognizing foundations

```python
print(fd.identify(fd.ag23_matroid()))          # Foundation(AG(2,3)) ≅ H
print(fd.identify(fd.oxley_AG32_prime()))      # Foundation(AG(3,2)') ≅ D ⊗ F_2
```

`identify` first asks whether the foundation is a tensor product of the
pastures U, D, H, F_3 and F_2. By a theorem of Baker and Lorscheid, this is so
for every matroid without minors of type U_{2,5} or U_{3,5}, in particular for
all binary and all ternary matroids. Otherwise the program looks for a
tensor decomposition by partitioning the hexagons into independent groups.
It compares the factors with a catalogue that includes the golden ratio
partial field G, some finite fields, the pastures in the appendix of
Baker–Lorscheid–Zhang (`BLZ_...`), and a few others.

```python
result = fd.identify(fd.direct_sum(fd.betsy_ross_matroid(), fd.nonfano_matroid()))
result.name                                    # -> G ⊗ D
result.factors                                 # -> ['G', 'D']
result.isomorphism.is_isomorphism()            # -> True
```

The isomorphism is explicit and has been checked. Internally the program
finds the finest partition of the hexagons compatible with a tensor
decomposition. If it cannot name all the pieces, it also tries to recognize
the whole pasture. The displayed answer can therefore be coarser than the
partition. If recognition fails, `result.recognized` is `False`, and
`print(result)` shows how far the splitting got.

One subtlety is that if −1 = 1 in P, then P ⊗ F_2 is isomorphic to P. The
program omits a redundant F_2 when the other factors already force −1 = 1.

### An example: the real affine cube

The elements of R_8 are the vertices of a cube in real affine space. Four
vertices are dependent precisely when they lie in a common plane. If you
came straight to this example, run the [setup cell](#1-getting-started) first.

```python
R8 = fd.oxley_R8()
print(fd.foundation(R8))                       # F_1^±(x, y) / < x + x - 1, y + y - 1 >
print(fd.identify(R8))                         # Foundation(R8) ≅ D ⊗ D
```

The foundation is a tensor product of two copies of the dyadic partial
field D. The two generators x and y are distinct halves of 1. In a field
they would both have to be 1/2.

Where do the two halves come from? Contracting a vertex, i.e., projecting the
other seven vertices from it, gives the non-Fano matroid. Its foundation
is D, as we saw in [Section 1](#1-getting-started). The induced map
D → D ⊗ D must send the unique half of 1 in D to one of our two halves.
Let’s group the vertices according to which half we get.

```python
F = fd.canonical_foundation(R8)
half = lambda P: next(x for x, y in P.hexagons[0] if x == y)
images = {}
for e in R8.ground:
    phi = fd.minor_hom(F, contract={e})
    h = phi.apply(half(phi.source))
    label = phi.target.element_to_string(h)
    images.setdefault(label, []).append(e)
images                                         # -> {'x': [1, 2, 3, 4], 'y': [5, 6, 7, 8]}
```

These are the two regular tetrahedra formed by alternate vertices of the
cube, shown in red and blue in the [quick tour](https://mbaker386.github.io/foundations/tour/).
Try replacing `contract={e}` by `delete={e}` and comparing the two
dictionaries `images` before and after the change. What happens to the half
associated to each vertex?

Although R_8 has only one rescaling class of representations over each field of
characteristic different from 2, it has four such classes over the weak
hyperfield of signs, where x and y can be chosen independently.

```python
[fd.num_morphisms(R8, q) for q in (3, 5, 7, 9)]    # -> [1, 1, 1, 1]
fd.num_morphisms(R8, fd.weak_sign())               # -> 4
```

---

## 6. Representations and orientations

A finite field can be given as the number `q` or as the pasture `fd.gf(q)`.

```python
pappus = fd.pappus_matroid()
fd.is_representable(pappus, 4)                 # -> True
[fd.num_morphisms(pappus, q) for q in (2, 3, 4, 5, 7, 8, 9)]    # -> [0, 0, 2, 0, 14, 18, 30]
```

`num_morphisms` counts representations up to invertible row operations and
nonzero scalings of individual columns. The column labels stay fixed, and we do
not divide out by field automorphisms. To get the matrices themselves:

```python
reps = fd.representations(fd.uniform_matroid(2, 4), 4)
len(reps)                                      # -> 2
print(reps[0])
```

Every matrix is checked: its column matroid is computed and compared with the
matroid, and its cross-ratios are compared with the values given by the
morphism, so that it represents the right rescaling class.

You can also start from a particular morphism. This is useful if you want to
prescribe the values of some cross-ratios:

```python
F = fd.canonical_foundation(fd.ag23_matroid())
x = F.cross_ratio(1, 3, 4, 5, J=[0])
for phi in fd.morphisms(F, 7):
    A = fd.representation_from_morphism(F, phi)
    print(phi.apply(x), A)           # g^k in GF(7) is given by its exponent (k,)
```

A morphism knows which elements of its source are which cross-ratios, so this
also works if the first argument is the matroid, or if the foundation was saved
in a file. Morphisms from a pasture that you have typed in yourself do not have
this information, and the function says so.

Orientations are the representations over the sign hyperfield. There is one
chirotope for each reorientation class:

```python
fd.is_orientable(fd.fano_matroid())            # -> False
chirotopes = fd.orientations(fd.uniform_matroid(2, 4))
len(chirotopes)                                # -> 3
chirotopes[0].chi(1, 3)                        # the sign of the basis (1, 3)
print(chirotopes[0].chirotope_string())        # signs of all 2-subsets in order
fd.is_positively_orientable(fd.uniform_matroid(2, 4))    # -> True
```

### An experiment: adding a point

Which matroids on 10 elements do we get if we add a point of the projective plane
over GF(4) to a representation of the Pappus matroid? We append every possible
column to every representation, leave out the points that are already there, and
keep one matroid from each isomorphism class.

```python
from itertools import product

found = []
for A in fd.representations(pappus, 4):
    for column in product(["0", "1", "g", "g^2"], repeat=3):
        N = fd.matroid_from_matrix([list(row) + [x] for row, x in zip(A.rows, column)], 4)
        if min(map(len, N.circuits())) <= 2:         # zero, or a point that is already there
            continue
        if not any(fd.matroids_are_isomorphic(N, old) for old in found):
            found.append(N)
len(found)                                           # -> 2
sorted(fd.is_orientable(N) for N in found)           # -> [False, True]
```

So there are two such matroids, and just one of them is orientable. (This example
is taken from a demonstration by Justin Chen and Tianyi Zhang.)

### Certificates of nonrepresentability

The Vámos matroid is not representable over any field. The foundation gives a
short proof: one of its cross-ratios equals 1. In a vector space, the cross-ratio
of four distinct hyperplanes in a common pencil, that is, containing a common
subspace of codimension 2, is never 1.

```python
certificate = fd.nonrepresentability_certificate(fd.vamos_matroid())
print(certificate)
certificate.kind                               # -> cross_ratio
certificate.verify()                           # -> True
```

If no cross-ratio equals 1, the program looks for units a and b in the foundation
with a + b = 1 and a + ab = 1. In a field, this gives b = ab, hence a = 1 and
b = 0, which is impossible for a unit. (We cannot cancel like this in the
foundation itself, only after mapping it to a field.) The matroid `r9a_matroid()`
has a proof of this second kind, but not of the first:

```python
certificate = fd.nonrepresentability_certificate(fd.r9a_matroid())
print(certificate)
certificate.kind                               # -> two_relations
print(fd.nonrepresentability_certificate(fd.r9a_matroid(), method="cross_ratio"))   # None
certificate.show_hexagons()                    # the hexagons of the two pairs
```

`verify()` starts again from the matroid and from the cross-ratios in the
certificate. The answer `None` means that no proof of either kind was found. It
does not prove that the matroid is representable. A stronger test uses the
[slim reflection](#the-slim-reflection).

---

## 7. Pastures and their morphisms

### Defining a pasture

```python
H = fd.presented_pasture(
    name="my hexagonal pasture",
    generators=["z"],
    additive_relations=["z + z^-1 = 1"],
    multiplicative_relations=["z^3 = -1"],
)
fd.are_isomorphic(H, fd.hexagonal())           # -> True
```

Note that both relations are needed. In a field, z + 1/z = 1 implies z³ = −1,
but in a pasture this is an additional relation.

An additive relation must involve exactly three terms, each of which is ± a
monomial: `"x + y = 1"`, `"x + y - z = 0"`, `"z^2 - z + 1 = 0"`,
`"-1 - 1 - 1"`. A multiplicative relation equates two monomials:
`"x*y = z"`, `"x^3 = -1"`. Quotients and parentheses are allowed, as in
`"x/(y*z) = 1"`. An expression such as `"x/y*z"` is rejected, because it can be
read in two ways; write `"(x/y)*z"` or `"x/(y*z)"`. Give the generators distinct
names, and do not use the names `eps` and `epsilon`, which stand for −1.

You can also describe a pasture by its hexagons. Give one pair of elements with
sum 1 for each hexagon, or all six labels in cyclic order, starting at an edge
between two elements with sum 1. If a label occurs in two hexagons, it stands for
the same element in both.

```python
G = fd.pasture(name="G", generators=["x"], hexagons=[("x", "x^2")])
fd.are_isomorphic(G, fd.golden())              # -> True

P = fd.pasture(name="two hexagons", generators=list("abcdefghij"),
               hexagons=[("a", "b", "c", "d", "e", "f"),
                         ("a", "g", "h", "i", "j", "f")])
print(P)                                       # F_1^±(a, b, g) / < a + b - 1, a + g - 1 >
P.element_to_string(P.generator_images["d"])   # -> -a * b^-1
P.show_hexagons(overlap=True)
```

The six labels satisfy a + b = c + d = e + f = 1, bc = de = fa = 1 and
ace = bdf = −1. So most of them can be expressed by the others, and
`generator_images` tells how. A picture alone does not determine a pasture, since
there can be further multiplicative relations between the labels. To check whether
six elements of a given pasture form a hexagon, use `P.is_hexagon(...)`.

### Pastures that are already there

```python
fd.f1(); fd.f2(); fd.f3(); fd.gf(9)            # the regular partial field, finite fields
fd.krasner(); fd.sign(); fd.weak_sign()        # hyperfields
fd.near_regular(); fd.dyadic(); fd.hexagonal(); fd.golden()    # U, D, H, G
fd.u25()                                       # V, the foundation of U_{2,5}
fd.t11_foundation()                            # the foundation of T_11
fd.blz("FHydra3")                              # from the appendix of Baker-Lorscheid-Zhang
print(sorted(fd.blz_pastures()))               # all tags of the appendix
```

In four entries of the BLZ appendix, the package disagrees with something in
the printed text; `fd.blz(tag).metadata["note"]` explains what and why.

### Morphisms

```python
U = fd.near_regular()
fd.num_morphisms(U, 5)                         # -> 3
for phi in fd.morphisms(U, 5):
    print(phi)
fd.has_morphism(fd.hexagonal(), 5)             # -> False
fd.are_isomorphic(fd.uniform_matroid(2, 4), U)    # -> True
len(fd.automorphisms(U))                       # -> 6
```

The list of morphisms is complete. This is the algorithm of Chen and Zhang; it
applies when the unit group of the source is generated by −1 and the
fundamental elements (those that occur in some relation a + b = 1), which is
always the case for foundations of matroids. For other sources there may be
infinitely many morphisms, and the function says so.

If you only want to know how many there are, use `num_morphisms`, which does not
make a list. If you want just a few, `iter_morphisms` finds one after the other.

```python
V = fd.as_pasture(fd.vamos_matroid())
fd.num_morphisms(V, fd.sign())                 # -> 2688
first = next(fd.iter_morphisms(V, fd.sign()), None)      # None if there are none

free = fd.pasture(name="free", generators=[f"x{i}" for i in range(60)])
fd.num_morphisms(free, fd.sign()) == 2**60     # -> True
```

Here is a larger example. The foundation of a direct sum of two copies of U_{2,4}
is U ⊗ U. Each factor has 6 automorphisms, and we can also exchange the two
factors, which gives 2 · 6² = 72 automorphisms.

```python
UU = fd.as_pasture(fd.direct_sum(fd.uniform_matroid(2, 4), fd.uniform_matroid(2, 4)))
fd.identify(UU).name                           # -> U ⊗ U
len(fd.automorphisms(UU))                      # -> 72
```

### Symmetries of a matroid

There are two groups to distinguish. `fd.automorphisms(M)` lists the automorphisms
of the *foundation* of M. `fd.matroid_automorphism_group(M)` is the group of
automorphisms of *M itself*, that is, of the permutations of its elements that
preserve the bases. Such a permutation also permutes the cross-ratios, so it
induces an automorphism of the foundation. This defines a homomorphism
Aut(M) → Aut(F(M)), which `foundation_action` examines:

```python
pappus = fd.pappus_matroid()
A = fd.foundation_action(pappus)
A.group_order, A.image_order, A.kernel_order   # -> (108, 36, 3)
len(fd.automorphisms(pappus))                  # -> 36
[orbit.size for orbit in A.orbits(7)]          # -> [2, 12]
```

So every automorphism of the foundation comes from a permutation of the nine
points, and three permutations act trivially. The last line is about the 14
representations over GF(7) up to rescaling. If we may also permute the points,
there are only two. Each orbit has a representative, from which we get a matrix:

```python
phi = A.orbits(7)[0].representative
print(fd.representation_from_morphism(pappus, phi))
```

In general, the homomorphism is neither injective nor surjective. In the following
matroid of rank 2, two of the four points on a line are doubled. Its foundation is
the same as that of U_{2,4}, but only two of its six automorphisms come from
permutations of the elements:

```python
N = fd.Matroid.from_nonbases([1, 2, 3, 4, 5, 6], [{1, 2}, {3, 4}], rank=2)
fd.are_isomorphic(N, fd.uniform_matroid(2, 4))     # -> True
B = fd.foundation_action(N)
B.group_order, B.image_order, B.kernel_order   # -> (16, 2, 8)
[orbit.size for orbit in B.orbits(fd.sign())]  # -> [1, 2]
```

The three orientations of N are the three ways to arrange the points {1, 2},
{3, 4}, 5 and 6 on a circle. They differ in the point opposite to {1, 2}: this is
{3, 4} in one of them, and 5 or 6 in the two others, which are interchanged by a
permutation. For U_{2,4} all three are equivalent.

You can also use a subgroup, by giving generators as dictionaries. On the elliptic
matroid T_11, whose elements are the residue classes modulo 11, multiplication by
2 is an automorphism. The rays of the reduced Dressian (see
[Section 10](#10-reduced-dressians)) form a single orbit:

```python
T = fd.elliptic_matroid(11)
double = {x: 2 * x % 11 for x in T.ground}
C = fd.foundation_action(T, [double])
C.group_order, C.image_order, C.kernel_order   # -> (10, 5, 2)
[orbit.size for orbit in C.ray_orbits()]       # -> [5]
print(fd.induced_automorphism(T, double))      # the automorphism of the foundation
```

---

## 8. Constructions with pastures

### Tensor products and products

The foundation of a direct sum or of a 2-sum is the tensor product of the
foundations.

```python
T = fd.tensor_product(fd.dyadic(), fd.hexagonal())
S = fd.direct_sum(fd.nonfano_matroid(), fd.ag23_matroid())
fd.are_isomorphic(S, T)                        # -> True
fd.identify(fd.pasture_product(fd.gf(2), fd.gf(3))).name      # -> F_1^±
```

A morphism to a product is a pair of morphisms. The last line therefore
contains Tutte's theorem that a matroid representable over GF(2) and GF(3) is
regular, that is, representable over every field.

There are also `fiber_product` and `fiber_coproduct` for pairs of morphisms.

### Lifts

Three constructions replace a pasture P by a pasture that maps to P and through
which the representations over P of all matroids in a certain class factor.
Each returns the lift and the map to P.

```python
L, to_P = fd.ternary_lift(fd.pasture_product(fd.gf(3), fd.gf(4)))
fd.identify(L).name                            # -> H
L, to_P = fd.ternary_lift(fd.pasture_product(fd.gf(3), fd.gf(5)))
fd.identify(L).name                            # -> D
L, to_P = fd.grs_lift(fd.pasture_product(fd.gf(4), fd.gf(5)))
fd.identify(L).name                            # -> G
```

These computations illustrate theorems of Whittle and Vertigan.

| Representable over both | Conclusion |
|---|---|
| GF(3) and GF(4) | sixth-root-of-unity matroid |
| GF(3) and GF(5) | dyadic matroid |
| GF(4) and GF(5) | golden ratio matroid |

The three lifts have different scopes.

- `ternary_lift` is for ternary matroids.
- `wlum_lift` is for matroids without large uniform minors, that is, without
  minors of type U_{2,5} or U_{3,5}.
- `grs_lift` is the lift of Definition 2.5 in Baker–Lorscheid, *Lift theorems
  for representations of matroids over pastures*. It applies to all matroids.

### The slim reflection

In a field, a + b = 1 determines b. In a pasture, there can be several units b
with a + b = 1. They are called the **partners** of a. A pasture is **slim** if every
unit has at most one partner. If we are only interested in representations over
fields, we can replace the foundation by a slim quotient. Indeed, if a + b = 1 and
a + c = 1, then b and c have the same image in every field, so we may identify
them. The function `slim_reflection` does this for all such b and c, and repeats
it until there is nothing left to identify.

Take the real affine cube from [Section 5](#5-recognizing-foundations). Its
foundation has x + x = 1 and y + y = 1. If we divide by x and by y, we get
(−1) + 1/x = 1 and (−1) + 1/y = 1. So 1/x and 1/y are both partners of −1, and the two
halves x and y are identified:

```python
R8 = fd.oxley_R8()
S, eta = fd.slim_reflection(R8)
print(S)                                       # F_1^±(x) / < x + x - 1 >
print(eta)                                     # x -> x, y -> x
fd.are_isomorphic(S, fd.dyadic())              # -> True
```

In pictures, the two hexagons become one:

```python
fd.as_pasture(R8).show_hexagons(overlap=True)
S.show_hexagons()
```

Every morphism from the foundation to a field, or to any other slim pasture, is the
composite of `eta` and a unique morphism from S. So S knows all representations
over fields:

```python
[fd.num_morphisms(R8, q) for q in (3, 5, 7, 9)]    # -> [1, 1, 1, 1]
[fd.num_morphisms(S, q) for q in (3, 5, 7, 9)]     # -> [1, 1, 1, 1]
```

The sign hyperfield and the weak hyperfield of signs are not slim, and there can be
morphisms to them which S does not see. For the cube, this happens with the weak
hyperfield of signs, but not with ordinary orientations:

```python
[fd.num_morphisms(X, fd.weak_sign()) for X in (R8, S)]     # -> [4, 2]
[fd.num_morphisms(X, fd.sign()) for X in (R8, S)]  # -> [1, 1]
```

The matroid L_8 is an example in which orientations get lost. Only 16 of its 52
reorientation classes come from the slim reflection:

```python
L8 = fd.oxley_L8()
S, eta = fd.slim_reflection(L8)
[fd.num_morphisms(X, fd.sign()) for X in (L8, S)]  # -> [52, 16]
[fd.num_morphisms(X, 7) for X in (L8, S)]      # -> [16, 16]
fd.are_isomorphic(S, fd.blz("FHydra4"))        # -> True
```

Names keep their meaning. For example, x_8 is a generator of the foundation, but not of
S. In S, this name stands for its image:

```python
S.element_to_string(S.element("x_8"))          # -> x_1 * x_4
```

`slim_reflection_trace` keeps the intermediate steps. Its result can also find the
unique morphism from S for a given one:

```python
r = fd.slim_reflection_trace(fd.elliptic_matroid(9))
P, S = r.eta.source, r.target
P.free_rank, S.free_rank                       # -> (4, 3)
len(P.hexagons), len(S.hexagons)               # -> (7, 4)
f = fd.morphisms(P, 5)[0]
g = r.factor(f)
g.compose(r.eta) == f                          # -> True
```

If 1 has a partner u in one of the quotients, then there are no morphisms to fields,
since 1 + u = 1 would force u = 0. This gives another proof that `r9a_matroid()` is not
representable over any field:

```python
r = fd.slim_reflection_trace(fd.r9a_matroid())
print(r.describe())
len(r.rounds), r.obstruction_stage             # -> (3, 1)
```

The obstruction appears after the first round. (Stage 0 is the foundation itself.)
This criterion covers both kinds of certificates in
[Section 6](#6-representations-and-orientations), and more. For example, there is no
field to which F_3 ⊗ GF(5) has a morphism, since its characteristic would be both 3 and
5. Neither kind of certificate exists for this pasture, but the slim reflection shows
the obstruction:

```python
T = fd.tensor_product(fd.f3(), fd.gf(5))
fd.slim_reflection_trace(T).obstruction_stage  # -> 1
```

If there is no obstruction, then `obstruction_stage` is `None`. This does not prove that
there is a morphism to a field. It means exactly that there is a morphism to some
pasture in which a + b = 1 determines b, even if b is allowed to be 0. (This property is
called *uniqueness of ternary completion*, and `is_utc` tests it.) Indeed, in this case
the slim reflection itself is such a pasture.
Conversely, a morphism to such a pasture factors through the slim reflection and all
quotients before it, and 1 + u = 1 with a unit u would contradict 1 + 0 = 1.

### The universal ring

Morphisms from a pasture to a field are the same as homomorphisms from its
universal ring:

```python
R = fd.universal_ring(fd.golden())
print(R)
R.count_points(11), fd.num_morphisms(fd.golden(), 11)    # -> (2, 2)
```

---

## 9. Minors and foundations

If N is a minor of M, there is a morphism F(N) → F(M). A representation of M
is a morphism F(M) → P, and composing the two gives the representation of N
obtained by deleting and contracting.

```python
phi = fd.minor_hom(fd.uniform_matroid(3, 6), contract={1})
print(phi)
phi.is_pasture_morphism()                      # -> True
psi = fd.morphisms(phi.target, 5)[0]
restricted = psi.compose(phi)                  # first phi, then psi
```

### Which representations of a minor extend?

Conversely, given a representation of the minor N, does it come from M, and in how
many ways? `extension_profile` answers this for all representations over a pasture
at once. As always, they are counted up to rescaling. Let us delete a point of the
Pappus configuration:

```python
pappus = fd.pappus_matroid()
i = fd.minor_hom(pappus, delete={0})
p = fd.extension_profile(i, 7)
print(p)                     # Of 17 minor classes over GF(7), 14 extend uniquely and 3 have no extension.
p.histogram                                    # -> {0: 3, 1: 14}
p.is_injective, p.is_surjective                # -> (True, False)
```

The missing point should lie on three lines, each through two of the other
points. By Pappus's theorem, these lines always meet in a point. For three of the
17 classes, however, this point also lies on another line through two of the
points, and so we get a different matroid. Here is one of these classes, as a
matrix:

```python
phi = p.missing_example()
print(fd.representation_from_morphism(i.minor, phi))
```

To extend a single representation, use `iter_extensions`:

```python
phi = next(phi for phi, n in p.items() if n > 0)
psi = next(fd.iter_extensions(i, phi))
print(fd.representation_from_morphism(pappus, psi))
```

### A second way to compute foundations

There is also a second, independent way to compute foundations, from the
lattice of flats (Baker–Lorscheid–Zhang, Theorem 5.9). It is slower, and mainly
useful as a check:

```python
P = fd.flats_foundation(fd.ag23_matroid())
fd.are_isomorphic(P, fd.ag23_matroid())        # -> True
```

---

## 10. Reduced Dressians

The representations of M over the tropical hyperfield 𝕋, up to rescaling, form
a polyhedral fan Hom(F(M), 𝕋). This is the Dressian of M modulo its lineality
space. The coordinates are the valuations of the generators of the foundation,
and for each pair a + b = 1 the minimum of v(a), v(b) and 0 is attained at
least twice.

```python
D = fd.reduced_dressian(fd.uniform_matroid(2, 5))
print(D.summary())
D.f_vector()                                   # -> {2: 15}
len(D.rays())                                  # -> 10
print(D.describe_rays())
```

The 15 maximal cones correspond to the trivalent trees with five labeled
leaves, and the 10 rays to the splits into a pair and a triple. Here
`f_vector` counts only maximal cones, grouped by dimension.

```python
D = fd.reduced_dressian(fd.elliptic_matroid(23))
D.f_vector()                                   # -> {1: 11}
D.contains([0] * D.ambient_dim)                # -> True
D.verify()                                     # -> True
```

`verify()` checks the defining conditions on each cone. It also recomputes
the fan with the hexagons in reverse order and compares the two lists of
cones. Both runs use the same algorithm, so an error common to both runs
could go undetected. Use `fd.tropical_hom(P)` to compute the fan for a
general pasture P. For larger examples, `progress=True` shows how the computation advances, and
`max_cones=...` stops it when it becomes too large.

---

## 11. Saving results

```python
F = fd.foundation(fd.elliptic_matroid(11))
fd.to_json(F, path="t11.json")
record = fd.from_json("t11.json")
fd.are_isomorphic(record.pasture, F)           # -> True
print(record.describe_hyperplanes())
```

Matroids, pastures and foundations can be saved, if the elements of the matroid
are integers, strings, or tuples of these. Files saved by the first version of
this package (July 2026) can still be read. Its coordinates were different from
the ones used now, but morphisms from `record.pasture` lead to the right
representations in either case. If you use the notebook in your browser, you find
the files in the panel on the left of
[this page](https://mbaker386.github.io/foundations/lab/index.html?path=blank/matroids.ipynb),
which shows the same notebook in a larger interface. Right-click on a file to
download it.
`fd.display_demo_html([...], "results.html")` writes typeset objects to a web
page.

---

## 12. Speed, correctness, troubleshooting

**Speed.** On an ordinary computer, the foundations of all named matroids in
the package take less than a second, that of the elliptic matroid T_23 about
half a second, and that of T_31 about 3 seconds. The browser version is slower
by a factor of between 1.5 and 4. Computing all representations over a large
field, or all isomorphisms between large foundations with many symmetries, can
take much longer. Dressians of high dimension can have too many cones to
compute.

**Correctness.** The package uses exact arithmetic. The tests compare
foundations and morphism counts with stored results from Chen and Zhang’s
Macaulay2 package. They also compare two presentations of the foundation
and check small random examples by enumerating matrices. To run the tests,
download the repository and use the following command from its root.

```bash
python3 tests/run_all.py
```

**An old version keeps being used.** Look at `fd.__version__`. In a notebook,
restart the kernel after installing a new version. If there is a file
`foundation.py` in the same folder as your notebook, Python uses it instead of
the installed package.

**A name has changed.** Older names such as `matroid_from_gfq_matrix`,
`Pasture.from_foundation` and `find_morphisms` still work. See
[CHANGELOG.md](https://github.com/mbaker386/foundations/blob/main/CHANGELOG.md).

---

## 13. Exercises

1. Compute the foundations of U_{2,4}, U_{2,5}, the Fano matroid and the
   non-Fano matroid. Over which fields is each representable?
   Compare the number of representations of U_{2,5} over GF(q) with
   (q − 2)(q − 3), and explain the formula.
2. Use the foundation to explain why the Fano matroid is not orientable.
3. Verify that the non-Pappus matroid is not representable over GF(q) for
   q ≤ 9 but is orientable. How many reorientation classes does it have? Is
   there a certificate of nonrepresentability?
4. Relax one circuit-hyperplane of the Fano matroid after another with
   `fd.relaxation(M, X)` and watch how the foundation changes. Does it matter
   whether the first three lines you relax are concurrent? What if you relax
   four lines and ask whether the three *remaining* lines are concurrent?
   Compare the foundations and the numbers of representations over GF(4).
5. Count the representations of the Pappus matroid over GF(q) for several q.
   For which q is it representable?
6. Find a 4-spike whose foundation is not a tensor product of the pastures
   U, D, H, F_3 and F_2.
7. Find a gain graph with gains in ℤ/3 whose frame matroid is representable
   over GF(4) and GF(7) but not over any GF(q) with q ≡ 2 mod 3. What is its
   foundation?
8. Delete a point of U_{3,6}. Every representation of U_{3,5} over GF(7) has exactly
   7 extensions. Check this with `extension_profile`, and explain the number by
   counting the points of the projective plane that lie on no line through two of
   five given points.
9. For primes p ≥ 11, compare the number of rays of the reduced Dressian of the
   elliptic matroid T_p for several p, and guess the pattern.

---

## 14. Coming from Macaulay2

If you have used the Macaulay2 package of Chen and Zhang, this table shows how to
say the same things here. M and N are matroids, P and Q are pastures (or
foundations), and f and g are morphisms.

| Macaulay2 | Python |
|---|---|
| `matroid(E, B)` | `fd.Matroid.from_bases(E, B)` |
| `matroid(E, C, EntryMode => "circuits")` | `fd.Matroid.from_circuits(E, C)` |
| `matroid(E, X, EntryMode => "nonbases")` | `fd.Matroid.from_nonbases(E, X, rank=2)` |
| `uniformMatroid_2 4` | `fd.uniform_matroid(2, 4)` |
| `specificMatroid pappus` | `fd.pappus_matroid()` |
| `code methods specificMatroid` | `fd.matroid_library()` |
| `M == N` | `fd.matroids_are_equal(M, N)` |
| `isWellDefined M` | `M.is_well_defined()` |
| `M ++ N` | `fd.direct_sum(M, N)` |
| `hasMinor(M, N)` | `fd.has_minor(M, N)` |
| `is3Connected M` | `fd.is_3_connected(M)` |
| `displayPoset latticeOfFlats M` | `fd.lattice_of_flats(M)` |
| `pasture GF 4` | `fd.gf(4)` |
| `specificPasture sign` | `fd.sign()` |
| `P ** Q` | `fd.tensor_product(P, Q)` |
| `P * Q` | `fd.pasture_product(P, Q)` |
| `foundation M` | `fd.foundation(M)` |
| `hexTypes P` | `P.hex_types()` |
| `morphisms(P, Q)` | `fd.morphisms(P, Q)` |
| `morphisms(P, Q, FindOne => true)` | `fd.morphisms(P, Q, find_one=True)` |
| `morphisms(P, Q, FindIso => true)` | `fd.isomorphisms(P, Q)` |
| `areIsomorphic(P, Q)` | `fd.are_isomorphic(P, Q)` |
| `representations(M, GF 7)` | `fd.representations(M, 7)` |
| `getIsos(M, M)` | `list(fd.matroid_automorphism_group(M).elements())` |
| `inducedMapFromMinor(M, 4, "delete")` | `fd.minor_hom(M, delete={4})` |
| `f * g` | `f.compose(g)` |
| `fiberCoproduct(f, g)` | `fd.fiber_coproduct(f, g)` |
| `saveFoundation`, `readFoundation` | `fd.to_json`, `fd.from_json` |

One difference to keep in mind: when you delete or contract elements here, the
others keep their names. In Macaulay2 they are renumbered starting from 0.

There are no counterparts yet to `allMatroids`, `extensions`,
`fundamentalDiagram` and `isoTypes`. Section 6 shows how to add a point to a
matroid by hand. (The function `iter_extensions` is something else: it extends
representations from a minor to the whole matroid.)
