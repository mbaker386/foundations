# Changelog

## 2026.12.31.9

- There is a [reference](https://mbaker386.github.io/foundations/tour/reference.html),
  which lists all functions by topic, with a search box and tables of the named matroids
  and pastures. It is made from the descriptions that `help(...)` shows, so it is always up
  to date.
- All functions and methods now have a description, and `help(...)` shows the arguments in a
  more readable way.
- `M.show_hexagons()` shows the hexagons of the foundation of a matroid M. The tutorial
  says more about looking at hexagons.

## 2026.12.31.8

(Versions 2026.12.31.6 and 2026.12.31.7 were drafts that were not published.)

### New

- The slim reflection: `slim_reflection(P)` identifies b and c whenever a + b = 1 and
  a + c = 1, until every unit has at most one partner. The result has the same morphisms
  to fields and to all other slim pastures. `slim_reflection_trace(P)` shows the steps, and
  can prove that there are no morphisms to fields. See also `is_slim` and `is_utc`.
- Symmetries: `matroid_automorphism_group(M)` finds the automorphisms of a matroid,
  `induced_automorphism(M, g)` the automorphism of the foundation that comes from one
  of them, and `foundation_action(M)` the image and the kernel of this homomorphism,
  and the orbits on representations, orientations and rays of the reduced Dressian.
  (`automorphisms(M)` still lists the automorphisms of the foundation.)
- Extensions: `extension_profile(i, q)` tells which representations of a minor extend
  to the whole matroid and in how many ways, and `iter_extensions(i, phi)` finds the
  extensions of one of them.
- `iter_morphisms(P, Q)` gives morphisms one at a time.
- Pastures can be described by their hexagons: `pasture(..., hexagons=[...])`, with a
  pair of elements or all six labels for each hexagon. `P.generator_images` and
  `P.element("a*b^-1")` relate the labels to the result, and `P.is_hexagon(...)` checks
  six labels in a given pasture.
- The labels given to `pasture(...)` are saved by `to_json`.
- Hexagons with common elements: `P.show_hexagons(overlap=True)`,
  `P.show_hexagon_pair(i, j)`, `P.hexagon_incidence_graph()` and `P.hexagon_overlaps()`.

(The two items on hexagons were suggested by Cooper Kofron.)

### Changed

- `nonrepresentability_certificate(M)` finds a second kind of proof, with two relations
  a + b = 1 and a + ab = 1, if no cross-ratio equals 1. So there is now a certificate
  for `r9a_matroid()` and `r9b_matroid()`, where the answer was `None` before. Use
  `method="cross_ratio"` for the old behavior. Certificates have a `kind`, and
  `verify()` checks them.
- `num_morphisms` counts without making a list. It is faster and needs much less
  memory, and it multiplies the numbers for the factors of a tensor product.

### Corrected

- Pictures of hexagons had wrong labels if an element has several partners in the same
  hexagon, for example 1 in the sign hyperfield, where all six labels were 1. This
  concerned the sign hyperfield and six pastures of the Baker-Lorscheid-Zhang appendix
  (F20a, F21e, F21f, F42a, F53b, F63a). Only the pictures were wrong.
- If the generators given to `pasture(...)` had names such as t1 or z1, then the same
  name could be used for another element in the output. Now other names are chosen.
  Conflicting `free_basis_names` are rejected.
- Coordinates and exponents have to be integers. Fractions were silently rounded.
- The package can still be installed after February 18, 2027, when the old way of stating
  the license in `pyproject.toml` will no longer be supported. (Building the package now
  requires setuptools 77 or later, which pip gets by itself.)

## 2026.12.31.5

- The notebooks for the browser and for Colab are now blank, apart from a cell that
  loads the package and short instructions for beginners. The examples that used to
  be there are covered by the quick tour and the tutorial.
- The quick tour, the tutorial and the README link to the blank notebook.

## 2026.12.31.4

- The quick tour begins with simpler examples.
- The tutorial has two new examples and a table for people who know the
  Macaulay2 package.
- Pictures of lattices of flats are as wide as they need to be, so that labels do
  not overlap.

## 2026.12.31.3

- Certificates of nonrepresentability now list the elements that span each
  hyperplane, instead of referring to an unexplained set J.

## 2026.12.31.2

### New

- `identify(M)` recognizes a foundation as a tensor product of known pastures and
  returns an explicit isomorphism.
- `nonrepresentability_certificate(M)` looks for a cross-ratio equal to 1.
- Matroids from gain graphs (`frame_matroid`, `lift_matroid`,
  `dowling_geometry`), spikes with given transversal circuits (`spike`), and
  matrices over ℚ and all finite fields (`matroid_from_matrix`).
- `tutte_polynomial` and `characteristic_polynomial`.
- `ternary_lift` and `wlum_lift`, in addition to `grs_lift`.
- Functions that expect a pasture also accept a matroid or a foundation, and
  functions that expect a finite field accept the number q.
- A [quick tour](https://mbaker386.github.io/foundations/tour/) of the package on one web page.
- The package can be installed with `pip`, and the tests run automatically.

### Faster

- Foundations, by a new method of elimination that needs only Python integers.
  In the browser, the foundation of T_23 went from 6.4 to 0.6 seconds, and that
  of T_29 from more than 8 minutes to 2.4 seconds. `python-flint` is no longer
  used.
- Hyperplanes and flats, computed directly from the bases.
- Dressians: for example, U(2,6) from 1 second to 0.03 seconds, and T_25 from
  44 seconds to 0.2 seconds.
- Morphisms: for example, counting the orientations of the Vámos matroid went from
  9 seconds to 0.2 seconds.

### Corrected

- `grs_lift` had left out two of the five kinds of relations in the definition,
  so it returned the wrong pasture in some cases. For instance, GF(4) is its own
  GRS lift; the old version, and the old tutorial, said that the lift was the
  hexagonal partial field.
- `reduced_dressian(M).verify()` returned `True` for some fans even when cones
  were missing. It now computes the fan a second time, imposing the conditions
  in the opposite order, and compares. (The fans themselves were correct in all
  cases that we compared.)
- `representations(M, q)` often stopped with an error when q was 8, 9, 16, ...,
  because the field was built from a randomly chosen polynomial at each step. The
  polynomial is now fixed, and shown with the matrix.
- `is_positively_oriented` did not allow for a change of all signs, and by default
  sorted the ground set as words (10 before 2).
- `minor_hom` stopped with an error when a coloop was deleted.
- The methods that verify morphisms, representations and chirotopes accepted some
  incorrect objects made by hand, such as a chirotope without any bases.
- Constructors accepted input that does not define a matroid. They now explain
  what is wrong; use `check=False` to skip the check. An incomplete list of
  circuits is also recognized.
- Relations given as text are read more carefully. Before, incomplete relations
  were accepted, for example `"x ="` as x = 1; `"x -- y = 1"` was read as
  x − y = 1; and parentheses after a division sign were ignored, so that
  `"x/(1/x) = 1"` was read as x/x = 1. Now `"x/y*z"` is rejected as ambiguous, and
  so are repeated names of generators.
- Foundations of matroids of rank 0 and 1 stopped with an error, and
  `from_hyperplanes` gave a wrong result for matroids with loops.
- Printed presentations omitted −1 = 1, and could not be read back in some cases.

### Changed

- The generators of a simplified foundation are now cross-ratios wherever
  possible, so presentations are shorter, but **the variables are not the same as
  in earlier versions**. If you have written down a formula in terms of x_1, x_2,
  ..., check it with `describe_variables()`. The labels H0, H1, ... of the
  hyperplanes have not changed.
- Foundations of matroids now carry the information which elements are which
  cross-ratios. So morphisms computed from a foundation that was saved by the
  July version, in the old variables, still give the right representations and
  orientations, and can be composed with morphisms in the new variables. The
  cross-ratios of every matrix and chirotope that is made from a morphism are
  checked.
- `verify()` no longer uses the arguments `samples` and `box`.

All old function names still work.

## 2026.07.07.1

First public version.
