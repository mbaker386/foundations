# foundations

A Python package for **foundations of matroids**, pastures, and matroid
representations, in the sense of Baker and Lorscheid.

**[Take the quick tour](https://mbaker386.github.io/foundations/tour/)**: a single page with examples that
you can change and run in your browser. No installation, no account.

**[Open a blank notebook](https://mbaker386.github.io/foundations/notebooks/index.html?path=blank/matroids.ipynb)**
to try your own examples, also in your browser. It begins with short instructions for people who
have never used a notebook.

```python
>>> import foundation as fd
>>> print(fd.foundation(fd.nonfano_matroid()))
F_1^±(x) / < x + x - 1 >
>>> print(fd.identify(fd.oxley_R8()))
Foundation(R8) ≅ D ⊗ D
>>> len(fd.representations(fd.pappus_matroid(), 8))       # rescaling classes over GF(8)
18
>>> print(fd.nonrepresentability_certificate(fd.vamos_matroid()))
Vamos is not representable over any field.
Certificate: the cross-ratio [6, 7; 0, 2]_{4, 5} equals 1 in the foundation,
and 1 + v = 1 holds there for the unit v = x_20. In a field this would force v = 0.
...
```

The foundation of a matroid M is an algebraic object, given by generators and
relations, which controls the representations of M over all fields, partial
fields and hyperfields at the same time. For example, it decides over which
finite fields M is representable, whether M is orientable, and what the
Dressian of M looks like.

## What it can do

- Compute the foundation of a matroid, express its generators as cross-ratios,
  and draw its hexagons.
- Recognize foundations as tensor products of known pastures, with an explicit
  isomorphism.
- Find all representations over a finite field, and all orientations, up to
  rescaling.
- Prove that certain matroids are not representable over any field, by finding
  relations between cross-ratios that are impossible in a field.
- Find out which representations of a minor extend to the whole matroid.
- Compute the automorphism group of a matroid, and its orbits on representations,
  orientations and rays of the Dressian.
- Compute morphisms, isomorphisms, tensor products, products, universal rings
  and lifts of pastures, and the slim reflection, a quotient with the same
  morphisms to fields.
- Compute reduced Dressians as polyhedral fans.
- Construct matroids from bases, circuits, hyperplanes, graphs, gain graphs, or
  matrices over ℚ and GF(q). The named matroids in the appendix of Oxley's book
  and the pastures in the appendix of Baker–Lorscheid–Zhang are built in.

All computations are exact. In a notebook the results are typeset.

## How to run it

**In the browser.** Open the
[blank notebook](https://mbaker386.github.io/foundations/notebooks/index.html?path=blank/matroids.ipynb)
and follow the instructions there. Python runs inside the page. Loading the
package takes a few seconds.

**In Google Colab.** Open the
[blank Colab notebook](https://colab.research.google.com/github/mbaker386/foundations/blob/main/notebooks/foundations_colab.ipynb).
Its first cell fetches the current version. You need a Google account.

**On your computer.** You need Python 3.10 or later.

```bash
pip install https://github.com/mbaker386/foundations/archive/refs/heads/main.zip
```

This also installs [sympy](https://www.sympy.org), the only dependency.
Alternatively, the package is the single file
[foundation.py](https://raw.githubusercontent.com/mbaker386/foundations/main/foundation.py),
which you can put next to your own files.

## Learning more

The **[tutorial](FOUNDATION_TUTORIAL.md)** explains the package, with examples and
exercises. The **[reference](https://mbaker386.github.io/foundations/tour/reference.html)**
lists all functions by topic. In Python, `help(fd.identify)` and so on show the same
descriptions. Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

## Correctness

The code is tested automatically before each update of the website. The tests
compare foundations and morphism counts with the
[Macaulay2 package](https://arxiv.org/abs/2307.14275) of Chen and Zhang, compare
two different presentations of the foundation with each other, and compare the
number of representations of random small matroids with a search through all
matrices. If you find an error, please open an
[issue](https://github.com/mbaker386/foundations/issues).

## References

- M. Baker and O. Lorscheid,
  [Foundations of matroids, Part 1: Matroids without large uniform minors](https://arxiv.org/abs/2008.00014)
- M. Baker, O. Lorscheid and T. Zhang,
  [Foundations of matroids, Part 2: Further theory, examples, and computational methods](https://arxiv.org/abs/2310.19952)
- M. Baker, T. Jin and O. Lorscheid,
  [A modern perspective on Tutte's homotopy theorem](https://arxiv.org/abs/2601.02582),
  whose presentation of the foundation is used here
- M. Baker and O. Lorscheid,
  [Lift theorems for representations of matroids over pastures](https://arxiv.org/abs/2107.00981)
- J. Chen and T. Zhang,
  [Representing matroids via pasture morphisms](https://arxiv.org/abs/2307.14275),
  whose algorithm for morphisms is used here

To cite the package, use the button "Cite this repository" on GitHub
(or [CITATION.cff](CITATION.cff)). The license is MIT.
