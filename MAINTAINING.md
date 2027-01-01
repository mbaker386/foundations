# Notes for the maintainer

## Releasing a new version

1. Replace the changed files on GitHub: *Add file → Upload files*, drag them in,
   and commit to `main`. Folders can be dragged in too. On a Mac, press
   Cmd+Shift+. in the Finder to see the hidden folder `.github`.
2. GitHub then runs the tests and, if they all pass, rebuilds the website. This
   takes a few minutes; the *Actions* tab shows the progress.
3. A red cross in the *Actions* tab means that something failed. Click on it to
   see which test. The website then stays as it was before, but the file
   `foundation.py` in the repository, which Colab and `pip` use, is already the
   new one. So correct the problem or restore the old file soon.

When the version changes, update `__version__` in `foundation.py`, the version
and date in `CITATION.cff`, and `CHANGELOG.md`.

To run the tests on your own computer: `python3 tests/run_all.py`.

## What is where

| file | purpose |
|---|---|
| `foundation.py` | the package |
| `FOUNDATION_TUTORIAL.md` | the tutorial; its examples are checked by the tests |
| `content/blank/matroids.ipynb` | the blank notebook that opens in the browser |
| `content/intro.ipynb` | tells people who follow an old link where the blank notebook is |
| `tour/` | makes the page [A quick tour](https://mbaker386.github.io/foundations/tour/); the examples are in `make_tour.py`, the design in `template.html`. `make_reference.py` makes the page [Reference](https://mbaker386.github.io/foundations/tour/reference.html) from the descriptions in `foundation.py`; a new function has to be added to its list of topics |
| `notebooks/foundations_colab.ipynb` | the blank notebook for Colab |
| `tests/` | the tests, and the Macaulay2 data they are compared with; new test files have to be listed in `run_all.py` |
| `.github/workflows/deploy.yml` | instructions for GitHub: test, build, publish |
| `requirements.txt` | versions of the tools that build the website |
| `pyproject.toml` | makes `pip install` work |
| `CITATION.cff` | makes the button "Cite this repository" appear |

## First-time setup (already done)

In *Settings → Pages*, the source must be "GitHub Actions".
