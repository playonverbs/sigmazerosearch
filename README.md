# sigmazerosearch

sigmazerosearch is a loose python framework to help perform a particle physics
selection for hyperons using [MicroBooNE] data files. This framework is
designed to let users add their own selection algorithms in a modular fashion,
to let users quickly run selections and see the resultant output to gauge the
effect of cuts, and to factorise out common repeated aspects of stand-alone
[ROOT] macros that may be written to do the same work. This framework takes the
output of the [HyperonProduction] LArSoft module as an input.

## Learning More

[Documentation] is generated using Sphinx from the `docs/` folder and python
docstrings.

Example use-cases (and what aims to be a source of top-down development) of the
framework are listed in the `examples/` directory.

Tests are located in the `test/` directory and are run via `uv run pytest -v`
or `make test`. The test suite currently composes of unit tests only --
purpose-built samples are required for full integration tests and as such
integration tests are not planned.

## Installation

This project is managed by and requires [uv]. The installation process for
users and developers is the same: clone the repository and run a script using
`uv run <path-to-file>`. uv will create an environment and install the relevant
dependencies.

## Caveats

Currently a `Selection` is only intended to be instantiated and run once in a
file, unexpected side-effects may occur when trying to define and use multiple
in the same script.

This library does not implement any wrapping around histogramming and plotting
libraries (`hist` and `matplotlib`), so user scripts must call out to these
manually after running selection steps.

Some memory-usage issues were encountered depending on the number of ntuple
branches read, the size of input files and the particular cut functions
declared. This seems to be an overhead from using `uproot` and awkward arrays.
The following mitigations might help:

- Trim the list of ntuple branches to only read essential ones.
- If a particular cut is an issue and is implemented in a columnar manner,
  re-implementing the function using `numba` can help.


[MicroBooNE]: https://microboone.fnal.gov
[ROOT]: https://root.cern.ch
[HyperonProduction]: https://github.com/playonverbs/HyperonProduction
[Documentation]: https://playonverbs.github.io/sigmazerosearch
[uv]: https://docs.astral.sh/uv
