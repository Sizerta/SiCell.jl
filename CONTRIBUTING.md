# Contributing to SiCell.jl

Thank you for considering a contribution to SiCell.jl. Contributions are welcome from Julia developers, computational biologists, statisticians, and researchers who want to improve single-cell analysis workflows.

You do not need to understand the entire codebase to help. Documentation, small examples, reproducibility checks, and focused tests are valuable contributions.

## Where help is useful

The [roadmap](ROADMAP.md) describes the project's current technical directions. Potential contribution areas include:

- **Good starting points:** improve a tutorial, clarify an API example, add a small synthetic test, or improve an error message.
- **Interoperability:** test data exchange with AnnData/Muon.jl, especially file-based round trips between Julia and Python.
- **Statistics and biological design:** document sample-aware workflows and make assumptions explicit. For example, `get_pseudobulk!` aggregates counts; it does not fit a replicate-aware differential-expression model.
- **Performance and methods:** design reproducible benchmarks or evaluate algorithm behavior on controlled datasets.

These are directions, not promises that every proposal will be implemented. Please discuss substantial changes in an issue before investing in a large pull request.

## Before opening an issue

1. Search the [open and closed issues](https://github.com/Sizerta/SiCell.jl/issues) for a similar report or proposal.
2. Choose the most relevant issue form: bug report, feature request, documentation, or research/benchmark proposal.
3. For bugs, include a minimal reproducible example and the exact error. For method proposals, explain the scientific question, assumptions, and how the result could be evaluated.
4. If you want to work on an existing issue, leave a comment first so others know it is being explored. For substantial work, wait for maintainer feedback before starting a large implementation.

## Reporting bugs

Please include:

- SiCell.jl version (` ] status SiCell` or `] status SiCell`) and Julia version (`versioninfo()`),
- a short description of what happened and what you expected,
- a minimal reproducible example (synthetic data are ideal),
- the full error message and stack trace, when relevant,
- operating system and relevant package versions when they may affect the result.

Please do not attach private, identifiable, or unpublished biological data. Reduce the example to a small synthetic dataset whenever possible.

## Requesting features or proposing methods

Describe the user or scientific problem first. Explain what current SiCell functionality does not cover, what behavior you would expect, and relevant references or comparable implementations. For statistical methods, also describe assumptions, experimental units, and a plan for validation. A proposal does not need to include an implementation.

## Development setup

1. Fork the repository and create a focused branch from `main`.
2. Develop SiCell locally:
   ```julia
   using Pkg
   Pkg.develop(path="/path/to/SiCell.jl")
   Pkg.instantiate()
   ```
3. Run the package test suite:
   ```julia
   using Pkg
   Pkg.test()
   ```
4. Add or update tests for behavior you change. Prefer deterministic synthetic data for unit tests.
5. If you change interoperability, test the relevant conversion paths and document any unsupported AnnData/MuData fields.
6. Update the README or documentation and `CHANGELOG.md` when user-facing behavior changes.
7. Open a focused pull request, link the related issue, explain the change, and include the test command/output.

The CI workflow generates a small H5AD fixture with Python's `anndata` package before running the Julia tests. For local cross-language fixture work, see `test/fixtures/generate_python_h5ad_fixture.py` and the CI workflow.

## Scientific and benchmarking standards

- Distinguish exploratory cell-level marker discovery from condition-level inference across biological replicates.
- Do not treat cells from the same donor or sample as independent biological replicates.
- `get_pseudobulk!` currently aggregates counts by one metadata grouping key; it does not fit a statistical model or calculate condition-level differential-expression statistics.
- Describe centroid alignment as a centroid-based heuristic, not as the Harmony algorithm.
- For benchmarks, report hardware, Julia and dependency versions, dataset dimensions, sparsity, seeds, warm-up, repetitions, timing, and memory measurements. Compare only operations with sufficiently similar behavior, and avoid broad speed claims from a single dataset.

## Pull requests

Small, focused pull requests are easier to review. Please:

- use a descriptive branch and commit message,
- add tests for code changes,
- explain scientific or API choices that are not obvious,
- avoid unrelated formatting changes,
- mention known limitations and follow-up work explicitly.

A maintainer will review contributions as availability allows. A quiet issue does not necessarily mean the proposal is unwelcome; a concise follow-up is reasonable if a discussion has been inactive for a while.

## Community standards

Please be respectful, constructive, and welcoming. SiCell.jl follows the [Contributor Covenant](https://www.contributor-covenant.org/version/2/1/code_of_conduct/) and the repository's [Code of Conduct](CODE_OF_CONDUCT.md).

By contributing, you agree that your contributions will be released under the project's MIT license (see [LICENSE.md](LICENSE.md)).
