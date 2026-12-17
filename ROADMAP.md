# SiCell.jl roadmap

This document describes the scientific and engineering directions SiCell.jl is exploring. It is a living guide, not a release schedule or a promise that every item will be implemented. Priorities may change as users, contributors, and maintainers discuss what is most useful.

## Project direction

SiCell.jl aims to provide a capable, Julia-native environment for single-cell RNA-seq analysis while remaining interoperable with established data formats and workflows. The goal is not to clone Scanpy API-for-API. The project should offer transparent methods, careful statistical framing, reproducible results, and practical exchange with the wider single-cell ecosystem.

## Existing foundations

The repository already includes:

- Core single-cell workflows for quality control, normalization, feature selection, dimensionality reduction, graph construction, clustering, visualization, and marker discovery.
- Diffusion-based trajectory analysis and the Trajectory Uncertainty Framework metrics (TES, TDS, and LPS).
- Pseudobulk **count aggregation** through `get_pseudobulk!` (not a replicate-aware differential-expression model).
- Batch workflows including BBKNN and a centroid-based alignment heuristic. The latter is not the Harmony algorithm.
- An optional Muon.jl extension for converting between SiCell's native object and AnnData.
- Julia tests for in-memory AnnData conversion and a CI-generated Python `anndata` H5AD fixture for testing Python-to-Julia input.
- A synthetic scaling benchmark script and recorded synthetic benchmark outputs.

## Near-term directions

### 1. Bidirectional AnnData interoperability

Complete the file-based round-trip story: create an H5AD file from SiCell/Muon.jl, reopen it with Python's `anndata`, and verify values and annotations. Expand coverage for sparse matrices, names, layers, embeddings, pairwise annotations, and unstructured metadata. Keep the optional Muon dependency optional for core SiCell users.

### 2. Cross-language tutorials

Provide a small, reproducible Python → Julia → Python walkthrough. Show how to select raw counts when `adata.X` is normalized, import with `SiCell.from_anndata`, run a short SiCell workflow, export with `SiCell.to_anndata`, and validate the result in Python. Use a small synthetic or openly distributable dataset; do not commit large or restricted data.

### 3. Replicate-aware pseudobulk guidance

Build on `get_pseudobulk!` with a worked example that aggregates at the biological-sample level (and, where appropriate, cell type) and then uses a documented sample-level statistical workflow. Make the experimental unit explicit and explain why cells from one donor are not independent biological replicates. Keep the boundary clear: aggregation is implemented; downstream replicate-aware inference is a separate step unless a model is deliberately added and validated.

### 4. Reproducible cross-framework benchmarks

Extend the existing synthetic scaling work with a transparent comparison of selected SiCell and Scanpy operations. Compare only reasonably equivalent tasks, use the same input data and hardware where possible, record software versions and seeds, include warm-up and repeated measurements, and report both runtime and memory. The aim is to characterize trade-offs, not to manufacture a universal performance ranking.

### 5. Scientific evaluation of centroid alignment

Evaluate the centroid-based alignment heuristic on controlled datasets with known batch effects and biological structure. Examine both batch mixing and preservation of cell-type or condition-associated structure, compare with uncorrected embeddings and BBKNN where appropriate, and document failure modes and parameter sensitivity. Do not describe the method as Harmony.

## Ways to contribute

- **Documentation / good first contribution:** improve examples, explain a workflow, or add the cross-language tutorial.
- **Testing / interoperability:** add Python-side validation of SiCell-exported H5AD files or cover a clearly identified edge case.
- **Scientific contribution:** design a controlled evaluation, benchmark protocol, or replicate-aware example with explicit assumptions.
- **Engineering contribution:** improve performance, memory use, error handling, or API consistency with tests.

Please check the [issue tracker](https://github.com/Sizerta/SiCell.jl/issues) before starting work. If an idea is not represented yet, open an issue to discuss its scope. The roadmap should evolve with real user needs and contributor capacity.
