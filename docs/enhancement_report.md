# HYPHAE uniqueness enhancements: implementation and evidence status

## Implemented analysis contracts

| Tier | Capability | Required evidence before a result is emitted |
|---|---|---|
| 1 | Repeat-run domain-set stability and optional logistic model | Independent, reference-anchored BGC calls; observed feature table for modelling |
| 2 | Tool-domain Jaccard matrix and validator ablation | Per-tool domain export; coordinate-linked reference labels and validator matrix |
| 3 | Cross-organism aggregation and threshold optimisation | Versioned organism/accession prediction table with coordinate-linked known labels |
| 4 | Co-expression permutations and orthology/synteny summary | Normalized expression matrix plus BGC gene membership; precomputed orthology/synteny table |
| 5 | Empirical vote calibration and tool comparison | Coordinate-linked labelled vote table; precomputed consensus matches |
| 6 | Optional graph-agent interface and planner gates | Code review/integration decision |
| 7 | PCR-primer candidate framework | Real, unambiguous annotated gene sequence; subsequent specificity screening |

## Current checkpoint status

Tier 1’s implementation was fixture-tested, but no real multi-assembler repeat
calls have been supplied. The existing full-genome summary reports zero Pfam
domains, so it cannot serve as a stability or feature-overlap input. Tiers 2–5
are therefore implemented but intentionally not executed on project data.

No results are interpreted as external validation unless their requisite raw
evidence files are provided. Tool agreement is described as shared feature-space
convergence, not independent biological confirmation. Literature and database
catalogues must be coordinate-linked and versioned before they are used as
labels. No downloaded genomes, RNA-seq datasets, or existing caches/runs were
deleted by these enhancements.

## Reproducible entry points

All scripts have compatibility launchers in `src/enhancements/` and their
implementations in `src/hyphae/enhancements/`. Invoke them with
`PYTHONPATH=src`. The orchestrator accepts an explicit tier and explicit input
files; it stops if an evidence contract is missing.
