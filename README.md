# Hyphae

Hyphae is an **orchestrated, modular** workflow for auditable biosynthetic
gene-cluster (BGC) discovery from fungal sequencing inputs. It records
coordinates, domain annotations, tool provenance, and limitations so results
can support experimental triage.

It does **not** establish a BGC's product identity, antifungal activity,
binding affinity, or clinical relevance. Absent evidence is recorded as
unknown or deferred; it is never filled with synthetic chemistry or benchmark
results.

## What the repository contains

- A typed run state, artifact store, provenance index, budget ledger, and
  deterministic/replay-aware execution path.
- An 11-stage default plan: ingestion, assembly, binning, taxonomy, BGC
  discovery, novelty metadata, structure evidence handling, docking/descriptor
  handling, literature, critic, and reporting.
- HMMER/domain-based BGC evidence as the dependable local baseline.
- Optional integrations and analysis utilities for antiSMASH-like results,
  repeat-run stability, tool-feature dependence, orthology/synteny inputs,
  transcriptomics inputs, sensitivity studies, and negative-region evaluation.
- Strict provenance and honesty guards: class-level structural metadata is not
  emitted as a molecule, and descriptor metadata is not reported as docking.

The plan is sequential and dependency-driven. “Agent” in source names means a
module with a declared state contract; Hyphae does not use autonomous agent
negotiation.

## Status and scientific scope

| Area | Current behavior |
|---|---|
| BGC discovery | Produces coordinate/domain-supported candidates when required local tools and input artifacts are available. |
| Tool consensus | Represents feature-space convergence; it is not an independent accuracy estimate. |
| Novelty | Within-run architecture-rarity metadata is exploratory, not calibrated novelty probability. |
| Structure | Retains externally evidenced structures only. Class/Pfam fallback records have no query-BGC SMILES. |
| Docking | Real docking requires a real structure and configured docking tool. Otherwise outputs are deferred or explicitly descriptor-only. |
| Literature | Separates exact local/cache records from class-level background references. Background literature does not validate a product. |
| Enhanced validators | Require supplied repeat assemblies, orthology/synteny, repeat/TE, expression, or curated-label data. They do not download or invent those data. |

Reference runs and files in `results/` are audit artifacts, not claims of
sensitivity, specificity, product identity, or antifungal activity.

## Requirements

This checkout has no Python packaging manifest. Run from the repository root
with `PYTHONPATH=src`.

Core Python dependencies used by the CLI are:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install pydantic typer PyYAML rich duckdb pytest
export PYTHONPATH="$PWD/src"
```

Some optional analyses also require `numpy` or `scikit-learn`; chemistry
descriptors require RDKit; external stages require their respective command
line tools and databases. Check the local registry rather than assuming any
tool is installed:

```bash
python -m hyphae.cli tools
```

## Quick start

Create an intent file, for example `intent.json`:

```json
{
  "target_pathogen": "aspergillus_fumigatus",
  "ecosystem": "cultured_isolate",
  "sample_sources": [
    {
      "kind": "local_fastq",
      "identifier": "sample_001",
      "paired": true,
      "metadata": {"paths": ["/absolute/path/read_1.fastq.gz", "/absolute/path/read_2.fastq.gz"]}
    }
  ],
  "deterministic": true,
  "notes": "Coordinate/domain discovery and audit only."
}
```

Initialize a work directory and run:

```bash
PYTHONPATH=src python -m hyphae.cli init work/sample_001 intent.json
PYTHONPATH=src python -m hyphae.cli run --workdir work/sample_001 --deterministic \
  --manifest-path work/sample_001/replay_manifest.json
```

The run continues past unavailable optional tools with a recorded failure or
deferred rationale. Inspect the output before interpreting any stage:

```bash
PYTHONPATH=src python -m hyphae.cli artifacts --workdir work/sample_001
PYTHONPATH=src python -m hyphae.cli bench --workdir work/sample_001 \
  --out work/sample_001/benchmark_report.md
```

Use `--planner openai` only when configured for it. Deterministic mode rejects
the OpenAI planner to preserve replayability.

## Run outputs

Each work directory may contain:

```text
work/sample_001/
├── intent.json
├── run_state.json              # typed final state
├── provenance.duckdb           # artifacts and rationale links
├── artifacts/                  # content-addressed retained evidence
├── report/
│   ├── summary.md
│   ├── run_card.json
│   ├── whitepaper.md           # when reporter inputs permit it
│   ├── per_bgc/                # dossiers when generated
│   └── rationale_audit.txt
└── replay_manifest.json        # optional deterministic replay manifest
```

Exact files depend on which stages have usable inputs and tools. A missing
structure, docking result, literature link, or benchmark result is not an
error by itself and must not be converted into a positive claim.

## Pipeline stages

1. **Ingestion** — validates declared sample sources and records artifacts.
2. **Assembly** — invokes configured assembler support when available.
3. **Binning** — appropriate for metagenomic assemblies; cultured isolates may
   defer this stage.
4. **Taxonomy** — records available lineage evidence; BUSCO is not a species
   identifier on its own.
5. **BGC discovery** — HMMER/domain baseline plus configured external results.
6. **Novelty assessment** — descriptive architecture/GCF metadata only.
7. **Structure inference** — externally evidenced or explicitly deferred.
8. **Docking** — real docking only with qualified inputs; descriptor fallback
   is not a binding-affinity prediction.
9. **Literature** — exact/cached records separated from class-level context.
10. **Critic** — checks provenance and limitation labeling.
11. **Reporter** — creates audit-oriented reports, subject to evidence gates.

## Enhancement and validation utilities

Modules under `src/hyphae/enhancements/`, `analysis/`, `validation/`, and
`evals/` consume explicit input tables. For example:

```bash
# Repeat-run BGC calls: run_id, assembler, tool, bgc_id, contig, start, end, domain_set
PYTHONPATH=src python src/enhancements/run_enhancements.py --tier 1 \
  --calls path/to/raw_repeat_calls.csv

# Measured per-tool domain usage: tool,domain
PYTHONPATH=src python src/enhancements/quantify_tool_dependence.py \
  --features path/to/tool_domains.csv
```

The following modules require real evidence supplied by the user or a prior
pipeline run: multi-run stability, confidence calibration, k-mer rarity,
synteny/GC, domain topology, TE boundaries, transcriptomics, codon bias,
negative-region specificity, PCA novelty, and meta-learning. Their outputs are
descriptive or evaluative only within the supplied dataset.

`config/hyphae_config_schema.yaml` documents current configurable validator,
convergence, assembly, Bayesian-prioritization, and reporting settings. The
Bayesian prioritizer is opt-in and schedules expected information gain; it is
not a quality validator.

## Testing

```bash
# Existing fast honesty tests
PYTHONPATH=src pytest -q tests

# New validator contract test
PYTHONPATH=src pytest -q src/hyphae/validation/test_new_validators.py

# Syntax check
python -m compileall -q src tests
```

Tests do not download SRA data or invoke antiSMASH, BLAST, Repbase, GEO, or
other external services unless a separate integration workflow is explicitly
configured.

## Reproducibility and data handling

- Set `deterministic: true` and retain the manifest, input hashes, artifact
  store, tool versions, and configuration.
- Determinism applies to a retained input/tool environment; it does not prove
  cross-assembler, cross-platform, or biological reproducibility.
- Do not delete raw artifacts needed for audit or reruns. Enhancement cleanup
  utilities only delete explicitly named generated files larger than 100 MiB
  and default to dry-run mode.
- Treat database/API cache entries as versioned evidence, not ground truth.

## Limitations

Hyphae is suitable for **experimental triage, audit, and hypothesis
generation**. It is not suitable for predicting antifungal activity,
experimental structures, binding affinities, clinical efficacy, sensitivity,
specificity, or false-positive rates without independent, retained validation
data. Confirm product identity and activity with appropriate sequencing,
MS/NMR, expression, and microbiology experiments.

## License

MIT. See repository history for applicable third-party tool and database
licenses.
