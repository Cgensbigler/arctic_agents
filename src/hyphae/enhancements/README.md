# HYPHAE Enhancement Framework: Input Contract & Usage

## Overview
The enhancement framework provides 7 tiers of evidence-gated validation and calibration for BGC predictions. Each tier requires specific input data and performs explicit validation before execution.

## Tier 1: Assembly Reproducibility
**File**: `assembly_reproducibility.py`
**Requires**: Repeated assembly calls (raw antiSMASH/DeepBGC/GECCO output from 2+ independent runs)
**Input**: CSV with genome_id, run_id, tool, bgc_start, bgc_end, domains, product_class
**Output**: domain_stability.csv, stability_model.pkl (conditional)
**Checkpoint**: Refuses without both stable AND unstable examples

## Tier 2: Tool Dependence & Ablation
**Files**: `quantify_tool_dependence.py`, `validator_ablation.py`
**Requires**: Per-tool domain exports
**Input**: CSV with bgc_id, tool, domains_detected, confidence_score
**Output**: tool_dependence.json, ablation_results.csv
**Checkpoint**: Acknowledges Pfam is shared feature space

## Tier 3: Multi-Organism Calibration
**Files**: `multi_organism_calibration.py`, `calibrate_thresholds.py`
**Requires**: Versioned organism predictions with coordinate links and labels
**Input**: CSV with organism, genome_version, bgc_id, start, end, validator_votes, label
**Output**: threshold_calibration.json, organism_summaries.csv
**Checkpoint**: Refuses accuracy claims without labels; computes sensitivity only

## Tier 4: Transcriptomics & Synteny
**Files**: `transcriptomics_validation.py`, `synteny_validation.py`
**Requires**: RNA-seq expression + orthology (optional)
**Input**: Expression: gene_id, bgc_membership, expression_level, condition
**Output**: transcriptomics_results.json, synteny_comparison.csv
**Checkpoint**: Refuses p-values without real data

## Tier 5: Empirical Calibration
**Files**: `final_calibration.py`, `tool_comparison.py`
**Requires**: Labeled vote data
**Input**: CSV with bgc_id, validator_votes, label
**Output**: calibration_summary.json, tool_comparison.csv
**Checkpoint**: Wilson intervals only on observed data

## Tier 6: Graph Agent Interface
**File**: `agent_base.py`
**Requires**: None (executable standalone)
**Output**: Dynamic execution plan

## Tier 7: PCR Primer Design
**File**: `pcr_primer_designer.py`
**Requires**: None (optional BGC sequences)
**Output**: primer_designs.fasta, design_report.txt

## Running the Framework
Single tier:
  PYTHONPATH=src python src/hyphae/enhancements/run_enhancements.py --tier 1 --calls repeat_calls.csv

All tiers:
  PYTHONPATH=src python src/hyphae/enhancements/run_enhancements.py --tier all --input inputs/

## No Fabricated Benchmarks
Framework refuses to:
- Emit p-values without real data
- Fit stability models with only one class
- Claim accuracy without labels
- Run tiers without evidence inputs
- Delete files without explicit confirmation

All outputs: sensitivity, correlation, descriptive statistics only.
