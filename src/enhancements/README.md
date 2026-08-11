# Hyphae enhancement scripts

Tier 1 is an evidence-gated checkpoint.  It requires a CSV of actual,
independently retained BGC calls with these columns:

`run_id,assembler,tool,bgc_id,contig,start,end,domain_set`

`domain_set` is either a JSON string list or a semicolon-separated list of
Pfam accessions.  A summary report, a list of BGC counts, or a run with zero
domain annotations cannot estimate domain stability.

Run it from the repository root:

```bash
PYTHONPATH=src python -m hyphae.enhancements.run_enhancements --tier 1 --calls path/to/raw_repeat_calls.csv
```

To fit the optional model, supply a separately observed feature table with
`GC_content,Domain_count,Gene_count,Repeat_density,Synteny_conservation_score,Stability_Score`.
The model is not fitted if all supplied calls have the same label.  Cleanup is
dry-run by default and only accepts explicit generated-file paths.

