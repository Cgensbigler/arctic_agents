# Planner evidence gates

```text
if input is reads:
    ingestion -> assembly -> binning -> taxonomy
    if assembly N50 is known and < 50 kb: record an assembly-quality warning
    if repeat-run domain stability is measured and < 0.80: attach an assembly-stability conflict
else if input is a genome:
    taxonomy -> BGC discovery

BGC discovery -> novelty -> structure -> docking -> literature -> critic -> reporter
```

An absent metric is not a failure and must not be treated as a supporting
vote. Tool agreement measures feature-space convergence unless independent
evidence is supplied.
