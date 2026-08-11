## 2.13 Hyperparameter selection and cross-validation
All thresholds are predeclared or selected on training organisms and evaluated on disjoint organisms. No convergence-derived label is used as a meta-learner target.

## 2.14 Computational complexity and runtime
Pairwise comparisons are O(n²) per BGC call set; external BLAST/orthology and assembly dominate runtime. Cloud cost estimates must be reported from actual runs.

## 2.15 Configuration and modularity
Validators are independently switchable. Defaults are conservative metadata settings; unavailable evidence is recorded as unknown, not negative evidence.
