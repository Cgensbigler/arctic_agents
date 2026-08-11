"""Conservative cultured-*Candida albicans* reality checks."""
from __future__ import annotations
from collections import Counter
from ..state import RunState


class CulturedCandidaValidator:
    def evaluate(self, state: RunState) -> dict:
        classes = Counter(b.bgc_class.value for b in state.bgcs)
        return {"checks": [
            {"name": "bgc_count_plausibility_candida", "status": "pass" if 1 <= len(state.bgcs) <= 80 else "fail", "observed": len(state.bgcs), "threshold": "1-80", "rationale": "Broad plausibility guardrail, not a completeness claim."},
            {"name": "candida_class_distribution", "status": "pass" if classes else "fail", "observed": dict(classes), "rationale": "Observed classes only; regulatory/resistance genes are not BGC product classes."},
        ]}
