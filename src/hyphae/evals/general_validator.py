"""Organism-agnostic BGC reality checks."""
from __future__ import annotations
from ..state import RunState


class GeneralValidator:
    def evaluate(self, state: RunState) -> dict:
        return {"checks": [
            {"name": "bgc_count_sanity", "status": "pass" if state.bgcs else "fail", "observed": len(state.bgcs), "rationale": "At least one coordinate-backed BGC is required."},
            {"name": "coordinates_valid", "status": "pass" if all(b.start < b.end for b in state.bgcs) else "fail", "observed": len(state.bgcs), "rationale": "Every BGC start must precede its end."},
            {"name": "domains_present", "status": "pass" if all(b.domains for b in state.bgcs) else "fail", "observed": sum(bool(b.domains) for b in state.bgcs), "rationale": "Every BGC must retain domain evidence."},
        ]}
