"""Reality checks for cultured *Aspergillus fumigatus* BGC detection."""
from __future__ import annotations

import hashlib
import json
from collections import Counter
from dataclasses import asdict, dataclass
from typing import Any

from ..state import BGCClass, RunState


@dataclass(frozen=True)
class ValidationCheck:
    name: str
    status: str  # pass, fail, not_assessed
    observed: Any
    expectation: Any
    rationale: str


class CulturedAfumigatusValidator:
    """Non-predictive checks; none estimate antifungal activity or BGC recall."""
    BGC_RANGE = (20, 100)
    CLASS_DOMAINS = {
        BGCClass.nrps: {"PF00501", "PF01370", "PF00668"},
        BGCClass.t1pks: {"PF00109", "PF00550", "PF02801"},
        BGCClass.pks_nrps_hybrid: {"PF00109", "PF00501", "PF00550", "PF01370", "PF00668", "PF02801"},
    }

    def evaluate(self, state: RunState, *, retry_state: RunState | None = None) -> dict[str, Any]:
        checks = [self._count(state), self._coordinates(state), self._domains(state), self._mibig_evidence(state), self._determinism(state, retry_state)]
        return {
            "validator": "cultured_afumigatus_reality_checks_v2",
            "scope": "cultured A. fumigatus BGC coordinate/domain evidence only; not antifungal prediction",
            "checks": [asdict(check) for check in checks],
            "summary": dict(Counter(check.status for check in checks)),
            "limitations": [
                "Different samples from the same organism naturally may have different BGC counts.",
                "MIBiG/literature matches are class-level unless sequence or GCF evidence establishes identity.",
                "Class-level templates and target-compatibility metadata are not structures, docking, affinity, or antifungal rankings.",
            ],
        }

    def _count(self, state: RunState) -> ValidationCheck:
        n = len(state.bgcs)
        return ValidationCheck("bgc_count_plausibility", "pass" if self.BGC_RANGE[0] <= n <= self.BGC_RANGE[1] else "fail", n, {"broad_range": self.BGC_RANGE}, "Plausibility guardrail only; it is not a completeness or sensitivity estimate.")

    def _coordinates(self, state: RunState) -> ValidationCheck:
        conflicts = []
        by_contig: dict[str, list[Any]] = {}
        for bgc in state.bgcs: by_contig.setdefault(bgc.contig, []).append(bgc)
        for contig, bgcs in by_contig.items():
            ordered = sorted(bgcs, key=lambda b: (b.start, b.end))
            for left, right in zip(ordered, ordered[1:]):
                if right.start < left.end: conflicts.append(f"{contig}:{left.bgc_id}/{right.bgc_id}")
        return ValidationCheck("coordinate_nonoverlap", "pass" if not conflicts else "fail", {"overlaps": conflicts}, 0, "Overlaps require manual review; this check does not judge biology.")

    def _domains(self, state: RunState) -> ValidationCheck:
        mismatches = []
        for bgc in state.bgcs:
            expected = self.CLASS_DOMAINS.get(bgc.bgc_class)
            if expected and not ({d.split('.', 1)[0] for d in bgc.domains} & expected): mismatches.append(bgc.bgc_id)
        return ValidationCheck("class_domain_consistency", "pass" if not mismatches else "fail", {"mismatches": mismatches}, "at least one class-defining Pfam", "Checks detected Pfam annotation against the emitted class label.")

    @staticmethod
    def _mibig_evidence(state: RunState) -> ValidationCheck:
        # Exact MIBiG/GCF identity is only observable when the run retained it.
        gcfs = [g for g in state.gcfs if g.nearest_mibig_id]
        return ValidationCheck("mibig_identity_evidence", "pass" if gcfs else "not_assessed", {"gcf_records_with_mibig_id": len(gcfs)}, "retained MIBiG/GCF identity evidence", "No failure is inferred from absent external reference evidence.")

    @staticmethod
    def _determinism(state: RunState, retry: RunState | None) -> ValidationCheck:
        payload = [{"id": b.bgc_id, "contig": b.contig, "start": b.start, "end": b.end, "class": b.bgc_class.value, "domains": b.domains} for b in state.bgcs]
        digest = hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        if retry is None:
            return ValidationCheck("deterministic_retry_sha256", "not_assessed", {"first_sha256": digest}, "identical retry SHA-256", "Run the same input and configuration again; do not compare different samples.")
        other = [{"id": b.bgc_id, "contig": b.contig, "start": b.start, "end": b.end, "class": b.bgc_class.value, "domains": b.domains} for b in retry.bgcs]
        other_digest = hashlib.sha256(json.dumps(other, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        return ValidationCheck("deterministic_retry_sha256", "pass" if digest == other_digest else "fail", {"first_sha256": digest, "retry_sha256": other_digest}, "identical", "Same input/configuration only.")
