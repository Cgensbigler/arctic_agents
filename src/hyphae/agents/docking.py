"""Physicochemical descriptor export; not molecular docking in typed runs."""

from __future__ import annotations

import re
import subprocess
import tempfile
from pathlib import Path
from typing import TYPE_CHECKING, Any

from ..ids import new_rationale_id
from ..state import DockingResult, Rationale, RunState, RunStatePatch
from ..tools.base import ToolUnavailable
from .base import Agent, AgentContext
from ..guard import validate_output
from .docking_caveats import DockingCaveatRegistry

if TYPE_CHECKING:
    from ..runtime.deterministic_executor import Manifest


class TargetDockingAgent(Agent):
    """Export descriptors only where an input structure is BGC-specific.

    ``name`` remains ``docking`` for state/DAG compatibility.  The typed
    implementation does not calculate poses or binding affinities.
    """

    name = "docking"
    reads = ("structures", "intent")
    writes = ("docking",)
    tools = ("docking.vina",)

    TARGET_CLASSES = ("sordarin_EF_Tu", "ergosterol", "beta_glucan_synthase")

    @validate_output
    def step(self, state: RunState, ctx: AgentContext) -> RunStatePatch:
        docking: dict[str, list[DockingResult]] = {}
        rationales: list[Rationale] = []
        uninformative: dict[str, list[DockingResult]] = {}
        structure_count = sum(len(items) for items in state.structures.values())
        if structure_count == 0:
            rationale = ctx.make_rationale(
                self.name,
                "Docking deferred: no structure records were available.",
            )
            rationale.accepted = False
            rationales.append(rationale)
            ctx.record(rationales=rationales)
            return RunStatePatch(rationales=rationales)
        for bgc_id, structures in state.structures.items():
            # Class and Pfam templates are not BGC-specific chemical
            # structures.  Keeping them out of primary output prevents 3xN
            # copies of identical descriptor records from masquerading as
            # independent docking evidence.
            usable_structures = [s for s in structures if s.smiles]
            if not usable_structures:
                rationale = ctx.make_rationale(self.name, f"Docking deferred for {bgc_id}: no usable SMILES structure was available.")
                rationale.accepted = False
                rationales.append(rationale)
                docking[bgc_id] = []
                continue
            for structure in usable_structures:
                bgc = next((item for item in state.bgcs if item.bgc_id == structure.bgc_id), None)
                evidence = [bgc.gbk_artifact_id] if bgc and bgc.gbk_artifact_id in {a.artifact_id for a in state.artifacts} else []
                properties = self._properties(structure.smiles)
                for target in self.TARGET_CLASSES:
                    result = DockingResult(structure_id=structure.structure_id, structure_confidence_source=structure.confidence_source, target_name=target, target_pdb_id=None, score=None, method="physicochemical_descriptors", descriptors=properties, caveat=DockingCaveatRegistry.get_caveat(structure.confidence_source, "physicochemical_descriptors"))
                    docking.setdefault(bgc_id, []).append(result)
                rationales.append(ctx.make_rationale(self.name, f"Descriptor metadata exported for {structure.structure_id} from {structure.confidence_source}; AutoDock Vina is not implemented in this typed stage. These descriptors are not binding affinities or BGC ranks.", evidence))
        ctx.record(rationales=rationales)
        # Class metadata never enters ``state.structures``. Record its
        # exclusion explicitly so an empty primary result is interpretable.
        uninformative = {bgc_id: [] for bgc_id in state.structures_uninformative}
        informative = sum(len(results) for results in docking.values())
        skipped = len(uninformative)
        rationales.append(ctx.make_rationale(self.name, f"Descriptor-metadata summary: {informative} BGC-specific record(s) in primary output; {skipped} BGC(s) segregated as uninformative template inputs. No molecular docking was run."))
        patch = RunStatePatch(docking=docking or None, docking_uninformative=uninformative or None, rationales=rationales or None)
        self.validate_patch(patch)
        return patch


    @staticmethod
    def _properties(smiles: str) -> dict[str, float]:
        try:
            from rdkit import Chem
            from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
            molecule = Chem.MolFromSmiles(smiles)
            if molecule is not None:
                return {"mw": Descriptors.MolWt(molecule), "logp": Crippen.MolLogP(molecule), "tpsa": rdMolDescriptors.CalcTPSA(molecule), "hba": float(Descriptors.NumHAcceptors(molecule)), "hbd": float(Descriptors.NumHDonors(molecule)), "rotors": float(Descriptors.NumRotatableBonds(molecule))}
        except ImportError:
            pass
        # Offline fallback for the four fixed class templates. It is not a
        # general cheminformatics parser and therefore remains traceable.
        weights = {"C": 12.011, "N": 14.007, "O": 15.999, "S": 32.06, "P": 30.974, "F": 18.998, "Cl": 35.45, "Br": 79.904, "I": 126.904}
        atoms = re.findall(r"Cl|Br|[CNOSPFI]", smiles)
        hba = float(sum(atom in {"N", "O", "S", "P"} for atom in atoms))
        hbd = float(smiles.count("N") + smiles.count("O") - smiles.count("=O"))
        return {"mw": sum(weights[atom] for atom in atoms), "logp": max(0.0, atoms.count("C") * 0.54 - hba * 0.30), "tpsa": hba * 17.0 + max(0.0, hbd - 1) * 3.0, "hba": hba, "hbd": max(0.0, hbd), "rotors": float(smiles.count("-") + max(0, atoms.count("C") - 3) // 4)}

    def dock(
        self,
        manifest: Manifest,
        target_pack: dict[str, Any],
        use_vina: bool = False,
        vina_bin: str = "vina",
    ) -> Manifest:
        """Dock structures with Vina only; no heuristic ranking is emitted."""
        if not use_vina:
            raise RuntimeError(
                "Real docking requires use_vina=True. Install AutoDock Vina and provide receptor_path "
                "for every target; heuristic docking is disabled."
            )
        structures = manifest.final_state.get("structures", [])
        docking = manifest.final_state.setdefault("docking", [])
        if not isinstance(docking, list):
            docking = []
            manifest.final_state["docking"] = docking
        targets = self._flatten_target_pack(target_pack)
        accepted: list[dict[str, Any]] = []
        rejected = 0
        for structure in structures:
            record = self._record(structure)
            if self._logp(record["smiles"]) > 5 or self._molecular_weight(record["smiles"]) > 600:
                rejected += 1
                continue
            for target, target_data in targets.items():
                score, source = self._score_structure(record["smiles"], target_data, vina_bin)
                accepted.append({
                    "compound_id": record["id"],
                    "target": target,
                    "vina_score": score,
                    "source": source,
                })
        accepted.sort(key=lambda result: (result["vina_score"], result["compound_id"], result["target"]))
        for rank, result in enumerate(accepted, start=1):
            result["rank"] = rank
            docking.append(result)
        top_target = accepted[0]["target"] if accepted else "none"
        claim = (
            f"Docked {len(structures) - rejected} candidates against {len(targets)} targets; "
            f"top rank for {top_target} = {accepted[0]['vina_score'] if accepted else 'n/a'} "
            "(docking is ranking, not validation)."
        )
        rationale = Rationale(
            rationale_id=new_rationale_id("target_docking", claim, deterministic=True),
            producer_agent="target_docking",
            claim=claim,
        )
        manifest.rationales.append(rationale)
        for result in docking[-len(accepted):] if accepted else []:
            result["rationale_id"] = rationale.rationale_id
        return manifest

    @staticmethod
    def _flatten_target_pack(target_pack: dict[str, Any]) -> dict[str, dict[str, Any]]:
        """Flatten ``{pathogen: {target: metadata}}`` target packs."""
        return {
            f"{pathogen}/{target}": data if isinstance(data, dict) else {}
            for pathogen, targets in target_pack.items()
            if isinstance(targets, dict)
            for target, data in targets.items()
        }

    def _score_structure(
        self, smiles: str, target_data: dict[str, Any], vina_bin: str
    ) -> tuple[float, str]:
        receptor = Path(str(target_data.get("receptor_path", "")))
        if not receptor.is_file():
            raise FileNotFoundError("Target receptor_path is required and must reference a Vina-ready receptor file")
        ligand_path = self._smiles_to_pdb(smiles)
        if ligand_path is None:
            raise RuntimeError("RDKit could not convert SMILES; install RDKit and provide a valid structure")
        try:
            result = subprocess.run(
                [vina_bin, "--ligand", str(ligand_path), "--receptor", str(receptor), "--exhaustiveness", "8"],
                capture_output=True,
                text=True,
                timeout=60,
                check=False,
            )
            score = self._parse_vina_affinity(result.stdout) if result.returncode == 0 else None
            if score is None:
                raise RuntimeError(f"Vina failed to return an affinity: {result.stderr[-500:]}")
            return score, "vina"
        except Exception as exc:
            raise RuntimeError(f"Vina docking failed: {exc}") from exc
        finally:
            ligand_path.unlink(missing_ok=True)

    @staticmethod
    def _smiles_to_pdb(smiles: str) -> Path | None:
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem

            molecule = Chem.MolFromSmiles(smiles)
            if molecule is None:
                return None
            molecule = Chem.AddHs(molecule)
            AllChem.EmbedMolecule(molecule, randomSeed=42)
            with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as handle:
                path = Path(handle.name)
            Chem.MolToPDBFile(molecule, str(path))
            return path
        except Exception:
            return None

    @staticmethod
    def _parse_vina_affinity(stdout: str) -> float | None:
        match = re.search(r"(?:Affinity:|^\s*1\s+)(-?\d+(?:\.\d+)?)", stdout, re.MULTILINE)
        return float(match.group(1)) if match else None

    @staticmethod
    def _record(structure: Any) -> dict[str, str]:
        if hasattr(structure, "model_dump"):
            structure = structure.model_dump()
        if not isinstance(structure, dict):
            structure = {"structure_id": str(structure), "smiles": ""}
        return {
            "id": str(structure.get("structure_id", structure.get("id", "unknown_structure"))),
            "smiles": str(structure.get("smiles", "")),
        }

    @staticmethod
    def _molecular_weight(smiles: str) -> float:
        weights = {"C": 12.01, "N": 14.01, "O": 16.0, "S": 32.06, "P": 30.97, "F": 19.0, "Cl": 35.45, "Br": 79.9, "I": 126.9}
        tokens = re.findall(r"Cl|Br|[CNOSPFI]", smiles)
        return sum(weights[token] for token in tokens)

    @staticmethod
    def _logp(smiles: str) -> float:
        carbons = len(re.findall("C|c", smiles))
        heteroatoms = len(re.findall("N|O|S|P", smiles))
        return max(0.0, carbons * 0.54 - heteroatoms * 0.3)
