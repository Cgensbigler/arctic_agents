"""Modular caveat lookup table for docking results."""


class DockingCaveatRegistry:
    """Maps (structure_source, docking_method) → caveat string."""

    CAVEAT_TABLE = {
        ("esm2", "autodock_vina"): (
            "Docking based on ESM-2 predicted structure (pLDDT included). "
            "AutoDock Vina binding affinity prediction. "
            "Suitable for prioritization with confidence."
        ),
        ("esm2", "physicochemical_descriptors"): (
            "Vina unavailable; physicochemical descriptors on ESM-2 structure. "
            "Not a binding affinity prediction."
        ),
        ("swiss_model", "autodock_vina"): (
            "Docking based on SWISS-MODEL threaded structure (template identity <90%). "
            "May not capture novel folds. Vina binding affinity."
        ),
        ("pfam_domain_template", "autodock_vina"): (
            "Docking based on domain-informed composite SMILES. "
            "Results reflect domain composition, not protein fold. "
            "Within-class discrimination not expected."
        ),
        ("bgc_class_template", "autodock_vina"): (
            "Docking based on class-level template SMILES. "
            "All BGCs in this class have identical molecular properties. "
            "No within-class discrimination possible. Use for triage only."
        ),
        ("bgc_class_template", "physicochemical_descriptors"): (
            "No structure available. Physicochemical descriptors on class template. "
            "No binding affinity prediction. Metadata only."
        ),
        ("pfam_domain_template", "physicochemical_descriptors"): (
            "Vina unavailable; physicochemical descriptors on domain template. "
            "Results reflect domain composition only."
        ),
        ("mibig_homolog", "physicochemical_descriptors"): (
            "Descriptors on a cached MIBiG architecture homolog; this does not establish the query BGC product or binding affinity."
        ),
    }

    @staticmethod
    def get_caveat(structure_source: str, docking_method: str) -> str:
        """Get caveat for (structure_source, docking_method) combination."""
        key = (structure_source, docking_method)
        if key in DockingCaveatRegistry.CAVEAT_TABLE:
            return DockingCaveatRegistry.CAVEAT_TABLE[key]
        return (
            f"Caveat undefined for ({structure_source}, {docking_method}). "
            f"Treat results with caution."
        )

    @staticmethod
    def register_caveat(structure_source: str, docking_method: str, caveat_string: str) -> None:
        """Register new caveat at runtime."""
        key = (structure_source, docking_method)
        DockingCaveatRegistry.CAVEAT_TABLE[key] = caveat_string
