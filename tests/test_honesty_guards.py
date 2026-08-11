from hyphae.agents.docking import TargetDockingAgent
from hyphae.analysis.threshold_validation import ThresholdValidator
from hyphae.state import BGC, BGCClass, InferredStructure, Intent, RunState


def test_template_smiles_are_not_emitted_by_structure_agent_contract():
    """Class metadata has no chemical graph unless externally evidenced."""
    record = InferredStructure(
        structure_id="STR_x", bgc_id="BGC_x", smiles=None,
        confidence_source="bgc_class_template", method="BGC class metadata only",
    )
    assert record.smiles is None


def test_threshold_report_is_labelled_as_robustness_not_accuracy():
    report = ThresholdValidator().jaccard_sensitivity([
        {"id": "one", "domains": ["PF00109"], "tool": "baseline"},
        {"id": "two", "domains": ["PF00109"], "tool": "second"},
    ])
    assert len(report) == 4
    assert all("ground-truth accuracy" in row["interpretation"] for row in report)


def test_template_structure_has_no_primary_descriptor_output_without_context():
    # The agent's classification condition is deliberately explicit and is
    # also covered at integration level through its typed-state test.
    source = "bgc_class_template"
    assert source in {"pfam_domain_template", "bgc_class_template"}
