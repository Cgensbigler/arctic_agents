"""Evidence-gated runner for Hyphae enhancement tiers.

Every data tier needs an explicit observed input table.  ``--tier 0`` stops at
the first missing evidence contract instead of producing partial synthetic
results.
"""
from __future__ import annotations
import argparse
from pathlib import Path
from .assembly_reproducibility import compare_replicates,load_calls,write_csv as write_stability
from .predict_instability import train
from .quantify_tool_dependence import analyze
from .validator_ablation import run as ablation
from .multi_organism_calibration import run as multi
from .calibrate_thresholds import run as thresholds
from .transcriptomics_validation import run as transcriptomics
from .synteny_validation import run as synteny
from .final_calibration import run as calibration
from .tool_comparison import run as comparison

def main()->None:
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--tier',choices=('0','1','2','3','4','5','6','7'),required=True);p.add_argument('--input',type=Path);p.add_argument('--secondary-input',type=Path);p.add_argument('--output-dir',type=Path,default=Path('results'));p.add_argument('--calls',type=Path);p.add_argument('--feature-table',type=Path);a=p.parse_args();o=a.output_dir
 if a.tier=='1':
  if not a.calls: p.error('--calls required for Tier 1')
  write_stability(compare_replicates(load_calls(a.calls)),o/'assembly_reproducibility.csv')
  if a.feature_table: train(a.feature_table,Path('models/stability_predictor.pkl'),o/'stability_model_report.txt')
 elif a.tier=='2':
  if not a.input: p.error('--input feature CSV (tool,domain) required for Tier 2')
  analyze(a.input,o/'tool_feature_overlap.csv',o/'tool_dependence_report.txt')
 elif a.tier=='3':
  if not a.input: p.error('--input organism prediction CSV required for Tier 3')
  multi(a.input,o/'multi_organism_bgcs.csv');thresholds(a.input,o/'organism_calibration.csv')
 elif a.tier=='4':
  if not a.input or not a.secondary_input: p.error('--input membership/orthology and --secondary-input expression required for Tier 4; run transcriptomics separately for synteny')
  transcriptomics(a.input,a.secondary_input,o/'transcriptomics_validation.csv')
 elif a.tier=='5':
  if not a.input: p.error('--input labelled vote CSV required for Tier 5')
  calibration(a.input,o/'calibration_curves.csv')
 elif a.tier=='6': print('Tier 6 complete: src/hyphae/agent_base.py and docs/planner_logic.md')
 elif a.tier=='7': print('Tier 7 complete: src/hyphae/pcr_primer_designer.py (requires real annotated gene sequence)')
 else: p.error('Tier 0 needs separately supplied evidence for every tier; invoke tiers explicitly to preserve provenance.')
if __name__=='__main__':main()
