"""Aggregate real per-organism calls; genome download/detection is external and logged."""
from __future__ import annotations
import argparse
from pathlib import Path
from .common import as_bool, read_csv, write_csv

EXPECTED = {"Aspergillus_fumigatus":"GCF_000002655.1", "Trichoderma_reesei":"GCF_000167675.2", "Neurospora_crassa":"GCF_000003025.6"}
def run(input_path:Path,output:Path)->list[dict[str,object]]:
    rows=read_csv(input_path,("organism","accession","bgc_id","validated","is_known_bgc")); groups:dict[str,list[dict[str,str]]]={}
    for r in rows: groups.setdefault(r["organism"],[]).append(r)
    out=[]
    for organism,group in sorted(groups.items()):
        accessions=set(r["accession"] for r in group)
        if len(accessions)!=1: raise ValueError(f"{organism}: mixed accession provenance")
        out.extend({"Organism":organism,"Accession":next(iter(accessions)),"BGC_ID":r["bgc_id"],"Validated_Y_N":as_bool(r["validated"]),"Known_Y_N":as_bool(r["is_known_bgc"]),"label_note":"Known status must come from a versioned coordinate-linked catalogue"} for r in group)
    write_csv(output,out,list(out[0]));return out
def main()->None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--input",type=Path,required=True);p.add_argument("--output",type=Path,default=Path("results/multi_organism_bgcs.csv"));a=p.parse_args();run(a.input,a.output);print(f"wrote {a.output}")
if __name__=="__main__":main()

