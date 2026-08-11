"""Summarize observed, precomputed orthology/synteny evidence."""
from __future__ import annotations
import argparse
from pathlib import Path
from .common import as_bool, read_csv, write_csv

def run(orthologs:Path, output:Path, denominator:int|None=None)->list[dict[str,object]]:
    rows=read_csv(orthologs,("bgc_id","species","has_ortholog","synteny_preserved")); by:dict[str,list[dict[str,str]]]={}
    for r in rows: by.setdefault(r["bgc_id"],[]).append(r)
    out=[]
    for bgc, group in sorted(by.items()):
        observed_species=len({r["species"] for r in group}); total=denominator or observed_species
        if total < observed_species: raise ValueError("denominator cannot be less than observed species")
        n=sum(as_bool(r["has_ortholog"]) for r in group); preserved=sum(as_bool(r["synteny_preserved"]) for r in group if as_bool(r["has_ortholog"]))
        out.append({"BGC_ID":bgc,"ortholog_prevalence":n/total,"species_with_ortholog":n,"species_denominator":total,"synteny_preserved_among_orthologs":preserved/n if n else "","status":"observed_orthology_input"})
    write_csv(output,out,list(out[0]));return out
def main()->None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--orthologs",type=Path,required=True);p.add_argument("--output",type=Path,default=Path("results/synteny_validation.csv"));p.add_argument("--species-denominator",type=int);a=p.parse_args();run(a.orthologs,a.output,a.species_denominator);print(f"wrote {a.output}")
if __name__=="__main__":main()

