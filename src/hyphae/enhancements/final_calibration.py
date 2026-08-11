"""Empirical vote calibration with Wilson intervals, not assumed probabilities."""
from __future__ import annotations
import argparse, math
from pathlib import Path
from .common import as_bool, read_csv, write_csv

def _wilson(success:int,n:int,z:float=1.96)->tuple[float,float]:
    p=success/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return max(0,c-h),min(1,c+h)
def run(input_path:Path,output:Path)->list[dict[str,object]]:
    rows=read_csv(input_path,("vote_count","is_known_bgc"));out=[]
    for vote in sorted({float(r["vote_count"]) for r in rows}):
        group=[r for r in rows if float(r["vote_count"])==vote];n=len(group);s=sum(as_bool(r["is_known_bgc"]) for r in group);lo,hi=_wilson(s,n)
        out.append({"validator_votes":vote,"empirical_probability":s/n,"n_bgcs":n,"known_bgcs":s,"ci_lower_95":lo,"ci_upper_95":hi,"label_note":"requires coordinate-linked curated reference labels; not a sensitivity estimate without labelled negatives"})
    write_csv(output,out,list(out[0]));return out
def main()->None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--input",type=Path,required=True);p.add_argument("--output",type=Path,default=Path("results/calibration_curves.csv"));a=p.parse_args();run(a.input,a.output);print(f"wrote {a.output}")
if __name__=="__main__":main()

