"""Describe class-wise vote distributions; threshold fitting requires labels."""
from __future__ import annotations
import argparse
from pathlib import Path
from .common import as_bool,read_csv,write_csv
def run(input_path:Path,output:Path)->list[dict[str,object]]:
 rows=read_csv(input_path,("product_class","vote_count","is_known_bgc"));g={}
 for r in rows:g.setdefault(r['product_class'],[]).append(r)
 out=[]
 for klass,x in sorted(g.items()):
  out.append({'ProductClass':klass,'n_bgcs':len(x),'MIBiG_Prevalence':sum(as_bool(r['is_known_bgc']) for r in x)/len(x),'Mean_Validator_Votes':sum(float(r['vote_count']) for r in x)/len(x),'Recommended_Threshold':'not fitted: use held-out coordinate-linked labels to avoid in-sample optimism'})
 write_csv(output,out,list(out[0]));return out
def main()->None:
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,default=Path('results/class_thresholds.csv'));a=p.parse_args();run(a.input,a.output);print(f'wrote {a.output}')
if __name__=='__main__':main()

