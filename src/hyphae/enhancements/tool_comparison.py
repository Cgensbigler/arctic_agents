"""Compare observed tool calls to a supplied consensus set."""
from __future__ import annotations
import argparse
from pathlib import Path
from .common import read_csv,write_csv
def run(input_path:Path,output:Path)->list[dict[str,object]]:
 rows=read_csv(input_path,('tool','bgc_id','consensus_bgc_id','vote_count'));g={}
 for r in rows:g.setdefault(r['tool'],[]).append(r)
 out=[]
 for tool,x in sorted(g.items()):
  ids={r['bgc_id'] for r in x}; consensus={r['consensus_bgc_id'] for r in x if r['consensus_bgc_id']}
  out.append({'Tool':tool,'BGC_Count':len(ids),'Mean_Votes':sum(float(r['vote_count']) for r in x)/len(x),'Overlap_Pct':100*len(consensus)/len(ids),'note':'overlap requires precomputed coordinate matching; it is not accuracy'})
 write_csv(output,out,list(out[0]));return out
def main()->None:
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,default=Path('results/tool_comparison.csv'));a=p.parse_args();run(a.input,a.output);print(f'wrote {a.output}')
if __name__=='__main__':main()
