"""Directed ordered-domain topology match against a supplied reference graph."""
from __future__ import annotations
def build_graph(reference:list[list[str]])->dict[tuple[str,str],int]:
 graph={}
 for domains in reference:
  for edge in zip(domains,domains[1:]):graph[edge]=graph.get(edge,0)+1
 return graph
def validate(domains:list[str],graph:dict[tuple[str,str],int])->dict[str,object]:
 edges=list(zip(domains,domains[1:]));overlap=sum(edge in graph for edge in edges)/len(edges) if edges else 0
 return {'edge_overlap':overlap,'edge_count':len(edges),'graph_nodes':len({x for e in graph for x in e}),'graph_edges':len(graph),'vote':1 if overlap>.7 else 0 if overlap>=.3 else -1,'explanation':'ordered topology is still Pfam-derived; require correlation test before calling it orthogonal'}
