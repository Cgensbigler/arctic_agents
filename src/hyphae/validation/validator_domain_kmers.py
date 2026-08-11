"""Ordered domain k-mer rarity measured against a supplied MIBiG vocabulary."""
from __future__ import annotations
from itertools import chain
from math import sqrt
def kmers(domains:list[str], ks=(2,3))->set[tuple[str,...]]: return set(chain.from_iterable(tuple(domains[i:i+k]) for k in ks for i in range(len(domains)-k+1)))
def pearson(x:list[float],y:list[float])->float|None:
 if len(x)<2 or len(x)!=len(y):return None
 mx=sum(x)/len(x);my=sum(y)/len(y);d=sqrt(sum((a-mx)**2 for a in x)*sum((b-my)**2 for b in y));return sum((a-mx)*(b-my) for a,b in zip(x,y))/d if d else None
def validate(domains:list[str], vocabulary:set[tuple[str,...]], percentile:float)->dict[str,object]:
 query=kmers(domains); rarity=1-(len(query&vocabulary)/len(query) if query else 0)
 return {'rarity':rarity,'kmer_count':len(query),'vocabulary_size':len(vocabulary),'vote':1 if rarity>percentile else 0,'explanation':'ordered domain-pattern novelty; independent only if tested against Pfam-count correlation'}
