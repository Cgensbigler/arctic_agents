"""Correlation matrix and explicit warnings for validator dependence."""
from __future__ import annotations
from ..validation.validator_domain_kmers import pearson
def analyze(votes:dict[str,list[float]], old:tuple[str,...]=('external','cross_tool','sequence','literature'), new:tuple[str,...]=('entropy','kmer_rarity','gc_concordance','domain_topology','te_presence'))->dict[str,object]:
 keys=sorted(votes);matrix={a:{b:pearson(votes[a],votes[b]) for b in keys} for a in keys};violations=[(a,b,matrix[a][b]) for a in new if a in votes for b in old if b in votes if matrix[a][b] is not None and abs(matrix[a][b])>=.4]
 return {'correlation_matrix':matrix,'passes':not violations,'violations':violations,'note':'correlation below .4 is a screening criterion, not proof of biological independence'}
