"""Map supplied ANI values to an explicitly bounded relevance weight."""
from __future__ import annotations
def validate(ani:float)->dict[str,float]:
 ani=float(ani);weight=1. if ani>95 else .7 if ani>=80 else .4 if ani>=70 else .1
 return {'ani':ani,'weight':weight,'vote':.5+.5*weight}
