"""TE boundary contrast from supplied repeat-masker-like intervals."""
from __future__ import annotations
def validate(interior_te_bp:int,boundary_te_bp:int,interior_bp:int,boundary_bp:int,genome_mean:float)->dict[str,object]:
 if min(interior_bp,boundary_bp)<=0:raise ValueError('region sizes must be positive')
 interior=interior_te_bp/interior_bp;boundary=boundary_te_bp/boundary_bp
 return {'te_density_interior':interior,'te_density_boundary':boundary,'genome_te_density':genome_mean,'vote':1 if interior<genome_mean and boundary>interior else 0,'explanation':'repeat annotation boundary signal; no negative vote for missing TEs'}
