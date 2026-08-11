"""PCA novelty exploration from observed orthogonal signal matrix."""
from __future__ import annotations
def pca_novelty(rows:list[dict[str,float]], keys:tuple[str,...]=('ortholog','domain','class_rarity'))->dict[str,object]:
    try:
        import numpy as np
    except ImportError as exc: raise RuntimeError('numpy required for PCA') from exc
    if len(rows)<3:raise ValueError('at least three BGC rows required')
    x=np.array([[float(r[k]) for k in keys] for r in rows]); x=(x-x.mean(0))/x.std(0,ddof=0)
    if not np.isfinite(x).all():raise ValueError('signals require nonzero variance')
    u,s,vt=np.linalg.svd(x,full_matrices=False); explained=(s*s)/(s*s).sum();scores=x@vt.T
    corr=np.corrcoef(x,rowvar=False); redundancy=[(keys[i],keys[j],float(corr[i,j])) for i in range(len(keys)) for j in range(i+1,len(keys)) if abs(corr[i,j])>.7]
    novelty=scores[:,0]*explained[0]+scores[:,1]*explained[1]; cutoff=float(np.quantile(novelty,.95))
    return {'keys':keys,'explained_variance':explained.tolist(),'loadings':vt.tolist(),'correlation':corr.tolist(),'redundant_pairs':redundancy,'scores':[{'bgc_id':str(r.get('bgc_id',i)),'PC1':float(scores[i,0]),'PC2':float(scores[i,1]),'novelty_score':float(novelty[i]),'high_confidence_novel':bool(novelty[i]>cutoff)} for i,r in enumerate(rows)],'cutoff_95th_percentile':cutoff,'note':'PCA score is exploratory; threshold is an empirical cohort quantile, not a novelty validation'}
