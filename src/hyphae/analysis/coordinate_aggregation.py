"""Sensitivity analysis for interval consensus aggregation."""
from __future__ import annotations
from math import exp, log
from statistics import mean
from typing import Any, Iterable
from .clustering import IntervalConsensusClustering, weighted_median_coordinate

INTERVAL_THRESHOLD_RATIONALE = "0.75 is a predeclared overlap criterion, not a biological truth; use perturbation_sensitivity on the study interval lengths before interpreting it."
def _interval_j(left:tuple[float,float],right:tuple[float,float])->float:
    inter=max(0,min(left[1],right[1])-max(left[0],right[0])); union=max(left[1],right[1])-min(left[0],right[0]);return inter/union if union else 0.
def _consensus(cluster:list[dict[str,Any]], method:str)->tuple[float,float]:
    weights=[float(x.get('weight',1.)) for x in cluster]; starts=[float(x['start']) for x in cluster]; ends=[float(x['end']) for x in cluster]
    def agg(x:list[float])->float:
        if method=='weighted_median':return weighted_median_coordinate(x,weights)
        if method=='mean':return mean(x)
        if method=='trimmed_mean':
            s=sorted(x); trim=max(0,int(len(s)*.1));return mean(s[trim:len(s)-trim or None])
        if method=='geometric_mean':
            if any(v<=0 for v in x):raise ValueError('geometric mean requires positive coordinates')
            return exp(mean([log(v) for v in x]))
        raise ValueError(f'unknown method: {method}')
    return agg(starts),agg(ends)
def compare_aggregation_methods(bgc_clusters:Iterable[list[dict[str,Any]]],method_list:Iterable[str]=('weighted_median','mean','trimmed_mean','geometric_mean'))->list[dict[str,Any]]:
    """Return mean consensus-to-call interval Jaccard for supplied clusters."""
    clusters=list(bgc_clusters);out=[]
    for method in method_list:
        scores=[]
        for cluster in clusters:
            consensus=_consensus(cluster,method);scores.extend(_interval_j(consensus,(float(x['start']),float(x['end']))) for x in cluster)
        out.append({'method':method,'mean_jaccard':mean(scores) if scores else None,'n_tool_predictions':len(scores),'interpretation':'descriptive agreement with input calls, not accuracy'})
    return out
def perturbation_sensitivity(intervals:Iterable[tuple[int,int]], perturbation_bp:int=5000, thresholds:Iterable[float]=(.6,.7,.75,.8))->dict[str,Any]:
    scores=[]
    for start,end in intervals:
        for delta in (-perturbation_bp,perturbation_bp):scores.append(_interval_j((start,end),(max(0,start+delta),end+delta)))
    return {'perturbation_bp':perturbation_bp,'mean_jaccard':mean(scores) if scores else None,'thresholds':list(thresholds),'scores':scores,'note':INTERVAL_THRESHOLD_RATIONALE}
