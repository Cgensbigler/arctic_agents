"""Descriptive stability analysis across two separately retained runs."""

from __future__ import annotations

from typing import Any
from statistics import mean, median, pstdev

def multidimensional_stability(left: dict[str, Any], right: dict[str, Any]) -> dict[str, Any]:
    """Compute four reproducibility components for already matched BGC calls."""
    jac=lambda a,b: len(set(a)&set(b))/len(set(a)|set(b)) if set(a)|set(b) else 1.
    interval=lambda: max(0,min(left['end'],right['end'])-max(left['start'],right['start']))/(max(left['end'],right['end'])-min(left['start'],right['start']))
    terminal=lambda x: list(x)[:3]+list(x)[-3:]
    vector={'J_domains':jac(left.get('domains',[]),right.get('domains',[])),'J_coords':interval(),'J_genes':jac(left.get('genes',[]),right.get('genes',[])),'J_complete':jac(terminal(left.get('genes',[])),terminal(right.get('genes',[])))}
    return {**vector,'instability_score':1-mean(vector.values()),'vote_penalty':-1 if any(v<.8 for v in vector.values()) else 0}

def coordinate_credible_intervals(calls: list[dict[str, Any]]) -> dict[str, tuple[float,float]]:
    """Empirical 2.5--97.5 percentile bounds across matched replicate calls."""
    if not calls: raise ValueError('replicate calls required')
    q=lambda values,p: sorted(values)[round((len(values)-1)*p)]
    return {'start_95':(q([float(x['start']) for x in calls],.025),q([float(x['start']) for x in calls],.975)),'end_95':(q([float(x['end']) for x in calls],.025),q([float(x['end']) for x in calls],.975)),'n_runs':len(calls)}


def domain_stability(first: list[Any], second: list[Any]) -> dict[str, Any]:
    """One-to-one match calls by exact contig and maximal domain Jaccard."""
    available = set(range(len(second)))
    matches: list[dict[str, Any]] = []
    for left in first:
        left_domains = set(left.domains)
        choices = []
        for index in available:
            right = second[index]
            if left.contig != right.contig:
                continue
            right_domains = set(right.domains)
            score = len(left_domains & right_domains) / len(left_domains | right_domains) if left_domains | right_domains else 0.0
            choices.append((score, index))
        if not choices:
            continue
        score, index = max(choices)
        if score == 0:
            continue
        right = second[index]
        available.remove(index)
        matches.append({"first_bgc_id": left.bgc_id, "second_bgc_id": right.bgc_id, "domain_jaccard": score, "domain_sets_identical": left_domains == set(right.domains), "class_changed": left.bgc_class != right.bgc_class, "start_shift_bp": abs(left.start - right.start), "end_shift_bp": abs(left.end - right.end)})
    changed = [match for match in matches if not match["domain_sets_identical"]]
    return {"matched": len(matches), "first_total": len(first), "second_total": len(second), "domain_set_changed": len(changed), "domain_set_change_rate": len(changed) / len(matches) if matches else None, "matches": matches, "interpretation": "descriptive comparison of these two retained runs only; it does not establish general assembly reproducibility"}


def unstable_matched_ids(result: dict[str, Any], minimum_domain_jaccard: float) -> set[str]:
    """Return only matched calls below a predeclared stability threshold.

    Unmatched calls are omitted: they may represent contig changes, not a
    demonstrated domain-call instability.
    """
    return {str(match["first_bgc_id"]) for match in result.get("matches", []) if float(match["domain_jaccard"]) < minimum_domain_jaccard}


def threshold_sensitivity(repeat_results: list[dict[str, Any]], thresholds: tuple[float, ...] = (.70, .75, .80, .85, .90)) -> list[dict[str, Any]]:
    """Describe observed matched-call stability across predeclared thresholds."""
    scores=[float(m['domain_jaccard']) for result in repeat_results for m in result.get('matches',[])]
    if not scores: raise ValueError('matched repeat-run calls required')
    return [{'threshold':t,'stable_rate':sum(s>=t for s in scores)/len(scores),'unstable_rate':sum(s<t for s in scores)/len(scores),'baseline':t==.80,'n_matched_calls':len(scores)} for t in thresholds]


def replicate_distribution(repeat_results: list[dict[str, Any]], variance_cutoff: float = .15) -> dict[str, Any]:
    """Summarize all pairwise scores supplied from 5--10 independent runs."""
    by_id:dict[str,list[float]]={}
    for result in repeat_results:
        for item in result.get('matches',[]): by_id.setdefault(str(item['first_bgc_id']),[]).append(float(item['domain_jaccard']))
    scores=[s for values in by_id.values() for s in values]
    if not scores:raise ValueError('pairwise repeat-run matches required')
    q=lambda p:sorted(scores)[round((len(scores)-1)*p)]
    return {'mean':mean(scores),'std':pstdev(scores),'median':median(scores),'iqr':q(.75)-q(.25),'histogram':{f'{a:.1f}-{a+.2:.1f}':sum(a<=x<(a+.2 if a<.8 else 1.000001) for x in scores) for a in (0,.2,.4,.6,.8)},'unstable_bgcs':[k for k,v in by_id.items() if len(v)>1 and pstdev(v)>variance_cutoff],'note':'requires independent assemblies; seeded reruns only test deterministic tool behavior'}
