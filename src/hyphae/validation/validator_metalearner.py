"""Optional, leakage-aware meta-learner; requires held-out organism labels."""
from __future__ import annotations
FEATURES=('domain_Jaccard','tool_agreement','assembly_stability','gene_count','BGC_size')
def train(train_x:list[list[float]],train_y:list[int],test_x:list[list[float]],test_y:list[int])->dict[str,object]:
    try:
        from sklearn.ensemble import RandomForestClassifier
        from sklearn.metrics import roc_auc_score
    except ImportError as exc:raise RuntimeError('scikit-learn required') from exc
    if len(set(train_y))<2 or len(set(test_y))<2:raise ValueError('both train/test require positive and negative coordinate-linked labels')
    model=RandomForestClassifier(n_estimators=300,random_state=0,class_weight='balanced');model.fit(train_x,train_y);prob=model.predict_proba(test_x)[:,1]
    return {'test_auc':float(roc_auc_score(test_y,prob)),'feature_importance':dict(zip(FEATURES,map(float,model.feature_importances_))),'note':'train/test organisms must be disjoint; convergence-generated labels are circular targets and rejected'}
