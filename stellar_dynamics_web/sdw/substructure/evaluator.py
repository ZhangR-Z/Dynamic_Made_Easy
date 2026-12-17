"""Count confirmed criterion hits over the full set of requested draws."""
import numpy as np
import pandas as pd
from .registry import CRITERIA,STRUCTURES,logic_hash
from .criteria import evaluate_expression,fields_required,TRUE,UNRESOLVED
from .references import labels
from .derived_features import VLSR_FIELDS,with_derived_features,required_definitions

MISSING_SAMPLE_POLICY = "count_as_miss"


def evaluate(features,chemistry=None,criteria=CRITERIA,branch="unknown",*,vlsr=None):
    frame=with_derived_features(features,vlsr=vlsr)
    if "sample_id" not in frame or frame.sample_id.duplicated().any() or frame.sample_id.isna().any():
        raise ValueError("逐样本判断要求唯一 sample_id")
    if chemistry is not None:
        if chemistry.sample_id.duplicated().any() or set(chemistry.sample_id)!=set(frame.sample_id):raise ValueError("化学与动力学样本 sample_id 不一致")
        cols=[k for k in chemistry if k!="sample_id"]
        frame=frame.drop(columns=cols,errors="ignore").merge(chemistry,on="sample_id",how="left",validate="one_to_one",sort=False)
    n=len(frame)
    if not n:raise ValueError("没有 MC 样本")
    flags=frame[["sample_id"]].copy();rows=[]
    for c in criteria:
        state=evaluate_expression(c.expression,frame)
        hit_mask = state == TRUE
        flags[c.criterion_id] = pd.Categorical(np.where(hit_mask, "true", "false"), categories=["true", "false"])
        hits = int(hit_mask.sum())
        missing_chem=[k for k in c.required_chemistry if k not in frame or not np.isfinite(pd.to_numeric(frame[k],errors="coerce")).any()]
        reasons={}
        fields = fields_required(c.expression)
        for k in sorted(fields):
            missing=~np.isfinite(pd.to_numeric(frame[k],errors="coerce").to_numpy(float)) if k in frame else np.ones(n,bool)
            count=int((missing&(state==UNRESOLVED)).sum())
            if count:reasons["missing_or_nonfinite:"+k]=count
        # Overall failed orbit/action flags are diagnostic only. E–Lz criteria
        # remain evaluable if the unrelated action computation failed.
        if missing_chem:
            reasons["globally_missing_chemistry"]=missing_chem
        if vlsr is None and VLSR_FIELDS.intersection(fields):
            reasons["missing_vlsr"]=n
        rows.append(dict(structure_id=c.structure_id,structure=STRUCTURES[c.structure_id],criterion_id=c.criterion_id,
            selection_method=c.label,reference=labels(c.primary_references),compilation_reference=labels(c.compilation_references),
            criterion_version=c.criterion_version,distance_source=branch,N_requested=n,N_hit=hits,N_fail=n-hits,
            fraction=hits/n,reason_counts=reasons))
    definitions=required_definitions(set().union(*(fields_required(c.expression) for c in criteria)))
    return pd.DataFrame(rows),flags,dict(logic_hash=logic_hash(criteria),N_requested=n,derived_feature_definitions=definitions,toomre_vlsr_kms=vlsr,
        denominator="all requested MC rows; no renormalization",
        missing_sample_policy=MISSING_SAMPLE_POLICY,
        interpretation="MC Criterion Compatibility Fraction; not a calibrated physical membership posterior")
