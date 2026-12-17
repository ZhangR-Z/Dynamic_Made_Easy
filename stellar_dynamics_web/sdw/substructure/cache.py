"""Append-only reference-feature, numerical-decision and presentation caches."""
import re
from pathlib import Path
import pandas as pd
from ..common import fingerprint,write_json,read_json
from ..paths import inside_app
from .registry import CRITERIA,logic_hash
from .references import REFERENCES,criterion_references
from .chemistry import chemistry_key
from .evaluator import MISSING_SAMPLE_POLICY


def safe_name(value):
    value=str(value)
    return value if re.fullmatch(r"[A-Za-z0-9_-]{1,120}",value) else fingerprint(value)[:24]


def numeric_profile(profile):
    return dict(profile_version=profile["profile_version"],frame_version=profile["frame_version"],
        potential={k:profile["potential"][k] for k in ("ini_text","sha256","units")},
        solar={k:profile["solar"][k] for k in ("R0","z0","U","V","W")},
        integration=profile["integration"],engine=profile["engine"],energy_zero=profile["energy_zero"])


def feature_key(observation_hash,profile,context):
    return fingerprint(dict(observation_hash=observation_hash,reference=numeric_profile(profile),context=context))


def evaluation_key(features,chemistry,criteria=CRITERIA,*,vlsr=None):
    return fingerprint(dict(feature_keys=features,chemistry=chemistry_key(chemistry),
                            logic=logic_hash(criteria),toomre_vlsr_kms=vlsr,
                            missing_sample_policy=MISSING_SAMPLE_POLICY))


def presentation_snapshot(criteria=CRITERIA):
    return dict(criteria=[{**c.snapshot(),"primary_reference_ids":c.primary_references,
                            "compilation_reference_ids":c.compilation_references,**criterion_references(c)} for c in criteria],bibliography=REFERENCES)


def save_presentation(root,criteria=CRITERIA):
    snapshot=presentation_snapshot(criteria)
    key=fingerprint(snapshot);path=inside_app(Path(root)/"presentations"/key)
    if not path.exists():
        path.mkdir(parents=True)
        write_json(path/"substructure_criteria_snapshot.json",snapshot)
    return path


def load_evaluation(path,load_samples=False):
    path=inside_app(path);status=read_json(path/"status.json")
    if status["state"] not in {"complete","complete_with_errors"}:raise ValueError("子结构分析尚未完成")
    result=dict(path=path,status=status,metadata=read_json(path/"substructure_reference_metadata.json"),
                summary=pd.DataFrame(read_json(path/"substructure_summary.json")),branches={})
    if load_samples:
        for branch,meta in result["metadata"]["branches"].items():
            key=safe_name(branch)
            result["branches"][branch]=dict(features=load_branch_features(path,branch,meta),
                flags=pd.read_parquet(path/f"substructure_sample_flags_{key}.parquet"),
                chemistry=pd.read_parquet(path/f"substructure_chemistry_samples_{key}.parquet"))
    return result


def load_branch_features(evaluation_path,branch,metadata):
    path=inside_app(evaluation_path)
    frame=pd.read_parquet(feature_path(path,metadata))
    extra=path/f"substructure_derived_features_{safe_name(branch)}.parquet"
    if extra.exists():
        from .reference_frame import sha256_file
        if metadata.get("derived_features_sha256") and sha256_file(extra)!=metadata["derived_features_sha256"]:
            raise ValueError("派生速度特征缓存校验失败")
        derived=pd.read_parquet(extra)
        if derived.sample_id.isna().any() or derived.sample_id.duplicated().any() or set(derived.sample_id)!=set(frame.sample_id):
            raise ValueError("派生速度特征与参考 MC 的 sample_id 不一致")
        frame=frame.drop(columns=[c for c in derived if c!="sample_id"],errors="ignore").merge(
            derived,on="sample_id",how="left",sort=False,validate="one_to_one")
    return frame


def feature_path(evaluation_path,metadata):
    evaluation_path=inside_app(evaluation_path)
    # Relative paths make a run ZIP portable across imported run directories.
    relative=metadata.get("features_run_relative")
    if relative:
        run=evaluation_path.parents[2]
        path=inside_app(run/relative)
        if run not in path.parents:raise ValueError("参考特征路径越出运行目录")
        return path
    # Compatibility with the very first development validation artifact.
    absolute=Path(metadata["features_file"])
    parts=absolute.parts
    if "substructure" in parts:
        suffix=Path(*parts[parts.index("substructure"):])
        relocated=evaluation_path.parents[2]/suffix
        if relocated.exists():return inside_app(relocated)
    return inside_app(absolute)
