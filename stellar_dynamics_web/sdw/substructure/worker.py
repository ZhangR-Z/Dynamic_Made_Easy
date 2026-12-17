"""Independent reference dynamics process. Never calls any MC sampler/query."""
import os
import sys
import traceback
from pathlib import Path
import numpy as np
import pandas as pd
from ..common import read_json,write_json,utcnow,verify_originals,fingerprint
from ..paths import inside_app
from .reference_frame import (reference_profile,observation_frame,observation_digest,same_analysis_profile,
    adapt_features,sha256_file,REFERENCE_LABEL)
from .cache import safe_name,feature_key,numeric_profile,evaluation_key,save_presentation
from .chemistry import chemical_samples
from .evaluator import evaluate
from .registry import logic_hash,REGISTRY_VERSION
from ..solar import selected_vlsr
from .derived_features import DERIVED_VERSION,DERIVED_FIELDS,with_derived_features


def run_association(request_path):
    request_path=inside_app(request_path);req=read_json(request_path/"request.json")
    out=inside_app(req["evaluation_path"]);root=out.parent.parent
    def update(state="running",fraction=0,message="",**extra):
        write_json(request_path/"status.json",dict(state=state,fraction=fraction,message=message,pid=os.getpid(),updated_at=utcnow(),evaluation_path=str(out),**extra))
    update(message="读取同一批已保存 MC 观测样本")
    before=verify_originals()
    if not before["ok"]:raise RuntimeError("原始科学文件完整性检查失败")
    profile=req["reference_profile"]
    if fingerprint(numeric_profile(profile))!=fingerprint(numeric_profile(reference_profile())):raise RuntimeError("任务提交后参考实现或依赖发生变化，请重新提交")
    config_path = inside_app(req["run_path"])/"config.json"
    if sha256_file(config_path)!=req["config_sha256"]:raise RuntimeError("主运行配置在提交后发生变化")
    config=read_json(config_path)
    vlsr=selected_vlsr(profile)
    feature_keys={item["branch"]: item["feature_key"] for item in req["branches"]}
    if evaluation_key(feature_keys,req["chemistry"],vlsr=vlsr)!=req["evaluation_key"]:
        raise RuntimeError("任务提交后判据或 VLSR 配置发生变化，请重新提交")
    out.mkdir(parents=True,exist_ok=False)
    write_json(out/"status.json",dict(state="running",created_at=utcnow()))
    write_json(out/"association_request.json",req)
    write_json(out/"substructure_derived_feature_metadata.json",dict(version=DERIVED_VERSION,fields=DERIVED_FIELDS,toomre_vlsr_kms=vlsr,
        note="Algebraic fields from identical saved reference rows; reference integration cache is not changed"))
    if req["chemistry"].get("posterior_file"):
        posterior=inside_app(req["chemistry"]["posterior_file"])
        (out/("chemical_posterior_input"+posterior.suffix)).write_bytes(posterior.read_bytes())
    mainmeta=read_json(Path(req["run_path"])/"metadata.json") if (Path(req["run_path"])/"metadata.json").exists() else {}
    all_summary=[];branch_metadata={};errors={}
    for j,item in enumerate(req["branches"]):
        branch=item["branch"];key=safe_name(branch);source=inside_app(item["file"])
        try:
            if sha256_file(source)!=item["sha256"]:raise RuntimeError("原始 MC 文件在提交后发生变化")
            original=pd.read_parquet(source)
            obs,notes=observation_frame(original,config.get("n_samples"))
            digest=observation_digest(obs)
            if digest!=item["observation_sha256"]:raise RuntimeError("逐次观测输入摘要与提交时不一致")
            input_path=source.with_name(source.name.replace("_samples_","_inputs_",1))
            input_verified=False
            if input_path.is_file():
                saved_obs,_=observation_frame(pd.read_parquet(input_path),config.get("n_samples"))
                if observation_digest(saved_obs)!=digest:raise RuntimeError("输入 Parquet 与输出 Parquet 逐次观测输入不一致")
                input_verified=True
            for name in ("dyn_input_sha256","action_input_sha256"):
                if name in original and "input_sha256" in original and not original[name].equals(original.input_sha256):
                    raise RuntimeError("原运行的动力学/动作量相空间输入指纹不一致")
            fkey=feature_key(digest,profile,item["context"])
            if fkey!=item["feature_key"]:raise RuntimeError("参考特征缓存键错误")
            feature_dir=root/"features"/fkey
            if feature_dir.exists() and not (feature_dir/"substructure_reference_metadata.json").is_file():
                retries=[p for p in feature_dir.parent.glob(fkey+"_retry_*") if (p/"substructure_reference_metadata.json").is_file()]
                feature_dir=max(retries,key=lambda p:p.stat().st_mtime) if retries else feature_dir.with_name(fkey+"_retry_"+__import__("uuid").uuid4().hex[:8])
            feature_file=feature_dir/f"substructure_reference_features_{key}.parquet"
            cache_hit=(feature_dir/"substructure_reference_metadata.json").is_file()
            if cache_hit:
                fm=read_json(feature_dir/"substructure_reference_metadata.json")
                if sha256_file(feature_file)!=fm["features_sha256"]:raise RuntimeError("参考特征缓存损坏；保留原缓存，请检查文件")
                features=pd.read_parquet(feature_file)
                if features.sample_id.tolist()!=obs.sample_id.tolist():raise RuntimeError("缓存 sample_id 与观测输入不一致")
            else:
                feature_dir.mkdir(parents=True,exist_ok=False)
                reuse,differences=same_analysis_profile(config,mainmeta,profile)
                required={"x","y","z","vx","vy","vz","E","jphi","circ","jr","jz","ec","rperi","rapo"}
                reuse=reuse and required<=set(original.columns) and len(original)==len(obs)
                if reuse:
                    computed=original.copy()
                    for column in obs:computed[column]=obs[column].to_numpy()
                    mode="A_reused_identical_analysis";shared=dict(same_inputs_verified=True,sample_count=len(obs))
                    update(fraction=(j+.75)/len(req["branches"]),message=branch+"：完整配置相同，复用逐次动力学结果")
                else:
                    from ..potentials import load_potential
                    from ..science import compute_shared
                    pot,finder=load_potential(profile["potential"],feature_dir/"reference_potential.ini")
                    def progress(done,total):
                        update(fraction=(j+.85*done/total)/len(req["branches"]),message=f"{branch}：统一参考配置重算 {done}/{total}（沿用原观测样本）")
                    computed,shared=compute_shared({k:obs[k].to_numpy() for k in obs},pot,finder,profile["solar"],profile["integration"],progress)
                    computed=pd.DataFrame(computed);mode="B_recomputed_same_observations"
                    del finder,pot
                if observation_digest(computed)!=digest:raise RuntimeError("参考配置计算改变了观测 MC 输入")
                features=adapt_features(computed)
                features.to_parquet(feature_file,index=False)
                fm=dict(feature_key=fkey,profile=profile,mode=mode,analysis_profile_differences=differences,
                    observation_sha256=digest,source_file=str(source),source_sha256=item["sha256"],features_sha256=sha256_file(feature_file),
                    sample_count=len(features),same_observations_verified=True,input_output_parquet_verified=input_verified,
                    shared_phase_space=shared,observation_notes=notes,created_at=utcnow())
                write_json(feature_dir/"substructure_reference_metadata.json",fm)
            features=with_derived_features(features,vlsr=vlsr)
            derived_file=out/f"substructure_derived_features_{key}.parquet"
            features[["sample_id",*DERIVED_FIELDS]].to_parquet(derived_file,index=False)
            chemical,chemmeta=chemical_samples(features.sample_id,req["chemistry"])
            summary,flags,evaluation_meta=evaluate(features,chemical,branch=branch,vlsr=vlsr)
            flags.to_parquet(out/f"substructure_sample_flags_{key}.parquet",index=False)
            chemical.to_parquet(out/f"substructure_chemistry_samples_{key}.parquet",index=False)
            write_json(out/f"substructure_chemistry_metadata_{key}.json",chemmeta)
            write_json(out/f"substructure_summary_{key}.json",summary.to_dict("records"))
            csv=summary.copy();csv["reason_counts"]=csv.reason_counts.map(lambda v:__import__("json").dumps(v,ensure_ascii=False))
            csv.to_csv(out/f"substructure_summary_{key}.csv",index=False)
            all_summary.extend(summary.to_dict("records"))
            branch_metadata[branch]=dict(features_file=str(feature_file),reference_metadata_file=str(feature_dir/"substructure_reference_metadata.json"),
                features_run_relative=str(feature_file.relative_to(Path(req["run_path"]))),
                feature_key=fkey,feature_cache_hit=cache_hit,mode=fm["mode"],observation_sha256=digest,
                derived_features_sha256=sha256_file(derived_file),derived_feature_version=DERIVED_VERSION,
                same_observations_verified=True,source_sha256=item["sha256"],chemistry=chemmeta,evaluation=evaluation_meta)
            if sha256_file(source)!=item["sha256"]:raise RuntimeError("原始 MC 文件内容改变")
        except Exception as exc:
            errors[branch]=f"{type(exc).__name__}: {exc}";traceback.print_exc()
    after=verify_originals()
    if not after["ok"]:raise RuntimeError("计算后原始文件完整性检查失败")
    presentation=save_presentation(root)
    write_json(out/"substructure_summary.json",all_summary)
    csv=pd.DataFrame(all_summary)
    if len(csv):csv["reason_counts"]=csv.reason_counts.map(lambda v:__import__("json").dumps(v,ensure_ascii=False))
    csv.to_csv(out/"substructure_summary.csv",index=False)
    write_json(out/"substructure_criteria_snapshot.json",read_json(presentation/"substructure_criteria_snapshot.json"))
    write_json(out/"substructure_reference_metadata.json",dict(reference_label=REFERENCE_LABEL,reference_profile=profile,
        analysis_potential=config.get("potential",{}).get("name","unknown"),analysis_solar=config.get("solar"),toomre_vlsr_kms=vlsr,
        distance_branches=[v["branch"] for v in req["branches"]],final_rv=config.get("final_rv"),mc_seed=config.get("seed"),
        evaluation_key=req["evaluation_key"],logic_hash=logic_hash(),registry_version=REGISTRY_VERSION,branches=branch_metadata,branch_errors=errors,
        created_at=utcnow(),original_integrity_before=before,original_integrity_after=after,
        chemistry_assumptions="Independent from saved observation MC unless an explicitly paired joint posterior is supplied",
        interpretation="MC Criterion Compatibility Fraction, not a physical membership posterior"))
    state="complete_with_errors" if errors and all_summary else "failed" if errors else "complete"
    status=dict(state=state,finished_at=utcnow(),message=f"完成 {len(branch_metadata)} 个距离分支，{len(errors)} 个分支失败",fraction=1.,branch_errors=errors)
    write_json(out/"status.json",status);update(**status)
    return out


def main():
    path=inside_app(sys.argv[1])
    try:run_association(path)
    except Exception as exc:
        traceback.print_exc()
        status=dict(state="failed",message=f"{type(exc).__name__}: {exc}",finished_at=utcnow(),fraction=0,pid=os.getpid())
        write_json(path/"status.json",status)
        req=read_json(path/"request.json");out=inside_app(req["evaluation_path"])
        if out.exists():write_json(out/"status.json",status)
        sys.exit(1)


if __name__=="__main__":main()
