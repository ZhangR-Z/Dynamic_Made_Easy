"""Reference dynamics and criterion decisions for an unsaved MC result."""
import traceback
import pandas as pd
from ..common import fingerprint,utcnow,verify_originals
from ..memory_potential import load_readonly_potential
from .reference_frame import (reference_profile,observation_frame,observation_digest,same_analysis_profile,
    adapt_features,REFERENCE_LABEL)
from ..solar import selected_vlsr
from .derived_features import with_derived_features,DERIVED_FIELDS
from .registry import REGISTRY_VERSION,logic_hash
from .chemistry import chemical_samples
from .cache import feature_key,evaluation_key,presentation_snapshot
from .evaluator import evaluate


def calculate_association(base,chemistry,reference_cache,job_id,progress=None):
    config=base["config"];profile=reference_profile();cache=dict(reference_cache)
    vlsr=selected_vlsr(profile)
    summaries=[];branches={};branch_meta={};errors={};keys={}
    items=list(base["samples"].items())
    if not items:raise ValueError("没有可评估的逐次 MC 样本")
    def update(fraction,message):
        if progress:progress(dict(state="running",fraction=fraction,message=message,run_id=job_id))
    before=verify_originals()
    if not before["ok"]:raise ValueError("原始科学文件完整性检查失败")
    for j,(branch,original) in enumerate(items):
        try:
            obs,notes=observation_frame(original,config.get("n_samples"));digest=observation_digest(obs)
            if branch in base.get("inputs",{}):
                original_inputs,_=observation_frame(base["inputs"][branch],config.get("n_samples"))
                if observation_digest(original_inputs)!=digest:raise ValueError("原 MC 输入与输出的观测行不一致")
            for name in ("dyn_input_sha256","action_input_sha256"):
                if name in original and "input_sha256" in original and not original[name].equals(original.input_sha256):
                    raise ValueError("两个计算入口的输入指纹不一致")
            context=dict(run_id=base["run_id"],distance_source=branch,rv_rule=fingerprint(config.get("final_rv")),mc_seed=config.get("seed"))
            key=feature_key(digest,profile,context);keys[branch]=key
            hit=key in cache
            if hit:
                features=cache[key]["features"];fm=cache[key]["metadata"]
            else:
                reuse,differences=same_analysis_profile(config,base.get("metadata",{}),profile)
                needed={"x","y","z","vx","vy","vz","E","jphi","circ","jr","jz","ec","rperi","rapo"}
                if reuse and needed<=set(original.columns) and len(obs)==len(original):
                    computed=original.copy()
                    for column in obs:computed[column]=obs[column].to_numpy()
                    mode="A_reused_identical_analysis";shared=dict(same_inputs_verified=True,sample_count=len(obs))
                else:
                    from ..science import compute_shared
                    pot,finder=load_readonly_potential(profile["potential"])
                    def tick(done,n):update((j+.85*done/n)/len(items),f"{branch}：参考配置 {done}/{n}（仅内存）")
                    computed,shared=compute_shared({k:obs[k].to_numpy() for k in obs},pot,finder,profile["solar"],profile["integration"],tick)
                    computed=pd.DataFrame(computed);mode="B_recomputed_same_observations"
                    del finder,pot
                if observation_digest(computed)!=digest:raise ValueError("参考计算改变了 MC 观测行")
                features=adapt_features(computed)
                fm=dict(mode=mode,analysis_profile_differences=differences,observation_sha256=digest,profile=profile,
                        observation_notes=notes,shared_phase_space=shared,same_observations_verified=True)
                cache[key]=dict(features=features,metadata=fm)
            chemical,chemmeta=chemical_samples(features.sample_id,chemistry)
            features=with_derived_features(features,vlsr=vlsr)
            summary,flags,em=evaluate(features,chemical,branch=branch,vlsr=vlsr)
            summaries.append(summary)
            branches[branch]=dict(features=features,flags=flags,chemistry=chemical)
            branch_meta[branch]=dict(feature_key=key,feature_cache_hit=hit,mode=fm["mode"],observation_sha256=digest,
                same_observations_verified=True,chemistry=chemmeta,evaluation=em,
                features_run_relative=f"substructure/features/{key}/substructure_reference_features_{branch}.parquet")
            update((j+1)/len(items),f"{branch}：判据已完成（仅内存）")
        except Exception as exc:errors[branch]=dict(reason=str(exc),traceback=traceback.format_exc())
    after=verify_originals()
    if not after["ok"]:raise ValueError("原始文件完整性校验未通过")
    state="failed" if not summaries else "complete_with_errors" if errors else "complete"
    key=evaluation_key(keys,chemistry,vlsr=vlsr)
    result=dict(path=None,persistent=False,evaluation_id=key,run_id=base["run_id"],reference_cache=cache,branches=branches,
        summary=pd.concat(summaries,ignore_index=True) if summaries else pd.DataFrame(),criteria_snapshot=presentation_snapshot(),
        status=dict(state=state,fraction=1,message=f"关联已完成 {len(branches)} 个分支；结果仅保留在内存",branch_errors=errors,run_id=job_id),
        metadata=dict(reference_label=REFERENCE_LABEL,reference_profile=profile,registry_version=REGISTRY_VERSION,logic_hash=logic_hash(),
            analysis_potential=config["potential"]["name"],analysis_solar=config["solar"],toomre_vlsr_kms=vlsr,distance_branches=list(base["samples"]),
            final_rv=config.get("final_rv"),mc_seed=config.get("seed"),branches=branch_meta,branch_errors=errors,
            evaluation_key=key,created_at=utcnow(),original_integrity_before=before,original_integrity_after=after,
            storage_policy=dict(persist_results=False,scope="session_memory"),derived_feature_definitions=DERIVED_FIELDS,
            interpretation="MC Criterion Compatibility Fraction, not a physical membership posterior"))
    if "posterior_bytes" in chemistry:
        result["posterior_input"]=dict(data=chemistry["posterior_bytes"],format=chemistry.get("posterior_format","csv"))
    return result
