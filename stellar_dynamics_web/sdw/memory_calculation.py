"""The unsaved adapter: existing sampler and science functions, RAM outputs."""
from .paths import APP
from copy import deepcopy
import hashlib
import traceback
import numpy as np
import pandas as pd
from .common import fingerprint,utcnow,original_hashes,verify_originals
from .fields import FIELDS
from .storage import validate_config,summarize,dependency_versions
from .sampling import generate_samples
from .science import compute_shared
from .potentials import check_potential
from .memory_potential import load_readonly_potential
from .memory_exports import raw_snapshot


def calculate(config,run_id,progress=None):
    """Return the same joint samples as worker.run; create no result files."""
    config=deepcopy(config)
    config.update(config_fingerprint=fingerprint(config),run_id=run_id,created_at=utcnow(),
                  storage_policy=dict(persist_results=False,scope="session_memory"))
    raw_queries=raw_snapshot(config)
    def update(fraction,message,**extra):
        if progress:progress(dict(state="running",fraction=fraction,message=message,run_id=run_id,**extra))
    update(0,"检查输入与只读引力势")
    before=verify_originals()
    if not before["ok"]:raise ValueError("原始科学文件完整性检查失败")
    validate_config(config)
    pot,finder=load_readonly_potential(config["potential"])
    code=["sdw/science.py","sdw/potentials.py","sdw/fields.py","sdw/sampling.py","sdw/distances.py","sdw/distance_models.py","sdw/rv_prior.py","sdw/memory_calculation.py","sdw/memory_potential.py"]
    metadata=dict(run_id=run_id,started_at=utcnow(),dependencies=dependency_versions(),
        original_code_hashes=original_hashes(),original_integrity_before=before,
        application_hashes={p:hashlib.sha256((APP/p).read_bytes()).hexdigest() for p in code},
        fields=FIELDS,potential_probe=check_potential(pot),branches={},
        storage_policy=config["storage_policy"],
        conventions=dict(coordinates="ICRS at saved target ref_epoch; native right-handed Galactocentric, Sun=(-R0,0,z0)",
            pmra="dRA/dt*cos(dec) mas/yr; ra_error=sigma_RA*cos(dec) mas",rotation="vPhi prograde negative; jphi=-native Lz prograde positive",
            velocity="Same unchanged sdw.science transform; position tilt retained, velocity has no matching tilt",
            time="kpc/(km/s); dop853 adaptive steps; extrema from the original orbit helper",
            conditions="Potential and solar parameters fixed; identical scientific inputs in both storage modes"))
    result=dict(path=None,persistent=False,run_id=run_id,config=config,metadata=metadata,samples={},inputs={},summaries={},
                raw_queries=raw_queries,plots={},status=dict(state="running",fraction=0,message="计算中",run_id=run_id))
    total=len(config["branches"])
    for j,distance in enumerate(config["branches"]):
        key=distance["key"]
        try:
            # Identical stream construction to sdw.worker, including branch key.
            key_seed=int(fingerprint(key)[:8],16)
            seed=np.random.SeedSequence([config["seed"],key_seed]).generate_state(1).item()
            samples,sampling_meta=generate_samples(config["target"],distance,config["final_rv"],
                n=config["n_samples"],seed=seed,missing_correlations=config["missing_correlations"])
            prefix=str(config["target"]["source_id"])
            inputs=pd.DataFrame(samples);inputs.insert(1,"source_id",prefix)
            result["inputs"][key]=inputs
            def branch_progress(done,n):update((j+done/n)/total,f"{key}：{done:,} / {n:,} 次（仅内存）")
            merged,stats=compute_shared(samples,pot,finder,config["solar"],config["integration"],branch_progress)
            frame=pd.DataFrame(merged);frame.insert(1,"source_id",prefix);frame.insert(2,"distance_source",key)
            summary=summarize(merged,key)
            result["samples"][key]=frame;result["summaries"][key]=summary
            counts={col:frame[col].value_counts().to_dict() for col in ("input_reason","dynamics_reason","action_reason")}
            metadata["branches"][key]=dict(status="complete",sampling=sampling_meta,statistics=stats,reasons=counts,
                valid_per_variable=dict(zip(summary.variable,summary.n_valid.map(int))))
        except Exception as exc:
            metadata["branches"][key]=dict(status="failed",reason=str(exc),traceback=traceback.format_exc())
    metadata.update(finished_at=utcnow(),original_integrity_after=verify_originals())
    if not metadata["original_integrity_after"]["ok"]:raise ValueError("原始文件完整性校验未通过")
    errors=[k for k,v in metadata["branches"].items() if v["status"]=="failed"]
    state="failed" if len(errors)==total else "complete_with_errors" if errors else "complete"
    result["status"]=dict(state=state,fraction=1,message=f"已完成 {total-len(errors)} 个距离分支；结果仅保留在内存",branch_errors=errors,run_id=run_id)
    return result
