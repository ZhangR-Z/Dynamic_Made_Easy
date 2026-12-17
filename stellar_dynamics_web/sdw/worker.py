from .paths import APP, inside_app
from .common import write_json, read_json, original_hashes, verify_originals, utcnow, fingerprint
from .storage import summarize, dependency_versions, LOCK
from .sampling import generate_samples
from .potentials import load_potential, check_potential
from .science import compute_shared
from .fields import FIELDS
import os
import sys
import traceback
import numpy as np
import pandas as pd
from pathlib import Path


def run(path):
    path=inside_app(path)
    config=read_json(path/"config.json")
    def status(state,fraction,message,**extra):
        write_json(path/"status.json",dict(state=state,fraction=fraction,message=message,pid=os.getpid(),
                                           updated_at=utcnow(),run_id=config["run_id"],**extra))
    try:
        status("running",0,"检查原文件与引力势")
        before=verify_originals()
        if not before["ok"]:
            raise ValueError(f"原项目文件已与检查时基线不同：{before['changed']}；请核实后重新建立基线")
        from .storage import validate_config
        validate_config(config)
        pot,finder=load_potential(config["potential"],path/"potential.ini")
        metadata={"run_id":config["run_id"],"started_at":utcnow(),"dependencies":dependency_versions(),
                  "original_code_hashes":original_hashes(),"original_integrity_before":before,
                  "application_hashes":{str(p.relative_to(APP)):__import__("hashlib").sha256(p.read_bytes()).hexdigest()
                                        for p in APP.rglob("*.py") if ".venv" not in p.parts and "runtime" not in p.parts},
                  "fields":FIELDS,"potential_probe":check_potential(pot),"branches":{},
                  "conventions":{"coordinates":"ICRS 在目标 ref_epoch (TCB)；日心 RV 远离为正；项目右手银心坐标，太阳 (-R0,0,z0)",
                                 "pmra":"dRA/dt*cos(dec) mas/yr；ra_error=σ_RA*cos(dec) mas",
                                 "velocity":"原 cal_uvw 旋转矩阵，X 朝银心；原 cal_xyz 有 z0/R0 倾斜，但速度未作同样倾斜（保留原方法）",
                                 "rotation":"vPhi 顺行为负；jphi=-Lz 顺行为正",
                                 "time":"1 kpc/(km/s)≈0.9777922217 Gyr；dop853 自适应步长，极值取每个积分器自然步",
                                 "conditions":"引力势和太阳参数固定，未给误差的模型条件不参加 MC"}}
        write_json(path/"target.json",config["target"])
        write_json(path/"distance_candidates.json",config.get("distance_candidates",config["branches"]))
        write_json(path/"rv_records.json",config.get("rv_records",[]))
        write_json(path/"final_rv.json",config["final_rv"])
        total=len(config["branches"])
        summaries=[]
        for j,distance in enumerate(config["branches"]):
            key=distance["key"]
            try:
                # Stable independent stream per distance key, unaffected by missing/added branches.
                key_seed=int(fingerprint(key)[:8],16)
                seed=np.random.SeedSequence([config["seed"],key_seed]).generate_state(1).item()
                samples,sampling_meta=generate_samples(config["target"],distance,config["final_rv"],
                    n=config["n_samples"],seed=seed,missing_correlations=config["missing_correlations"])
                def progress(done,n):
                    status("running",(j+done/n)/total,f"{key}：{done:,} / {n:,} 次",branch=key,completed=done,n_total=n)
                # Persist inputs before integration: interrupted jobs retain actual sampled inputs.
                prefix=config["target"]["source_id"]
                input_frame=pd.DataFrame(samples)
                input_frame.insert(1,"source_id",str(prefix))
                input_frame.to_parquet(path/f"{prefix}_inputs_{key}.parquet",index=False)
                merged,stats=compute_shared(samples,pot,finder,config["solar"],config["integration"],progress)
                frame=pd.DataFrame(merged)
                frame.insert(1,"source_id",str(prefix))
                frame.insert(2,"distance_source",key)
                frame.to_parquet(path/f"{prefix}_samples_{key}.parquet",index=False)
                summary=summarize(merged,key)
                summary.to_csv(path/f"{prefix}_summary_{key}.csv",index=False)
                summaries.append(summary)
                counts={col:frame[col].value_counts().to_dict() for col in ["input_reason","dynamics_reason","action_reason"]}
                metadata["branches"][key]={"status":"complete","sampling":sampling_meta,"statistics":stats,"reasons":counts,
                                           "valid_per_variable":dict(zip(summary.variable,summary.n_valid.map(int)))}
            except Exception as exc:
                traceback.print_exc()
                metadata["branches"][key]={"status":"failed","reason":str(exc)}
            write_json(path/"metadata.json",metadata)
        if summaries:
            pd.concat(summaries,ignore_index=True).to_csv(path/"summary_all.csv",index=False)
        metadata["finished_at"]=utcnow()
        metadata["original_integrity_after"]=verify_originals()
        write_json(path/"metadata.json",metadata)
        if not metadata["original_integrity_after"]["ok"]:
            raise ValueError("原文件完整性校验未通过，见 metadata.json")
        errors=[k for k,v in metadata["branches"].items() if v["status"]=="failed"]
        if len(errors)==total:
            status("failed",1,"所有距离分支计算失败，见日志",branch_errors=errors)
        else:
            status("complete_with_errors" if errors else "complete",1,
                   f"已保存 {total-len(errors)} 个距离分支；失败分支 {len(errors)}",branch_errors=errors)
    except Exception as exc:
        traceback.print_exc()
        status("failed",0,f"{type(exc).__name__}: {exc}")
    finally:
        if LOCK.exists():
            try:
                if read_json(LOCK).get("run_id")==config["run_id"]:
                    LOCK.unlink()
            except Exception:
                pass


if __name__=="__main__":
    run(Path(sys.argv[1]))
