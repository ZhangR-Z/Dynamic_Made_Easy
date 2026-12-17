"""Versioned evaluation, reload and light exports, respecting run save mode."""
from io import BytesIO
import json
import re
from pathlib import Path
import uuid
import zipfile
import hashlib
import numpy as np
import pandas as pd
from ..common import dumps, fingerprint, normalize_asymmetric_errors, utcnow
from ..paths import inside_app
from .engine import evaluate, sample_digest
from .catalogue import load_catalogue


def observation_signature(config):
    return fingerprint({k:config.get(k) for k in ("target","branches","final_rv","seed","n_samples","missing_correlations")})


def evaluate_result(result):
    cat=load_catalogue();config=result["config"]
    branches=[]
    distances={b["key"]:b for b in config.get("branches",[])}
    for branch,samples in result["samples"].items():
        branches.append(evaluate(config["target"],samples,distance=distances.get(branch,{}),
                                 final_rv=config.get("final_rv"),catalogue=cat,branch=branch))
    output=dict(evaluation_id=uuid.uuid4().hex,created_at=utcnow(),run_id=result["run_id"],
                observation_signature=observation_signature(config),catalogue_version=cat["version"],
                branches=branches,persistent=bool(result.get("persistent",True)),
                upstream_sample_digests={k:sample_digest(v) for k,v in result["samples"].items()})
    output["implementation_sha256"]={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in Path(__file__).parent.glob("*.py")}
    output["dependencies"]={"numpy":np.__version__,"pandas":pd.__version__}
    if output["persistent"]:
        root=inside_app(Path(result["path"])/"gc_dwarf"/output["evaluation_id"])
        root.mkdir(parents=True,exist_ok=False)
        for name,data in evaluation_files(output):(root/name).write_bytes(data)
        (root.parent/"latest.json").write_text(dumps(dict(evaluation_id=output["evaluation_id"])),encoding="utf-8")
    result["gc_dwarf"]=output
    return output


def restore_evaluation(result):
    evaluation=result.get("gc_dwarf")
    if not evaluation:
        if not result.get("persistent",True):return None
        pointer=Path(result["path"])/"gc_dwarf/latest.json"
        if not pointer.is_file():return None
        eid=json.loads(pointer.read_text())["evaluation_id"]
        if not isinstance(eid,str) or len(eid)!=32 or any(c not in "0123456789abcdef" for c in eid):raise ValueError("无效 GC/dwarf evaluation ID")
        path=pointer.parent/eid/"details.json"
        evaluation=json.loads(path.read_text(encoding="utf-8"))
    if evaluation.get("observation_signature")!=observation_signature(result["config"]):
        raise ValueError("保存的 GC/dwarf 结果不对应当前观测配置，请重新计算关联")
    expected=evaluation.get("upstream_sample_digests",{})
    if expected!={k:sample_digest(v) for k,v in result["samples"].items()}:
        raise ValueError("保存的 GC/dwarf 结果不对应当前 MC 样本")
    result["gc_dwarf"] = normalize_asymmetric_errors(evaluation)
    return result["gc_dwarf"]


def summary_frame(evaluation):
    rows=[row for branch in evaluation["branches"] for row in branch["rows"]]
    return pd.DataFrame(rows)


def evaluation_files(evaluation):
    yield "details.json",dumps(normalize_asymmetric_errors(evaluation)).encode("utf-8")
    yield "summary.csv",summary_frame(evaluation).to_csv(index=False).encode("utf-8-sig")
    yield "analysis.log",("\n".join(["GC/dwarf observable-only compatibility", "created_at="+evaluation["created_at"],
        "run_id="+evaluation["run_id"],*[f"branch={b['branch']}; n={b['n_samples']}; spatial_candidates={len(b['details'])}; digest={b['sample_digest']}" for b in evaluation["branches"]]])+"\n").encode("utf-8")
    for branch in evaluation["branches"]:
        # keys are catalogue-generated, but sanitize for future providers too
        value=branch["branch"]
        name=value if re.fullmatch(r"[A-Za-z0-9_-]{1,120}",value) else fingerprint(value)[:24]
        yield "summary_"+name+".csv",pd.DataFrame(branch["rows"]).to_csv(index=False).encode("utf-8-sig")


def evaluation_zip(evaluation):
    from ..memory_exports import zip_files
    return zip_files(evaluation_files(evaluation))


def create_observation_result(config, *, persistent=False):
    from .observations import draw_observations
    from ..paths import APP
    run_id="observations_"+uuid.uuid4().hex
    result=dict(run_id=run_id,path=APP/"gc_dwarf_runs"/run_id,persistent=persistent,
                config=config,samples={},metadata=dict(created_at=utcnow(),mode="observable_only",sampling={}))
    for distance in config["branches"]:
        key=distance["key"]
        branch_seed=np.random.SeedSequence([config["seed"],int(fingerprint(key)[:8],16)]).generate_state(1).item()
        frame,meta=draw_observations(config["target"],distance,config.get("final_rv"),
            n=config["n_samples"],seed=branch_seed,missing_correlations=config["missing_correlations"])
        meta["master_seed"]=config["seed"];meta["seed_derivation"]="same as sdw.worker: SeedSequence([master_seed, int(fingerprint(branch_key)[:8],16)])"
        result["samples"][key]=frame;result["metadata"]["sampling"][key]=meta
    if persistent:
        root=inside_app(result["path"]);root.mkdir(parents=True,exist_ok=False)
        (root/"config.json").write_text(dumps(config),encoding="utf-8")
        (root/"metadata.json").write_text(dumps(result["metadata"]),encoding="utf-8")
        for i,(branch,frame) in enumerate(result["samples"].items()):
            frame.to_parquet(root/f"observations_{i}.parquet",index=False)
        (root/"branches.json").write_text(dumps(list(result["samples"])),encoding="utf-8")
    evaluate_result(result)
    return result


def load_observation_result(path):
    path=inside_app(path)
    config=json.loads((path/"config.json").read_text())
    branches=json.loads((path/"branches.json").read_text())
    result=dict(run_id=path.name,path=path,persistent=True,config=config,
                metadata=json.loads((path/"metadata.json").read_text()),
                samples={branch:pd.read_parquet(path/f"observations_{i}.parquet") for i,branch in enumerate(branches)})
    restore_evaluation(result)
    return result


def observation_zip(result):
    """One copy of input draws, not a repeated copy for every candidate."""
    if result.get("persistent",True):
        from ..storage import zip_run
        return zip_run(result["path"])
    from ..memory_exports import parquet_bytes
    stream=BytesIO()
    with zipfile.ZipFile(stream,"w",compression=zipfile.ZIP_DEFLATED) as z:
        for name,value in (("config.json",result["config"]),("metadata.json",result["metadata"]),("branches.json",list(result["samples"]))):
            z.writestr(name,dumps(value))
        for i,frame in enumerate(result["samples"].values()):z.writestr(f"observations_{i}.parquet",parquet_bytes(frame))
        evaluation=result["gc_dwarf"]
        root="gc_dwarf/"+evaluation["evaluation_id"]+"/"
        for name,data in evaluation_files(evaluation):z.writestr(root+name,data)
        z.writestr("gc_dwarf/latest.json",dumps(dict(evaluation_id=evaluation["evaluation_id"])))
        for name,data in result.get("plots",{}).items():z.writestr(name,data)
    return stream.getvalue()
