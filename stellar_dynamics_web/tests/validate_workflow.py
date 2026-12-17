"""Expensive acceptance check: synthetic all mode, 3 independent 10,000-sample branches.
Run explicitly; this is a real Agama calculation, but synthetic observations/catalogs.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sdw.paths import APP,RUNS,RUNTIME
from sdw.common import read_json,write_json,fingerprint,utcnow,verify_originals
from sdw.distances import gaia_distance,quantile_distance
from sdw.storage import load_run,zip_run,import_run,validate_config
from sdw.worker import run
from sdw.potentials import model_spec,SOLAR
from sdw.sampling import generate_samples
from sdw.plots import histogram,scatter,export_plot
import numpy as np
import pandas as pd
import time


def main():
    t=read_json(APP/"examples/target_template.json")
    branches=[gaia_distance(t),
              quantile_distance("bj2021_geo","合成 BJ 分位数（仅测试）",.8,1.,1.3,release="SYNTHETIC TEST"),
              quantile_distance("starhorse","合成 StarHorse 分位数（仅测试）",.9,1.1,1.4,release="SYNTHETIC TEST")]
    run_id="validation_all_"+str(time.time_ns())
    path=RUNS/run_id
    path.mkdir()
    c=dict(target=t,distance_mode="all",branches=branches,distance_candidates=branches,
           rv_records=[],final_rv={"value":35.,"error":1.,"method":"synthetic verification"},
           potential=model_spec("McMillan2017"),solar=SOLAR["项目当前方案"],n_samples=10000,seed=42,
           missing_correlations="error",integration=dict(periods=10.,accuracy=1e-8,max_time=20.,clock="legacy_clipped",chunk_size=128))
    validate_config(c)
    c["config_fingerprint"]=fingerprint(c)
    c.update(run_id=run_id,created_at=utcnow())
    write_json(path/"config.json",c)
    write_json(path/"status.json",dict(state="queued",fraction=0,message="acceptance verification"))
    print("RUN",path,flush=True)
    start=time.monotonic()
    run(path)
    result=load_run(path)
    assert result["status"]["state"]=="complete",result["status"]
    assert set(result["samples"])=={"gaia_zpc","bj2021_geo","starhorse"}
    replay={}
    for branch in branches:
        key=branch["key"]
        df=result["samples"][key]
        assert len(df)==10000 and df.sample_id.is_unique
        assert (df.source_id==t["source_id"]).all()
        assert (df.dyn_input_sha256==df.action_input_sha256).all()
        seed=np.random.SeedSequence([42,int(fingerprint(key)[:8],16)]).generate_state(1).item()
        samples,_=generate_samples(t,branch,c["final_rv"],10000,seed)
        for field in ["sample_id","ra","dec","distance","pmra","pmdec","rv"]:
            np.testing.assert_array_equal(df[field],samples[field])
        replay[key]=dict(n_total=len(df),n_valid=int(df.valid.sum()),reproducible_inputs=True,shared_inputs=True)
    assert not np.array_equal(result["samples"]["gaia_zpc"].distance,result["samples"]["bj2021_geo"].distance)
    h=histogram(result["samples"],"E",50)
    s=scatter(result["samples"],"E","jphi")
    export_plot(path,result["samples"],"histogram","E",bins=50,fig=h)
    export_plot(path,result["samples"],"scatter","E","jphi",fig=s)
    imported=import_run(zip_run(path))
    reread=load_run(imported)
    for key in result["samples"]:
        pd.testing.assert_frame_equal(reread["samples"][key],result["samples"][key])
    report=dict(run_id=run_id,synthetic_observations=True,actual_agama_computation=True,branches=replay,
                elapsed_seconds=time.monotonic()-start,zip_roundtrip=True,png_html_export=True,
                integrity=verify_originals(),finished_at=utcnow())
    write_json(RUNTIME/"acceptance_report.json",report)
    print(report,flush=True)


if __name__=="__main__":main()
