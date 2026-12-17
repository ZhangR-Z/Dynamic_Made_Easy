"""Import a saved joint MC table, never an offline observation query."""
import io
import hashlib
import pandas as pd
from ..paths import RUNS
from ..common import write_json,fingerprint,utcnow
from .reference_frame import observation_frame


def import_joint_samples(data,metadata=None):
    metadata=dict(metadata or {});frame=pd.read_parquet(io.BytesIO(data))
    obs,notes=observation_frame(frame,metadata.get("n_samples"))
    if "sample_id" not in frame:frame["sample_id"]=obs.sample_id.to_numpy()
    if len(frame)!=len(obs):frame=obs.merge(frame,on="sample_id",how="left",suffixes=("","_imported"),validate="one_to_one",sort=False)
    key=fingerprint(dict(file_sha256=hashlib.sha256(data).hexdigest(),metadata=metadata))
    path=RUNS/("imported_mc_"+key[:20])
    if path.exists():return path
    path.mkdir()
    (path/"original_joint_mc.parquet").write_bytes(data)
    frame.to_parquet(path/"imported_samples_imported.parquet",index=False)
    write_json(path/"config.json",dict(run_id=path.name,n_samples=len(obs),seed=metadata.get("seed"),
        target=metadata.get("target",{}),potential=metadata.get("potential",{}),solar=metadata.get("solar",{}),
        integration=metadata.get("integration",{}),final_rv=metadata.get("final_rv",{}),
        branches=[dict(key="imported")],imported_mc=True,import_notes=notes,created_at=utcnow(),
        units="ra/dec deg; distance kpc; pmra/pmdec mas/yr; rv km/s"))
    # Missing implementation provenance intentionally forces a reference
    # recomputation; a model name in an uploaded JSON cannot authorize reuse.
    write_json(path/"metadata.json",dict(imported_metadata=metadata))
    write_json(path/"status.json",dict(state="complete",message="导入已保存联合 MC；未重新抽样",fraction=1))
    return path
