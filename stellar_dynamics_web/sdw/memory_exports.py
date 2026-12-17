"""Explicit downloads serialized in RAM; no staging directory or temp files."""
import io
import json
import zipfile
import hashlib
from copy import deepcopy
from pathlib import Path
import pandas as pd
from .common import dumps,fingerprint
from .fields import FIELDS
from .paths import RUNTIME
from .storage import normalize_summary


def parquet_bytes(frame):
    stream=io.BytesIO();frame.to_parquet(stream,index=False);return stream.getvalue()


def csv_bytes(frame):
    frame=frame.copy()
    if "reason_counts" in frame:frame["reason_counts"]=frame.reason_counts.map(lambda v:json.dumps(v,ensure_ascii=False))
    return frame.to_csv(index=False).encode("utf-8-sig")


def sample_csv_bytes(frame):
    """Keep row order and raw values for the same physical fields as the MC summary."""
    columns = [name for name in frame if name in FIELDS]
    if not columns:
        raise ValueError("样本没有可导出的物理量")
    values = frame[columns]
    if values.select_dtypes(include="number").shape[1] != len(columns):
        values = values.apply(pd.to_numeric)
    return values.to_csv(index=False, na_rep="NaN").encode("ascii")


def json_bytes(value):return dumps(value).encode("utf-8")


def revision(result):
    association=result.get("association")
    plot_revision=lambda plots:[(k,hashlib.sha256(v).hexdigest()) for k,v in sorted(plots.items())]
    return fingerprint(dict(run_id=result["run_id"],plots=plot_revision(result.get("plots",{})),
        association=dict(id=association.get("evaluation_id"),job=association["status"].get("run_id"),
                         created=association["metadata"].get("created_at")) if association else None,
        association_plots=plot_revision(association.get("plots",{})) if association else [],
        literature_evaluation=(result.get("literature_association") or {}).get("evaluation_id"),
        gc_dwarf_evaluation=(result.get("gc_dwarf") or {}).get("evaluation_id"),
        stream_track_evaluation=(result.get("stream_tracks") or {}).get("evaluation_id")))


def _raw_files(config):
    files={}
    def visit(value):
        if isinstance(value,dict):
            path=value.get("raw_file")
            if isinstance(path,str):
                path=Path(path).resolve()
                if RUNTIME in path.parents and path.is_file():
                    name="raw_queries/"+path.name
                    value["run_raw_file"]=name;files[name]=path
            for sub in list(value.values()):visit(sub)
        elif isinstance(value,list):
            for sub in value:visit(sub)
    visit(config)
    return files


def raw_snapshot(config):
    """Freeze raw query bytes alongside the copied run config, without writes."""
    return {name:path.read_bytes() for name,path in _raw_files(config).items()}


def files(result):
    """Yield the normal reloadable run format, from in-memory frames only."""
    from .substructure.cache import safe_name
    if result.get("persistent",True):raise ValueError("内存下载仅适用于未保存结果")
    config=deepcopy(result["config"])
    raw=result.get("raw_queries")
    if raw is None:raw=raw_snapshot(config)
    for name,value in [("config.json",config),("status.json",result["status"]),("metadata.json",result.get("metadata",{})),
                       ("target.json",config["target"]),("final_rv.json",config["final_rv"]),
                       ("rv_records.json",config.get("rv_records",[])),("distance_candidates.json",config.get("distance_candidates",config["branches"]))]:
        yield name,json_bytes(value)
    yield "potential.ini",config["potential"]["ini_text"].encode()
    yield "run.log",result.get("log","").encode("utf-8")
    for name,data in raw.items():yield name,data
    prefix=str(config["target"]["source_id"])
    for branch,frame in result.get("inputs",{}).items():yield f"{prefix}_inputs_{safe_name(branch)}.parquet",parquet_bytes(frame)
    for branch,frame in result["samples"].items():yield f"{prefix}_samples_{safe_name(branch)}.parquet",parquet_bytes(frame)
    summaries = {key: normalize_summary(frame) for key, frame in result["summaries"].items()}
    for branch,frame in summaries.items():yield f"{prefix}_summary_{safe_name(branch)}.csv",csv_bytes(frame)
    if summaries:yield "summary_all.csv",csv_bytes(pd.concat(summaries.values(),ignore_index=True))
    for name,data in result.get("plots",{}).items():yield name,data
    literature=result.get("literature_association")
    if literature:
        from .associations.service import evaluation_files
        root="associations/"+literature["evaluation_id"]+"/"
        for name,data in evaluation_files(literature):yield root+name,data
        yield "associations/latest.json",json_bytes(dict(evaluation_id=literature["evaluation_id"]))
    gc_dwarf=result.get("gc_dwarf")
    if gc_dwarf:
        from .gc_dwarf.service import evaluation_files
        root="gc_dwarf/"+gc_dwarf["evaluation_id"]+"/"
        for name,data in evaluation_files(gc_dwarf):yield root+name,data
        yield "gc_dwarf/latest.json",json_bytes(dict(evaluation_id=gc_dwarf["evaluation_id"]))
    association=result.get("association")
    stream_tracks=result.get('stream_tracks')
    if stream_tracks:
        from .streams.service import evaluation_files
        root='stream_tracks/'+stream_tracks['evaluation_id']+'/'
        for name,data in evaluation_files(stream_tracks):yield root+name,data
        yield 'stream_tracks/latest.json',json_bytes(dict(evaluation_id=stream_tracks['evaluation_id']))
    if not association:return
    root="substructure/evaluations/"+association["evaluation_id"]+"/"
    meta=deepcopy(association["metadata"])
    for branch,values in association["branches"].items():
        key=safe_name(branch);entry=meta["branches"][branch]
        feature="substructure/features/"+entry["feature_key"]+f"/substructure_reference_features_{key}.parquet"
        entry["features_run_relative"]=feature
        yield feature,parquet_bytes(values["features"])
        yield root+f"substructure_sample_flags_{key}.parquet",parquet_bytes(values["flags"])
        yield root+f"substructure_chemistry_samples_{key}.parquet",parquet_bytes(values["chemistry"])
        yield root+f"substructure_chemistry_metadata_{key}.json",json_bytes(entry["chemistry"])
        rows=association["summary"][association["summary"].distance_source==branch]
        yield root+f"substructure_summary_{key}.csv",csv_bytes(rows)
        yield root+f"substructure_summary_{key}.json",json_bytes(rows.to_dict("records"))
    yield root+"status.json",json_bytes(association["status"])
    yield root+"association.log",association.get("log","").encode("utf-8")
    yield root+"substructure_reference_metadata.json",json_bytes(meta)
    yield root+"substructure_criteria_snapshot.json",json_bytes(association["criteria_snapshot"])
    yield root+"substructure_summary.csv",csv_bytes(association["summary"])
    yield root+"substructure_summary.json",json_bytes(association["summary"].to_dict("records"))
    if association.get("posterior_input"):
        original=association["posterior_input"]
        yield root+"chemical_posterior_input."+original["format"],original["data"]
    for name,data in association.get("plots",{}).items():yield root+name,data


def bundle(result):
    return zip_files(files(result))


def zip_files(entries):
    """One ZIP serializer for explicit, in-memory downloads across modules."""
    stream=io.BytesIO()
    with zipfile.ZipFile(stream,"w",compression=zipfile.ZIP_DEFLATED) as archive:
        for name,data in entries:archive.writestr(name,data)
    return stream.getvalue()
