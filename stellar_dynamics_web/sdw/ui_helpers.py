"""Bounded UI state and on-demand inspection; scientific arrays stay unchanged."""
from pathlib import Path
import uuid
import zipfile
import secrets

import pandas as pd
import streamlit as st

from .common import dumps, fingerprint
from .paths import RUNTIME, inside_app
from .plot_limits import RANGE_INPUT_KEYS


def randomize_mc_seed():
    """Initialize once, or refresh on checking, before preview/configuration."""
    if "mc_seed" not in st.session_state or st.session_state.get("mc_random_seed",False):
        st.session_state.mc_seed=secrets.randbits(32)


def error_message(exc):
    st.error(f"{getattr(exc,'status','invalid_input')} · {exc}")


def dataframe(rows,**kwargs):
    if rows:
        frame=pd.DataFrame(rows)
        for col in frame.select_dtypes(include="object"):
            frame[col]=frame[col].map(lambda v:dumps(v) if isinstance(v,(dict,list)) else ("—" if v is None else str(v)))
        st.dataframe(frame,use_container_width=True,hide_index=True,**kwargs)


def requested_json(value,key):
    """An outer expander does not defer its Python or frontend work."""
    if st.button("查看详细内容",key=key):
        st.json(value,expanded=False)


def manifest(path,samples_only=False):
    path=inside_app(path)
    if samples_only:
        files=[path/"config.json",path/"status.json",path/"metadata.json",*path.glob("*_samples_*.parquet"),
               *path.glob("*_inputs_*.parquet"),*path.glob("*_summary_*.csv")]
    else:
        from .storage import run_files
        files=run_files(path)
    return tuple((str(p.relative_to(path)),p.stat().st_size,p.stat().st_mtime_ns) for p in sorted(files) if p.is_file())


def cached_run(state,path):
    """Exactly one viewed run per session; invalidate on actual file changes."""
    from .storage import load_run
    path=inside_app(path)
    revision=(str(path),manifest(path,samples_only=True))
    entry=state.get("_viewed_run_cache")
    if entry is None or entry["revision"]!=revision:
        entry=dict(revision=revision,result=load_run(path))
        state["_viewed_run_cache"]=entry
    return entry["result"]


def clear_view_cache(state):
    for key in ("_viewed_run_cache","last_plot","exported_plot","_prepared_zip","_prepared_single_file","_prepared_sample_csv",
                "_prepared_memory_file","_prepared_memory_zip","_memory_plot_export",
                "_gc_existing_plot","_gc_existing_html","_gc_existing_zip","_stream_plot","_stream_html","_stream_window_target",
                "_literature_projection","_literature_projection_html")+RANGE_INPUT_KEYS:
        state.pop(key,None)


def cached_rv_figure(state,records,group,display):
    from .plots import rv_series
    fields=("survey","release","observation_id","rv","rv_error","time_plot_group","time_plot_value",
            "time_raw","time_format","time_scale","time_precision","record_type","time_note","time_bin_days","duplicate_of","quality_ok",
            "time_bjd_tdb","time_bjd_tdb_start","time_bjd_tdb_end","time_conversion_note","snr","snr_band","snr_definition","snr_field")
    revision=fingerprint([group,display,[{k:r.get(k) for k in fields} for r in records]])
    entry=state.get("_rv_chart_cache")
    if entry is None or entry["revision"]!=revision:
        entry=dict(revision=revision,figure=rv_series(records,group,display))
        state["_rv_chart_cache"]=entry
    return entry["figure"]


def prepared_rv_records(state,records,target):
    """One cached timestamp table; ordinary reruns do not recalculate light time."""
    from .rv_time import unified_time,observer_site
    from .rv_snr import spectral_snr
    keys=("record_id","time_raw","time_format","time_scale","time_reference","time_mjd_utc",
          "time_plot_group","time_plot_value","time_bin_days","time_range_mjd_utc")
    direction={k:target.get(k) for k in ("ra","dec","pmra","pmdec","ref_epoch")}
    revision=fingerprint([direction,[dict({k:r.get(k) for k in keys},site=observer_site(r)) for r in records]])
    entry=state.get("_rv_time_cache")
    if entry is None or entry["revision"]!=revision:
        entry=dict(revision=revision,times=[unified_time(r,target) for r in records])
        state["_rv_time_cache"]=entry
    return [{**r,**spectral_snr(r),**tm} for r,tm in zip(records,entry["times"])]


def prepare_bundle(path):
    """Stream ZIP to the new runtime directory; never accumulate ZIP buffers."""
    path=inside_app(path)
    revision=manifest(path)
    directory=RUNTIME/"downloads"
    directory.mkdir(exist_ok=True)
    destination=directory/("ui_bundle_"+fingerprint([str(path),revision])+".zip")
    if not destination.exists():
        temporary=directory/(uuid.uuid4().hex+".zip.tmp")
        try:
            with zipfile.ZipFile(temporary,"w",compression=zipfile.ZIP_DEFLATED) as archive:
                for name,_,_ in revision:
                    archive.write(path/name,name)
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)
    return dict(run=str(path),revision=revision,path=str(destination))


def tail_text(path,limit=16000):
    with Path(path).open("rb") as stream:
        stream.seek(0,2)
        stream.seek(max(0,stream.tell()-limit))
        return stream.read(limit).decode("utf-8",errors="replace")
