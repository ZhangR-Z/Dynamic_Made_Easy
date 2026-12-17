"""Small UI helpers for one unsaved result and explicit RAM-only downloads."""
import uuid
import streamlit as st
from .memory_exports import parquet_bytes,csv_bytes,json_bytes,bundle,revision
from .plot_format import scientific_axes
from .storage import normalize_summary


def result_key(result):
    return str(result["path"]) if result.get("persistent",True) else "memory:"+result["run_id"]


def release_memory(state):
    for key in ("_memory_result","_memory_view","_memory_association_job","_prepared_memory_file","_prepared_memory_zip","_memory_plot_export"):
        state.pop(key,None)
    job=state.get("_memory_job")
    if job is not None and job.status()["state"] in {"complete","complete_with_errors","failed"}:state.pop("_memory_job",None)


def prepare_html(result,figure,folder="figures"):
    name=folder+"/plot_"+uuid.uuid4().hex[:8]+".html"
    data=scientific_axes(figure).to_html(include_plotlyjs=True,full_html=True).encode("utf-8")
    # Keep one exported figure per panel, not every intermediate plot.
    plots=result.setdefault("plots",{})
    for old in [k for k in plots if k.startswith(folder+"/")]:plots.pop(old)
    plots[name]=data
    return name,data


def downloads_panel(result):
    ss=st.session_state;key=result["run_id"]
    st.caption("结果尚未写入本地。以下内容在内存中准备；点击下载后由浏览器保存。")
    with st.expander("下载本次未保存结果"):
        tables={"汇总 CSV":result["summaries"],"MC 样本 Parquet":result["samples"],"MC 输入 Parquet":result.get("inputs",{})}
        kinds=[kind for kind,table in tables.items() if table]+["运行配置 JSON"]
        kind=st.selectbox("选择下载内容",kinds,key="memory_download_kind")
        branches=list(tables.get(kind,{}))
        branch=st.selectbox("下载的距离来源",branches,index=0 if branches else None,key="memory_download_branch") if branches else None
        signature=(key,kind,branch)
        if st.button("准备内存文件下载",disabled=not branch and kind!="运行配置 JSON"):
            sid=result["config"]["target"]["source_id"]
            if kind=="汇总 CSV":
                name=f"{sid}_summary_{branch}.csv"
                data=csv_bytes(normalize_summary(result["summaries"][branch]))
            elif kind=="MC 样本 Parquet":name=f"{sid}_samples_{branch}.parquet";data=parquet_bytes(result["samples"][branch])
            elif kind=="MC 输入 Parquet":name=f"{sid}_inputs_{branch}.parquet";data=parquet_bytes(result["inputs"][branch])
            else:name="config.json";data=json_bytes(result["config"])
            ss["_prepared_memory_file"]=dict(signature=signature,name=name,data=data)
        prepared=ss.get("_prepared_memory_file")
        if prepared and prepared["signature"]==signature:
            st.download_button("下载内存文件",prepared["data"],file_name=prepared["name"])
        if st.button("准备本次结果 ZIP（仅内存）"):
            with st.spinner("在内存中打包…"):
                ss["_prepared_memory_zip"]=dict(run_id=key,revision=revision(result),data=bundle(result))
        prepared=ss.get("_prepared_memory_zip")
        if prepared and prepared["run_id"]==key:
            if prepared["revision"]==revision(result):st.download_button("下载本次结果 ZIP",prepared["data"],file_name=key+".zip")
            else:st.caption("图形或子结构结果有更新，请重新准备 ZIP。")
