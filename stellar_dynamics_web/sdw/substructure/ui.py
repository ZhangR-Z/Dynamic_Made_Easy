"""A small entry point in the existing saved-results fragment."""
import json
from pathlib import Path
import pandas as pd
import streamlit as st
from ..common import read_json,fingerprint
from ..paths import RUNTIME,inside_app
from ..ui_helpers import error_message,tail_text
from .registry import STRUCTURES,CRITERIA,BY_ID,Criterion
from .references import REFERENCES,labels
from .reference_frame import SOLAR
from .cache import load_evaluation,safe_name,load_branch_features
from .derived_features import evaluation_vlsr
from .evaluator import MISSING_SAMPLE_POLICY
from .jobs import start_association,current_job
from .latex import latex_expression
from .plotting import criterion_plot,export_association_plot

CRITERION_UNITS = (
    r"能量 $E$ 的单位是 (km/s)²，角动量与作用量的单位是 kpc km/s，"
    "距离的单位是 kpc，速度的单位是 km/s，角度的单位是度。"
)
COMPATIBILITY_CAPTION = (
    "MC Criterion Compatibility Fraction（MC 判据相容率），不是严格的物理成员后验概率。"
    f"{len(STRUCTURES)}个子结构，{len(CRITERIA)}套判据。"
    "如用户设置的默认参数与子结构对比框架不同，则重新计算MC。"
)


def chemistry_controls(prefix,persist_inputs=True):
    config=dict(measurements={},source="",seed=271828,mgmn_mode="direct")
    with st.expander("Chemical Abundances（可选）"):
        st.caption("丰度单位 dex。留空表示缺失；只有值而没有误差时按固定输入处理，并记录误差未传播。默认化学与已保存观测 MC 独立。")
        mode=st.radio("化学数据方式",["丰度值与误差","已保存联合丰度后验"],key=prefix+"chem_mode",horizontal=True)
        config["source"]=st.text_input("化学数据来源 / 备注",key=prefix+"chem_source")
        config["seed"]=int(st.number_input("化学随机种子",min_value=0,max_value=2**32-1,value=271828,step=1,key=prefix+"chem_seed"))
        derived=st.checkbox("由 Mg/Fe − Mn/Fe 得到 Mg/Mn",key=prefix+"derived")
        config["mgmn_mode"]="derived" if derived else "direct"
        if mode=="丰度值与误差":
            fields=[("FeH","[Fe/H]"),("AlFe","[Al/Fe]")]+([("MgFe","[Mg/Fe]"),("MnFe","[Mn/Fe]")] if derived else [("MgMn","[Mg/Mn]")])
            for name,label in fields:
                a,b=st.columns(2)
                value=a.text_input(label+" (dex)",key=prefix+name,placeholder="可留空")
                error=b.text_input(label+" error (dex)",key=prefix+name+"_err",placeholder="留空时不传播误差")
                if value.strip():config["measurements"][name]=dict(value=float(value),error=float(error) if error.strip() else None)
            covariance=st.text_area("可选协方差 JSON（dex²）",key=prefix+"covariance",placeholder='{"fields":["FeH","AlFe"],"matrix":[[0.01,0.002],[0.002,0.01]]}')
            if covariance.strip():config["covariance"]=json.loads(covariance)
        else:
            upload=st.file_uploader("联合丰度样本 CSV / Parquet",type=["csv","parquet"],key=prefix+"chem_file")
            config["posterior_paired"]=st.checkbox("这些丰度与观测 MC 本身联合抽样，按 sample_id 一一对应",key=prefix+"chem_paired")
            st.caption("列名 FeH、AlFe、MgMn，或 MgFe、MnFe。未勾选时保留同一后验行内的丰度相关性，但与观测 MC 独立配对；勾选时要求全部 sample_id 精确对应。")
            if upload:
                data=upload.getvalue()
                if persist_inputs:
                    key=__import__("hashlib").sha256(data).hexdigest()
                    path=RUNTIME/"uploads"/("chemical_"+key+Path(upload.name).suffix)
                    if not path.exists():path.write_bytes(data)
                    config["posterior_file"]=str(path)
                else:
                    config.update(posterior_bytes=data,posterior_format=Path(upload.name).suffix.lstrip("."))
            else:config["posterior_missing"]=True
    return config


def _references(keys):
    for key in keys:
        r=REFERENCES[key]
        st.markdown(f"[{r['label']}]({r['url']}) · {r['title']}  \nDOI: {r['doi']} · ADS: `{r['ads_bibcode']}`")


def _criteria_overview():
    methods = {key: [] for key in STRUCTURES}
    for criterion in CRITERIA:
        references = (REFERENCES[key] for key in criterion.primary_references + criterion.compilation_references)
        citations = " · ".join(f"[{ref['label']}]({ref['url']})" for ref in references)
        formula = latex_expression(criterion.expression)
        title = criterion.label.replace("jphi", r"$J_{\phi}$")
        methods[criterion.structure_id].append(f"**{title}** · {citations}\n\n$$\n{formula}\n$$")

    with st.expander("已接入子结构的判断依据"):
        st.caption(f"参考引力势为 McMillan2017。太阳位置 $(X,Y,Z)=({-SOLAR['R0']:.2f},0,{SOLAR['z0']:g})$ kpc。")
        st.caption(rf"太阳速度 $(V_x,V_y,V_z)=({SOLAR['U']:g},{SOLAR['V']:g},{SOLAR['W']:g})$ km/s。"
                   rf"$V_y=V_{{y,\mathrm{{pec}}}}+V_{{\mathrm{{LSR}}}}={SOLAR['Vpec']:g}+{SOLAR['vlsr']:g}={SOLAR['V']:g}$ km/s。")
        st.caption(r"$J_{\phi}=-L_z$，顺行 $J_{\phi}>0$。$v_\phi$ 采用银心右手坐标系，顺行 $v_\phi<0$。")
        st.caption(r"$e$ 为偏心率，$\eta$ 为圆度。花括号内各式须同时满足，$\lor$ 表示至少满足一个分支。多边形包含边界。")
        st.caption(CRITERION_UNITS)
        st.markdown("\n\n".join(
            f"#### {name}\n\n" + "\n\n".join(methods[key]) for key, name in STRUCTURES.items()
        ))


def summary_view(summary,structure="All",sort=False):
    frame = summary if structure == "All" else summary[summary.structure_id == structure]
    # Archived results also retain the counts when their saved fraction is null.
    frame = frame.assign(fraction=frame.N_hit / frame.N_requested)
    if sort:frame=frame.sort_values("fraction",ascending=False,na_position="last",kind="stable")
    records=[]
    for row in frame.to_dict("records"):
        criterion=BY_ID.get(row["criterion_id"])
        current = criterion and row.get("criterion_version", "1.0.0") == criterion.criterion_version
        method = criterion.label if current else row["selection_method"] + ("（历史版本）" if criterion else "")
        records.append(dict(Structure=row["structure"],**{"Selection Method":method,
            "Reference":labels(criterion.primary_references) if current else row["reference"],
            "MC Hits":row["N_hit"],"MC Total":row["N_requested"],"Compatibility":f"{100 * row['fraction']:.2f}%",
            "Distance":row["distance_source"]}))
    order=["Structure","Compatibility","Selection Method","MC Hits","MC Total","Reference","Distance"]
    return pd.DataFrame(records,columns=order)


def clear_association_view(state):
    for key in ("_substructure_sample_view","_substructure_plot","_substructure_export"):
        state.pop(key,None)


def _sample_branch(evaluation,branch):
    if not evaluation.get("persistent",True):return evaluation["branches"][branch]
    ss=st.session_state;signature=(str(evaluation["path"]),branch)
    cached=ss.get("_substructure_sample_view")
    if not cached or cached["signature"]!=signature:
        path=evaluation["path"];key=safe_name(branch)
        files=evaluation["metadata"]["branches"][branch]
        cached=dict(signature=signature,features=load_branch_features(path,branch,files),
            flags=pd.read_parquet(path/f"substructure_sample_flags_{key}.parquet"),
            chemistry=pd.read_parquet(path/f"substructure_chemistry_samples_{key}.parquet"))
        ss["_substructure_sample_view"]=cached
    return cached


def _criteria_for_evaluation(evaluation, versions):
    """Use the archived rule when the same ID was evaluated under an older version."""
    available = {c.criterion_id: c for c in CRITERIA if versions.get(c.criterion_id) == c.criterion_version}
    older = [c for c in CRITERIA if c.criterion_id in versions and c.criterion_id not in available]
    if older:
        snapshot = evaluation.get("criteria_snapshot")
        if snapshot is None and evaluation.get("path") is not None:
            path = Path(evaluation["path"]) / "substructure_criteria_snapshot.json"
            snapshot = read_json(path) if path.is_file() else {}
        for definition in (snapshot or {}).get("criteria", ()):
            key = definition["criterion_id"]
            if key in BY_ID and key not in available and definition["criterion_version"] == versions.get(key):
                available[key] = Criterion.from_snapshot(definition)
    return available, older


def render_evaluation(evaluation,prefix):
    summary=evaluation["summary"];meta=evaluation["metadata"]
    vlsr=evaluation_vlsr(meta)
    persistent=evaluation.get("persistent",True)
    evaluation_id = str(evaluation["path"]) if persistent else "memory:" + evaluation["evaluation_id"]
    view_key = (evaluation_id, MISSING_SAMPLE_POLICY)
    saved_ids=set(summary.criterion_id)
    missing=[c for c in CRITERIA if c.criterion_id not in saved_ids]
    if missing:
        st.info(f"当前保存的分析未包含 {len(missing)} 套新增判据。点击“执行子结构关联”可复用参考特征缓存生成新版结果；历史结果保留。")
    versions = dict(zip(summary.criterion_id, summary.get("criterion_version", ["1.0.0"] * len(summary))))
    evaluated, older = _criteria_for_evaluation(evaluation, versions)
    if older:
        names = "、".join(c.label for c in older)
        st.info(f"{names} 的相容率来自历史版本。点击“执行子结构关联”可复用参考特征评估新版判据。")
    rv=meta.get("final_rv") or {}
    if rv.get("is_prior"):st.caption("本次子结构相容率使用主 MC 的同一批 RV 先验样本；没有重新抽取或当作观测 RV。")
    if meta.get("branch_errors"):st.warning("部分距离分支失败，已完成分支仍可查看："+str(meta["branch_errors"]))
    filter_col,sort_col=st.columns([3,2])
    structure=filter_col.selectbox("子结构筛选",["All",*STRUCTURES],format_func=lambda x:STRUCTURES.get(x,x),key=prefix+"structure")
    sort=sort_col.checkbox("按相容率降序",key=prefix+"sort")
    st.dataframe(summary_view(summary,structure,sort),hide_index=True,use_container_width=True,
        column_config={"Structure":st.column_config.TextColumn(width="small"),
                       "Compatibility":st.column_config.TextColumn(width="medium"),
                       "Selection Method":st.column_config.TextColumn(width="medium"),
                       "Reference":st.column_config.TextColumn(width="medium")})
    st.caption("Compatibility = 落在子结构判据内MC结果数 / MC总次数，仅代表该星与某子结构的相似程度，不能简单理解为该星属于该子结构的概率。")
    available=[c.criterion_id for c in CRITERIA if c.criterion_id in evaluated and (structure=="All" or c.structure_id==structure)]
    if not available:
        st.info("当前历史分析尚未包含此子结构，请执行子结构关联生成新版结果。")
        return
    cid=st.selectbox("判据详情 / 绘图",available,
        format_func=lambda key:STRUCTURES[evaluated[key].structure_id]+" — "+evaluated[key].label+" · "+labels(evaluated[key].primary_references),key=prefix+"criterion")
    criterion=evaluated[cid]
    with st.expander("Criterion Details / References"):
        st.write("Primary references")
        _references(criterion.primary_references)
        if criterion.compilation_references:
            st.write("Criteria adopted from")
            _references(criterion.compilation_references)
        st.latex(latex_expression(criterion.expression))
        st.caption(CRITERION_UNITS)
        if criterion.structure_id=="vmpd":
            st.caption(r"本次结果的 Toomre 中心 $V_{\mathrm{LSR}}$ 为 "
                       + (f"{vlsr:g} km/s。" if vlsr is not None else "未提供。"))
        for note in criterion.modifications:st.write("• "+note)
        st.caption("Internal ID: "+criterion.criterion_id+" · version: "+criterion.criterion_version)
        for row in summary[summary.criterion_id==cid].to_dict("records"):
            misses = row["N_requested"] - row["N_hit"]
            st.caption(f"{row['distance_source']} · N_requested={row['N_requested']} · N_hit={row['N_hit']} · "
                       f"N_fail={misses} · reason_counts={row['reason_counts']}")
    branches=list(meta["branches"])
    if branches:
        with st.form(prefix+"plot_form"):
            branch=st.selectbox("判据绘图距离来源",branches,key=prefix+"plot_branch") if len(branches)>1 else branches[0]
            pair=st.selectbox("判据投影",list(range(len(criterion.plots))),format_func=lambda i:" — ".join(x for x in criterion.plots[i] if x),key=prefix+cid+"projection")
            points=st.slider("散点最多显示样本数（判据计算仍使用全部样本）",100,20000,5000,100,key=prefix+"points")
            draw=st.form_submit_button("绘制已保存的判据结果" if persistent else "绘制当前判据结果")
        if draw:
            sample=_sample_branch(evaluation,branch);x,y=criterion.plots[pair]
            fig=criterion_plot(sample["features"],sample["flags"],criterion,x,y,sample["chemistry"],points,vlsr=vlsr)
            st.session_state["_substructure_plot"]=dict(evaluation=view_key,branch=branch,cid=cid,x=x,y=y,points=points,fig=fig)
        plot=st.session_state.get("_substructure_plot")
        shown = evaluated.get(plot["cid"]) if plot else None
        if shown and plot["evaluation"]==view_key and (plot["x"],plot["y"]) in shown.plots:
            st.caption("当前已生成图："+STRUCTURES[shown.structure_id]+" — "+shown.label+" · 距离来源："+plot["branch"])
            st.plotly_chart(plot["fig"],use_container_width=True,key="substructure_plot",config={"displaylogo":False})
            pm=plot["fig"].layout.meta
            st.caption(f"二维投影仅辅助查看；颜色来自完整多维判据。投影有效 {pm['N_finite_projection']}/{pm['N_requested']}，显示 {pm['N_displayed']} 行。")
            if persistent and st.button("导出判据图 HTML / PNG",key=prefix+"export"):
                sample=_sample_branch(evaluation,plot["branch"])
                paths=export_association_plot(evaluation["path"],sample["features"],sample["flags"],shown,plot["x"],plot["y"],sample["chemistry"],plot["points"],vlsr=vlsr)
                st.session_state["_substructure_export"]=(str(evaluation["path"]),[str(p) for p in paths])
            exported=st.session_state.get("_substructure_export")
            if persistent and exported and exported[0]==view_key:
                for path in map(Path,exported[1]):st.download_button("下载 "+path.suffix,path.read_bytes(),file_name=path.name,key=prefix+path.name)
            if not persistent:
                from ..memory_ui import prepare_html
                st.caption("PNG 可通过图右上角相机下载；交互 HTML 在内存中准备。")
                if st.button("准备判据图 HTML（仅内存）",key=prefix+"export_memory"):
                    name,data=prepare_html(evaluation,plot["fig"])
                    st.session_state["_substructure_export"]=(view_key,name,data)
                exported=st.session_state.get("_substructure_export")
                if exported and exported[0]==view_key:
                    st.download_button("下载判据图 HTML",exported[2],file_name=exported[1].split("/")[-1],key=prefix+"download_plot")
    with st.expander("参考配置、缓存与保存位置"):
        st.write(str(evaluation["path"]) if persistent else "仅保留在当前会话内存中")
        if st.button("查看完整参考元数据",key=prefix+"metadata"):
            st.json(meta,expanded=False)
        st.caption("逐样本特征、三值判据标记、化学样本、完整公式和文献快照"+
                   ("均已保存；下方单项下载和整次运行 ZIP 包含这些新增文件。" if persistent else "均保留在内存；下方可主动下载整次结果 ZIP。"))


def memory_association_panel(result):
    from ..memory_jobs import start_association as start_memory_association,active_job,TERMINAL
    prefix="sub_memory_"+result["run_id"]+"_"
    st.caption("沿用本次不保存设置：参考轨道、化学样本和判据结果均仅保留在内存。")
    chemistry=None;problem=None
    try:chemistry=chemistry_controls(prefix,persist_inputs=False)
    except (ValueError,TypeError,json.JSONDecodeError) as exc:problem=str(exc)
    st.caption(COMPATIBILITY_CAPTION)
    if st.button("执行子结构关联",type="primary",disabled=not bool(result["samples"]) or active_job() is not None,key=prefix+"execute"):
        try:
            if problem:raise ValueError(problem)
            if chemistry.get("posterior_missing"):raise ValueError("请选择联合化学后验文件，或使用丰度值与误差方式")
            st.session_state["_memory_association_job"]=start_memory_association(result,chemistry)
            st.rerun()
        except Exception as exc:error_message(exc)
    job=st.session_state.get("_memory_association_job")
    if job is not None:
        @st.fragment(run_every=2 if job.status()["state"] not in TERMINAL else None)
        def progress():
            status=job.status()
            st.progress(float(status.get("fraction",0)),text=status.get("message",""))
            if status["state"] in TERMINAL:
                if job.result is not None and result.get("association") is not job.result:
                    result["association"]=job.result
                    result["reference_cache"]=job.result["reference_cache"]
                    clear_association_view(st.session_state)
                    st.rerun()
                if status["state"]=="failed":
                    st.error(status.get("message","参考计算失败"))
                    if st.button("查看内存参考计算日志",key=prefix+"logs"):st.code(job.log_text(),language=None)
        progress()
    evaluation=result.get("association")
    if evaluation and evaluation["summary"].empty and evaluation["metadata"].get("branch_errors"):
        st.error("子结构分析未完成："+"；".join(branch+"："+value["reason"] for branch,value in evaluation["metadata"]["branch_errors"].items()))
    if evaluation and not evaluation["summary"].empty:render_evaluation(evaluation,prefix)


def association_panel(result):
    st.subheader("Galactic Substructure Association")
    _criteria_overview()
    if result is not None and not result.get("persistent",True):
        memory_association_panel(result)
        return
    with st.expander("导入已保存的联合 MC Parquet"):
        st.caption("也可直接加载本程序保存的运行或运行 ZIP。Parquet 必须包含同行的 ra、dec（deg）、distance（kpc）、pmra、pmdec（mas/yr）、rv（km/s），可含 sample_id；缺失时仅按此单一联合表的行序建立索引。")
        upload=st.file_uploader("联合 MC 文件",type=["parquet"],key="substructure_joint_mc")
        if st.button("加载 MC 文件用于关联",disabled=upload is None):
            try:
                from .imports import import_joint_samples
                st.session_state.view_run=str(import_joint_samples(upload.getvalue()))
                st.session_state["_memory_view"]=False
                st.rerun()
            except Exception as exc:error_message(exc)
    if result is None:
        st.info("先加载已保存的 MC 结果，再执行子结构关联。")
        return
    path=result["path"];prefix="sub_"+fingerprint(str(path))[:12]+"_"
    chemistry=None;problem=None
    with st.container():
        try:chemistry=chemistry_controls(prefix)
        except (ValueError,TypeError,json.JSONDecodeError) as exc:problem=str(exc)
        st.caption(COMPATIBILITY_CAPTION)
        submit=st.button("执行子结构关联",type="primary",disabled=not bool(result["samples"]),key=prefix+"execute")
    if submit:
        try:
            if problem:raise ValueError(problem)
            if chemistry.get("posterior_missing"):raise ValueError("请选择联合化学后验文件，或使用丰度值与误差方式")
            job=start_association(path,chemistry)
            st.session_state["_substructure_job"]=job
            st.session_state["_substructure_run"]=str(path)
            if job["cached"]:
                st.session_state["_substructure_evaluation"]=job["evaluation_path"]
                st.success("读取已有判据缓存，未重新积分轨道。")
        except Exception as exc:error_message(exc)
    active=current_job()
    job=st.session_state.get("_substructure_job",{})
    request=active or (Path(job["request_path"]) if job.get("request_path") and st.session_state.get("_substructure_run")==str(path) else None)
    if request and request.exists():
        request_run=read_json(request/"request.json")["run_path"]
        if request_run!=str(path):st.caption("正在进行的参考任务属于运行："+Path(request_run).name)
        @st.fragment(run_every=2 if active else None)
        def association_progress():
            status=read_json(request/"status.json")
            st.progress(float(status.get("fraction",0)),text=status.get("message",""))
            if status["state"] in {"complete","complete_with_errors","failed"}:
                if status["state"]!="failed" and request_run==str(path):st.session_state["_substructure_evaluation"]=status["evaluation_path"]
                elif status["state"]=="failed":
                    st.error(status.get("message","参考计算失败"))
                    with st.expander("参考计算日志"):st.code(tail_text(request/"association.log"),language=None)
                if active:
                    current_job();st.rerun()
        association_progress()
    root=path/"substructure"/"evaluations"
    saved=sorted([p for p in root.iterdir() if (p/"status.json").exists() and read_json(p/"status.json")["state"] in {"complete","complete_with_errors"}],
                 key=lambda p:p.stat().st_mtime,reverse=True) if root.exists() else []
    if saved:
        selected=st.selectbox("已保存子结构分析",[str(p) for p in saved],format_func=lambda s:Path(s).name[:20],key=prefix+"saved")
        if st.button("加载子结构分析",key=prefix+"load"):st.session_state["_substructure_evaluation"]=selected
        current=st.session_state.get("_substructure_evaluation")
        if not current or path not in Path(current).parents:current=str(saved[0])
        try:render_evaluation(load_evaluation(current),prefix)
        except Exception as exc:error_message(exc)
