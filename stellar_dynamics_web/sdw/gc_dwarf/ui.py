"""Explicit candidate evaluation and on-demand observable plots / downloads."""
import pandas as pd
import streamlit as st
from ..common import dumps, normalize_asymmetric_errors
from .engine import FIELDS
from .service import (evaluate_result, restore_evaluation, observation_signature, summary_frame,
                      evaluation_zip, create_observation_result, load_observation_result, observation_zip)
from .catalogue import reference_links

LABELS=dict(distance="距离",pmra="PMRA*",pmdec="PMDec",rv="RV")
KINDS=dict(gc="GC",dwarf="普通矮星系",special="特殊矮星系")
QUALITY=dict(measured_profile="可靠实测剖面",empirical_radial_scaling="实测锚点＋共享曲线的经验径向换算",
    estimated_isotropic="借用另一速度分量的各向同性估计",low_confidence_model="低可信度：模型后备估计",
    low_confidence_small_N="低可信度：12 颗候选 RV 估计",measured_intrinsic="文献实测内禀弥散",
    estimated_luminosity="同亮度星系经验估计",missing="缺少可靠弥散")
STATUS=dict(ok="可比较",structure_mean_missing="结构未提供系统均值",incomplete_perspective="缺系统速度分量，无法完整投影",
    target_dimension_missing_or_no_valid_samples="目标缺该维度／无有效抽样",reference_width_invalid="结构参考宽度无效",
    system_error_missing="系统均值误差缺失")


def _show(evaluation, result, prefix, *, inside_expander=False):
    evaluation = normalize_asymmetric_errors(evaluation)
    ss=st.session_state;eid=evaluation["evaluation_id"]
    st.warning("相容度是高斯权重的 MC 均值或 Li24 区间命中比例，不是成员概率。所有通过空间初筛的候选都会显示；金属丰度不参与计算。")
    branches=evaluation["branches"]
    if len(branches)>1:
        selected=st.selectbox("GC／矮星系结果距离来源",range(len(branches)),format_func=lambda i:branches[i]["branch"],key=prefix+"branch_"+eid)
    else:selected=0
    branch=branches[selected];details=branch["details"]
    if (branch.get("final_rv") or {}).get("is_prior"):
        st.info("本分支 RV 来自 distribution prior，不是观测测量；RV 相容度受该族群先验约束。")
    st.caption(f"距离来源：{branch['branch']} · 联合观测 MC：{branch['n_samples']:,} 行 · 空间候选：{len(details)} / 237 · 无低相容度隐藏")
    if details:
        sort=st.selectbox("候选排序",["类别与空间距离",*LABELS.values()],key=prefix+"sort_"+eid)
        displayed=details if sort=="类别与空间距离" else sorted(details,key=lambda d:(d["dimensions"][next(k for k,v in LABELS.items() if v==sort)]["value"] is None,
            -(d["dimensions"][next(k for k,v in LABELS.items() if v==sort)]["value"] or 0)))
        rows=[]
        for d in displayed:
            row={"类型":KINDS[d["kind"]],"对象":d["name"],"R/Rh":d["spatial"]["r_over_rh"],"角距 [deg]":d["spatial"]["theta_deg"],
                 "空间模型":d["spatial"]["method"],"方法":"Li24 区间 MC" if d["kind"]=="special" else "高斯 MC",
                 "质量／缺失":"；".join(d["notes"])}
            for k,label in LABELS.items():
                value=d["dimensions"][k]["value"]
                row[label+" 相容度 [%]"]=f"{100*value:.5g}" if value is not None else "—"
            rows.append(row)
        columns=["类型","对象","R/Rh","角距 [deg]","空间模型",*[v+" 相容度 [%]" for v in LABELS.values()],"方法","质量／缺失"]
        st.dataframe(pd.DataFrame(rows)[columns],hide_index=True,use_container_width=True)
        st.caption("— 表示不可比较，详见逐维状态。特殊对象的距离列仅作参考，不参与 Li24 区间命中。")
        object_id=st.selectbox("展开候选对象",[d["object_id"] for d in displayed],
            format_func=lambda value:next(d["name"] for d in displayed if d["object_id"]==value),key=prefix+"object_"+eid)
        detail=next(d for d in displayed if d["object_id"]==object_id)
        with st.container(border=True):
            st.markdown("**"+detail["name"]+" · 观测、结构与方法明细**")
            obj=detail["structure"]
            st.write(dict(目标坐标=[branch["target"]["ra"],branch["target"]["dec"]],结构中心_deg=[obj["ra"],obj["dec"]],
                          Rh_arcmin=obj["rh_arcmin"],椭率=obj.get("ellipticity"),PA_deg=obj.get("pa_deg"),**detail["spatial"]))
            if detail["kind"]=="special":st.info(obj["references"]["sky"]["reference"]+"；距离参考不参与 Li24 区间命中。")
            dimrows=[]
            for key,dim in detail["dimensions"].items():
                obs=dim["target"];lohi=dim.get("interval")
                dimrows.append(dict(维度=LABELS[key],单位=dim["unit"],目标采用值=obs["observed_center"],目标测量误差=obs["measurement_sigma"],
                    目标先验尺度=obs.get("prior_sigma"),
                    MC_P16=obs["p16"],MC_P50=obs["p50"],MC_P84=obs["p84"],结构原始均值=dim["structure_center"],
                    结构误差_minus=dim["structure_error_minus"],结构误差_plus=dim["structure_error_plus"],投影预期值=dim.get("predicted_center"),
                    投影均值误差=dim.get("projected_system_error"),内禀弥散=dim.get("intrinsic_sigma"),有效宽度=dim.get("effective_width"),
                    区间=str(lohi) if lohi else None,相容度_pct=100*dim["value"] if dim["value"] is not None else None,
                    有效MC=dim["n_valid"],Z=dim.get("Z"),状态=STATUS.get(dim["status"],dim["status"]),方法=dim["method"],
                    弥散依据=QUALITY.get(dim.get("dispersion",{}).get("quality"),"区间" if lohi else "结构距离测量误差")))
            st.dataframe(pd.DataFrame(dimrows),hide_index=True,use_container_width=True)
            st.caption("目标误差仅通过 MC 传播。距离高斯宽度为结构距离误差，不是视线深度；非对称结构误差暂取上下误差均值。")
            for note in detail["notes"]:st.caption(note)
            label = "辅助诊断与文献参考"
            # Streamlit 1.41 prohibits nested expanders in the observations route.
            with st.popover(label) if inside_expander else st.expander(label, expanded=False):
                st.write("辅助联合诊断（只在共同有效 sample_id 上逐行相乘后求均值）", detail["joint"])
                st.markdown("**局部弥散、原始值与完整来源**")
                for component,disp in detail["dispersions"].items():
                    st.caption(component+"："+QUALITY.get(disp["quality"],disp["quality"])+"；"+disp.get("note",disp.get("estimate_method", "")))
                if detail["projection"]:
                    st.caption(detail["projection"]["error_assumption"])
                st.json(dict(dispersions=detail["dispersions"],projection=detail["projection"],structure=obj),expanded=False)
                st.markdown("**金属丰度文献参考（不评分）**")
                if obj["kind"]=="gc":st.caption("附带 GC166 工作簿未提供金属丰度数值，未补造。")
                else:st.json(obj["metallicity"],expanded=False)
                references=[]
                for ref in obj["references"].values():
                    if ref.get("reference"):
                        linked=reference_links(ref["reference"])
                        references.extend(linked or [ref])
                for disp in detail["dispersions"].values():
                    references += [r for anchor in disp.get("anchors",[]) for r in anchor.get("references",[])]
                    for ref in disp.get("reference_catalogue_rows",[]):
                        references += reference_links(ref["reference"])+reference_links(ref["luminosity_reference"])
                for key,ref in obj["metallicity"].items():
                    if "来源" in key:references += reference_links(ref)
                seen=set()
                for ref in references:
                    if (ref["reference"],ref["url"]) not in seen:
                        st.markdown(f"[{ref['reference']}]({ref['url']})");seen.add((ref["reference"],ref["url"]))
            plot_key=dict(eid=eid,branch=branch["branch"],object_id=object_id)
            if st.button("绘制此候选的观测量分布",key=prefix+"plot_"+eid):
                from .plots import comparison_figure
                ss[prefix+"plot"]=dict(signature=plot_key,figure=comparison_figure(result["samples"][branch["branch"]],detail))
            plot=ss.get(prefix+"plot")
            if plot and plot["signature"]==plot_key:
                figure=plot["figure"]
                st.plotly_chart(figure,use_container_width=True,key=prefix+"chart_"+eid,
                                config={"displaylogo":False,"toImageButtonOptions":{"format":"png"}})
                if st.button("准备候选图形 HTML",key=prefix+"prepare_plot_"+eid):
                    import uuid
                    data=figure.to_html(include_plotlyjs=True).encode("utf-8")
                    name="gc_dwarf/"+eid+"/figures/"+uuid.uuid4().hex+".html"
                    if result.get("persistent",True):
                        from ..paths import inside_app
                        path=inside_app(result["path"]/name);path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(data)
                    else:
                        plots=result.setdefault("plots",{})
                        for old in [n for n in plots if n.startswith("gc_dwarf/")]:plots.pop(old)
                        plots[name]=data
                    ss[prefix+"html"]=(eid,object_id,data)
                prepared=ss.get(prefix+"html")
                if prepared and prepared[:2]==(eid,object_id):st.download_button("下载候选图形 HTML",prepared[2],file_name="gc_dwarf_comparison.html",key=prefix+"html_download_"+eid)
    else:st.info("固定快照中没有对象通过本次空间初筛；未按运动学相容度移除任何对象。")
    with st.container(border=True):
        st.markdown("**GC／矮星系结果下载与复现**")
        st.caption("JSON 包含每维观测、误差、模型、文献、数据哈希及 MC 对应摘要；不复制每个对象的 MC。")
        st.download_button("下载关联汇总 CSV",summary_frame(evaluation).to_csv(index=False).encode("utf-8-sig"),file_name="gc_dwarf_summary.csv",key=prefix+"csv_"+eid)
        st.download_button("下载关联详情 JSON",dumps(evaluation).encode("utf-8"),file_name="gc_dwarf_details.json",key=prefix+"json_"+eid)
        if st.button("准备关联结果 ZIP",key=prefix+"prepare_zip_"+eid):ss[prefix+"zip"]=(eid,evaluation_zip(evaluation))
        if ss.get(prefix+"zip",(None,))[0]==eid:st.download_button("下载关联结果 ZIP",ss[prefix+"zip"][1],file_name="gc_dwarf_results.zip",key=prefix+"zip_download_"+eid)
    st.caption("后续扩展：M31／M33 与已发表成员星数据库交叉匹配尚未实施；预留独立接口。")


def results_panel(result, *, show_heading=True):
    if show_heading:st.subheader("球状星团（GC）与银河系矮星系候选关联")
    with st.container(border=True):
        st.caption("使用本次运行已保存的同一批观测 MC，不依赖引力势或轨道，不重新查询或抽样。")
        if st.button("使用已有 MC 计算 GC／矮星系候选关联",key="gc_existing_compute"):
            try:
                with st.spinner("空间初筛及逐维 MC 相容度…"):evaluate_result(result)
            except Exception as exc:st.error(str(exc))
        try:evaluation=restore_evaluation(result)
        except Exception as exc:evaluation=None;st.error(str(exc))
        if evaluation:
            from .catalogue import load_catalogue
            if evaluation["catalogue_version"]!=load_catalogue()["version"]:st.warning("当前显示旧数据快照的关联结果；可点击计算重新评估。")
            _show(evaluation,result,"_gc_existing_")


def observation_panel(config, *, persistent=False, blocked=None, expanded=False):
    """Independent route when no orbit MC exists, including absent target RV."""
    ss=st.session_state
    with st.expander("GC／矮星系：仅观测量分析（可无 RV）",expanded=expanded):
        st.caption("已有 MC 时可使用本区域上方的复用按钮；此入口生成观测 MC，不运行轨道。采用已选距离、已明确采用的 RV 和 MC 设置。无 RV 时仅比较其余维度。")
        if blocked:st.info("；".join(blocked))
        if config:
            st.write(dict(source_id=config["target"]["source_id"],距离=[b["key"] for b in config["branches"]],
                RV="无 RV，仅比较可用维度" if not config.get("final_rv") else config["final_rv"]["value"],MC=config["n_samples"],种子=config["seed"],保存到本地=persistent))
        if st.button("生成观测 MC 并计算 GC／矮星系关联",disabled=bool(blocked) or not config,key="gc_observation_compute"):
            try:
                with st.spinner("抽样所采用的观测量并计算候选关联…"):
                    ss["_gc_observation_result"]=create_observation_result(config,persistent=persistent)
            except Exception as exc:st.error(str(exc))
        from ..paths import APP
        root=APP/"gc_dwarf_runs"
        saved=sorted([p.name for p in root.glob("observations_*") if (p/"gc_dwarf/latest.json").is_file()],reverse=True) if root.exists() else []
        if saved:
            chosen=st.selectbox("重新加载已保存的观测关联",saved,key="gc_observation_saved")
            if st.button("加载观测关联",key="gc_observation_load"):
                try:ss["_gc_observation_result"]=load_observation_result(root/chosen)
                except Exception as exc:st.error(str(exc))
        result=ss.get("_gc_observation_result")
        if result:
            if not config or observation_signature(config)!=observation_signature(result["config"]):st.warning("此观测关联不对应当前目标／距离／RV／抽样设置；下方仍显示此前结果。")
            st.caption("已保存："+str(result["path"]) if result["persistent"] else "仅当前会话内存，未写入本地结果文件。")
            _show(result["gc_dwarf"],result,"_gc_observation_",inside_expander=True)
            from ..memory_exports import revision
            from ..ui_helpers import manifest
            export_revision=manifest(result["path"]) if result.get("persistent",True) else revision(result)
            if st.button("准备观测与关联完整 ZIP",key="gc_observation_prepare_all"):
                ss["_gc_observation_all_zip"]=(export_revision,observation_zip(result))
            prepared=ss.get("_gc_observation_all_zip")
            if prepared and prepared[0]==export_revision:st.download_button("下载观测与关联完整 ZIP",prepared[1],file_name=result["run_id"]+".zip",key="gc_observation_download_all")


def association_panel(result=None, config=None, *, persistent=False, blocked=None):
    """Always show the entry point; keep both existing calculation routes together."""
    st.divider()
    st.subheader("球状星团（GC）与银河系矮星系候选关联")
    ready=bool(result and result.get("samples"))
    if ready:
        results_panel(result,show_heading=False)
    else:
        st.info("完成 MC 或在“计算结果与 MC 绘图”加载已有结果后，可复用同一批样本分析 GC／矮星系。也可在下方进行仅观测量分析，允许缺少 RV。")
        st.button("使用已有 MC 计算 GC／矮星系候选关联",key="gc_existing_compute",disabled=True)
    observation_panel(config,persistent=persistent,blocked=blocked,expanded=not ready)
