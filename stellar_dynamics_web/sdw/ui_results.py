"""Results and plotting rerun independently from observation/model controls."""
from pathlib import Path
import streamlit as st
from .paths import RUNS
from .common import read_json
from .storage import import_run,normalize_summary,run_files
from .plots import candidates,histogram,scatter,preset_scatter,SCATTER_PRESETS,export_plot
from .solar import selected_vlsr
from .expressions import COMMAND_TABLE,field_plot_label
from .plot_limits import apply_axis_ranges,RANGE_INPUT_KEYS
from .ui_helpers import dataframe,cached_run,clear_view_cache,manifest,prepare_bundle,tail_text,error_message
from .substructure.ui import association_panel,clear_association_view
from .substructure.cache import safe_name
from .memory_exports import sample_csv_bytes
from .memory_ui import result_key,release_memory,prepare_html,downloads_panel
from .associations.ui import render_associations, clear_association_view as clear_literature_view
from .gc_dwarf.ui import association_panel as gc_association_panel


def reset_axis_range_controls():
    ss=st.session_state
    for key in RANGE_INPUT_KEYS:
        ss[key]=""
    if ss.get("last_plot"):
        apply_axis_ranges(ss.last_plot["fig"])
    ss.pop("exported_plot",None)
    ss.pop("_memory_plot_export",None)


def _axis_limit_inputs(axis, keys):
    with st.container(key=f"mc_{axis.lower()}_axis_limits"):
        limits = []
        for bound, key in zip(("最小值", "最大值"), keys):
            name = f"{axis} 轴{bound}"
            label, field = st.columns([1, 3], vertical_alignment="center")
            label.markdown(name)
            limits.append(field.text_input(name, value=None, placeholder="自动", key=key, label_visibility="collapsed"))
    return limits


def _sample_csv_download(result, view_key):
    ss = st.session_state
    samples = result["samples"]
    branch = next(iter(samples)) if len(samples) == 1 else st.selectbox("CSV 距离来源", list(samples), key="mc_csv_branch")
    signature = (view_key, ss.get("_viewed_run_cache", {}).get("revision"), branch)
    prepared = ss.get("_prepared_sample_csv")
    if prepared is None or prepared["signature"] != signature:
        sid = safe_name(result["config"]["target"]["source_id"])
        try:
            data = sample_csv_bytes(samples[branch])
        except (ValueError, TypeError) as exc:
            error_message(exc)
            return
        prepared = dict(signature=signature, filename=f"{sid}_samples_{safe_name(branch)}.csv", data=data)
        ss["_prepared_sample_csv"] = prepared
    st.download_button(
        "将MC结果保存为CSV", prepared["data"], file_name=prepared["filename"], mime="text/csv",
        help="每行一次 MC，使用原始字段名和单位。缺失值记为 NaN。",
    )


@st.fragment
def results_panel(current_fingerprint, *, target=None, gc_config=None, gc_persistent=False, gc_blocked=None):
    ss=st.session_state
    result=None
    st.subheader("计算结果与 MC 绘图")
    saved = []
    for config_file in RUNS.glob("*/config.json"):
        try:
            saved.append((config_file.stat().st_mtime_ns, config_file.parent.name))
        except FileNotFoundError:
            continue
    run_names = [name for _, name in sorted(saved, reverse=True)]
    v1,v2,v3=st.columns([3,1,2])
    chosen_run=v1.selectbox("重新加载本地运行",run_names,index=0 if run_names else None,placeholder="暂无已保存运行")
    if v2.button("加载结果",disabled=not run_names):
        clear_view_cache(ss)
        clear_association_view(ss)
        ss.view_run=str(RUNS/chosen_run)
        ss["_memory_view"]=False
    bundle=v3.file_uploader("或导入运行 ZIP",type=["zip"],key="run_bundle")
    if bundle and v3.button("导入并加载运行包"):
        try:
            clear_view_cache(ss)
            clear_association_view(ss)
            ss.view_run=str(import_run(bundle.getvalue()))
            ss["_memory_view"]=False
            st.rerun()
        except Exception as exc:
            error_message(exc)
    if ss.get("_memory_result") and not ss.get("_memory_view",False):
        if st.button("查看本次未保存结果"):
            clear_view_cache(ss);clear_association_view(ss);ss["_memory_view"]=True
    memory=ss.get("_memory_result") if ss.get("_memory_view",False) else None
    if memory is not None or (ss.view_run and Path(ss.view_run).exists()):
        try:
            result=memory if memory is not None else cached_run(ss,ss.view_run)
            persistent=result.get("persistent",True);view_key=result_key(result)
            st.caption("当前查看："+(result["path"].name if persistent else "本次未保存计算")+" · "+result["status"]["state"])
            if not persistent:st.info("本次结果仅在当前会话内存中，未写入本地运行目录；服务重启后不能从本地重新加载。")
            if result["config"].get("target",{}).get("data_mode")=="synthetic":
                st.warning("当前结果来自合成验证输入，不是恒星真实观测分析。")
            adopted_rv=result["config"].get("final_rv",{})
            if adopted_rv.get("is_prior"):
                st.info(f"当前结果采用 RV distribution prior：日心中心 {adopted_rv['value']:.6g} km/s，σ={adopted_rv['error']:g} km/s（族群先验宽度）。结果受此先验假设约束；未使用观测 RV。")
            if current_fingerprint!=result["config"].get("config_fingerprint"):
                st.warning("此读取结果不对应当前参数设置。以下汇总与图形来自读取结果。")
            else:
                st.success("结果对应当前配置。")
            if result["samples"]:
                selected=result["samples"]
                for b in selected:
                    if b in result["summaries"]:
                        with st.expander(b+" · 汇总",expanded=True):
                            st.dataframe(normalize_summary(result["summaries"][b]),use_container_width=True,hide_index=True)
                st.caption("中值 p50=P50。error_minus=P50−P16，error_plus=P84−P50，error=(P84−P16)/2。n_valid 是逐变量有效数，失败样本保留。")
                _sample_csv_download(result, view_key)
                fields=candidates(selected)
                if fields:
                    with st.container(key="mc_plot_type"):
                        kind=st.radio("绘图类型",["histogram","scatter"],horizontal=True,key="mc_plot_kind")
                    preset = st.selectbox("Scatter 预设", ["自定义",*SCATTER_PRESETS], key="scatter_preset") if kind=="scatter" else None
                    preset_axes = SCATTER_PRESETS.get(preset)
                    with st.expander("可用数学运算与单位说明"):
                        dataframe(COMMAND_TABLE)
                        st.caption("支持 sqrt(jz)、np.sqrt(jz)、numpy.sqrt(jz)、math.sqrt(jz) 等写法，别名见表；中英文括号均可。三角函数使用弧度。对数按原始字段单位的数值计算，log 为自然对数。变量仅限实际 MC 字段及其已列别名；不执行任意 Python。")
                        st.caption("开根号负数、非正数取对数、除零等结果标为无效并报告数量。")
                    with st.form("plot_form"):
                        bins=50
                        if preset_axes:
                            x,y=preset_axes
                            st.caption(f"X 轴为 `{x}`，Y 轴为 `{y}`。")
                        else:
                            if kind=="histogram":
                                p1,p3=st.columns([4,1]);p2=None
                            else:
                                p1,p2=st.columns(2);p3=None
                            xfield=p1.selectbox("X 可搜索字段",fields,index=fields.index("E") if "E" in fields else 0,format_func=field_plot_label,key="plot_x_field")
                            xtext=p1.text_input("或输入 X 变量名 / 表达式",placeholder="jphi/(jr+jz+abs(jphi))",key="plot_x_expression")
                            x=xtext.strip() or xfield
                            y=None
                            if p2 is not None:
                                yfield=p2.selectbox("Y 可搜索字段",fields,index=fields.index("jphi") if "jphi" in fields else 0,format_func=field_plot_label,key="plot_y_field")
                                ytext=p2.text_input("或输入 Y 变量名 / 表达式",placeholder="(jz-jr)/(jr+jz+abs(jphi))",key="plot_y_expression")
                                y=ytext.strip() or yfield
                            if p3 is not None:
                                bins=p3.slider("bins",5,200,50)
                        draw=st.form_submit_button("使用保存的样本生成图形" if persistent else "使用当前样本生成图形")
                    if draw:
                        try:
                            if preset_axes:
                                fig=preset_scatter(selected,preset,vlsr=selected_vlsr(result["config"]))
                            else:
                                fig=histogram(selected,x,bins) if kind=="histogram" else scatter(selected,x,y)
                            ss.last_plot=dict(fig=fig,kind=kind,x=x,y=y,bins=bins,branches=list(selected),path=view_key)
                            for key in RANGE_INPUT_KEYS:
                                ss[key]=""
                            ss.pop("exported_plot",None)
                            ss.pop("_memory_plot_export",None)
                        except Exception as exc:
                            ss.last_plot=None
                            error_message(exc)
                    plot=ss.get("last_plot")
                    if plot and plot["path"]==view_key:
                        chart_slot=st.container()
                        plot_meta=plot["fig"].layout.meta or {}
                        preset_name=plot_meta.get("scatter_preset")
                        square=preset_name=="Action Diamond"
                        st.caption("当前已生成图："+(preset_name or plot["kind"])+"；距离来源："+", ".join(plot["branches"]))
                        if preset_name=="Toomre Diagram":
                            center=plot_meta["toomre_vlsr_kms"]
                            if center is None:
                                st.info(r"该运行的 $V_{\mathrm{LSR}}$ 缺失，半圆边界不可用。")
                            else:
                                st.caption(r"半圆中心采用本次运行的 $V_{\mathrm{LSR}}=$"+f" {center:g} km/s。")
                        for axis in ("x","y"):
                            spec=plot_meta.get(axis)
                            if spec:
                                description=f"{axis.upper()}：{spec['expression']} [{spec['display_unit']}]"
                                if spec["notes"]:
                                    description+="；"+" ".join(spec["notes"])
                                st.caption(description)
                        counts=plot_meta.get("branches",{})
                        if any(c["excluded"] for c in counts.values()):
                            st.warning("部分样本因缺失值、定义域或除零无效，未纳入此图；原始样本仍完整保留。")
                            dataframe([dict(距离分支=k,总样本=c["n_total"],X有效=c["x_valid"],Y有效=c["y_valid"],绘图样本=c["plotted"],未绘制=c["excluded"]) for k,c in counts.items()])
                        with st.expander("手动调整坐标范围",expanded=True):
                            if square:
                                st.caption("两端留空的轴采用预设范围 −1 到 1。只填一端时，另一端自动确定。")
                            else:
                                st.caption("按图中坐标单位输入，支持科学计数法；留空的边界自动确定。Histogram 的 Y 轴是样本数。")
                            with st.form("mc_axis_ranges"):
                                xlimits,ylimits=st.columns(2)
                                with xlimits:
                                    xmin, xmax = _axis_limit_inputs("X", RANGE_INPUT_KEYS[:2])
                                with ylimits:
                                    ymin, ymax = _axis_limit_inputs("Y", RANGE_INPUT_KEYS[2:])
                                a1,a2=st.columns(2)
                                apply_limits=a1.form_submit_button("应用坐标范围")
                                a2.form_submit_button("恢复预设范围" if square else "恢复自动范围",on_click=reset_axis_range_controls)
                            if apply_limits:
                                try:
                                    apply_axis_ranges(plot["fig"],xmin,xmax,ymin,ymax)
                                    ss.pop("exported_plot",None)
                                    ss.pop("_memory_plot_export",None)
                                except ValueError as exc:
                                    st.error(str(exc))
                        with chart_slot:
                            image_options={"format":"png"}
                            if square:
                                image_options.update(width=plot["fig"].layout.width,height=plot["fig"].layout.height)
                            st.plotly_chart(plot["fig"],use_container_width=not square,key="saved_mc_plot",
                                            config={"displaylogo":False,"toImageButtonOptions":image_options})
                        if persistent and st.button("保存并准备下载 HTML / PNG"):
                            src={k:result["samples"][k] for k in plot["branches"]}
                            h,p=export_plot(result["path"],src,plot["kind"],plot["x"],plot["y"] if plot["kind"]=="scatter" else None,plot["bins"],plot["fig"])
                            ss.exported_plot=[str(h),str(p)]
                        if persistent and ss.get("exported_plot"):
                            for file in map(Path,ss.exported_plot):
                                if result["path"] in file.parents:
                                    st.download_button("下载 "+file.name,file.read_bytes(),file_name=file.name)
                        if not persistent:
                            st.caption("PNG 可通过图右上角相机下载；交互 HTML 在内存中准备。")
                            if st.button("准备图形 HTML（仅内存）"):
                                name,data=prepare_html(result,plot["fig"])
                                ss["_memory_plot_export"]=(view_key,name,data)
                            exported=ss.get("_memory_plot_export")
                            if exported and exported[0]==view_key:st.download_button("下载图形 HTML",exported[2],file_name=exported[1].split("/")[-1])
            with st.expander("运行配置、方法、失败统计与日志"):
                if persistent:
                    names=[name for name in ("config.json","metadata.json","status.json","run.log") if (result["path"]/name).exists()]
                    detail=st.selectbox("查看内容",names,key="run_detail_"+result["path"].name)
                    if st.button("查看所选内容",key="load_run_detail_"+result["path"].name):
                        file=result["path"]/detail
                        if detail.endswith(".json"):st.json(read_json(file),expanded=False)
                        else:st.code(tail_text(file),language=None)
                else:
                    detail=st.selectbox("查看内容",["config","metadata","status"],key="memory_run_detail")
                    if st.button("查看所选内容",key="inspect_memory_run_detail"):st.json(result[detail],expanded=False)
        except Exception as exc:
            error_message(exc)
    st.header("来源筛选")
    try:
        association_panel(result)
    except Exception as exc:
        error_message(exc)
    try:
        dtg_tab = render_associations(target=target, result=result, current_fingerprint=current_fingerprint)
        if result is not None:
            with dtg_tab if dtg_tab is not None else st.container():
                if persistent:
                    with st.expander("单项文件下载"):
                        files = run_files(result["path"])
                        filename = st.selectbox("选择运行文件", [str(p.relative_to(result["path"])) for p in files],
                                                key="run_file_" + result["path"].name)
                        if filename:
                            file = result["path"] / filename
                            signature = (str(file), file.stat().st_size, file.stat().st_mtime_ns)
                            if st.button("准备选定文件下载"):
                                ss["_prepared_single_file"] = signature
                            if ss.get("_prepared_single_file") == signature:
                                with file.open("rb") as stream:
                                    st.download_button("下载选定文件", stream, file_name=file.name)
                else:
                    downloads_panel(result)
            if persistent and result["status"]["state"] in {"complete","complete_with_errors","failed"}:
                if st.button("准备整次运行 ZIP",type="primary"):
                    with st.spinner("生成运行下载包…"):
                        ss["_prepared_zip"]=prepare_bundle(result["path"])
                prepared=ss.get("_prepared_zip")
                if prepared and prepared["run"]==str(result["path"]):
                    if prepared["revision"]==manifest(result["path"]) and Path(prepared["path"]).is_file():
                        with Path(prepared["path"]).open("rb") as stream:
                            st.download_button("下载整次运行 ZIP",stream,file_name=result["path"].name+".zip",type="primary")
                    else:
                        st.caption("运行文件有更新，请重新准备下载包。")
            if st.button("释放当前结果视图"):
                ss.view_run=None
                clear_view_cache(ss)
                clear_association_view(ss)
                clear_literature_view(ss)
                release_memory(ss)
                st.rerun()
    except Exception as exc:
        error_message(exc)
    gc_association_panel(result,gc_config,persistent=gc_persistent,blocked=gc_blocked)
