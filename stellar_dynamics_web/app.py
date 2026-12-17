from sdw.paths import APP
from sdw.common import number, source_id, fingerprint, read_json, verify_originals
from sdw.catalogs import search_gaia, dr3_links, preview, TapClient, GAIA_MATCH_MISSING_PM
from sdw.coordinate_input import parse_coordinates
from sdw.distances import gaia_distance, external_distances
from sdw.ui_distance import custom_distance_controls
from sdw.rv import (
    RV_ADOPTION_ASSUMPTIONS, RV_QUALITY_RULES, SURVEYS, TIME_FORMATS, TIME_SCALES,
    adopt_rv, custom_rv, deduplicate, eligible_records, gaia_main, query_surveys,
    selection_candidates, time_example,
)
from sdw.rv_prior import adopt_prior
from sdw.ui_rv_prior import controls as rv_prior_controls
from sdw.potentials import MODELS, model_spec
from sdw.solar import R0_OPTIONS, Z0_OPTIONS, MOTION_OPTIONS, VLSR_OPTIONS, solar_spec
from sdw.storage import start_job, current_job, validate_config
from sdw.ui_helpers import dataframe,requested_json,cached_rv_figure,prepared_rv_records,randomize_mc_seed,error_message
from sdw.ui_model import model_summary
from sdw.ui_results import results_panel
from sdw.memory_jobs import start_mc as start_memory_mc,active_job as active_memory_job
from sdw.memory_ui import release_memory
from sdw.ui_helpers import clear_view_cache
from sdw.substructure.ui import clear_association_view
from sdw.associations.ui import clear_association_view as clear_literature_view
from pathlib import Path
from copy import deepcopy
import pandas as pd
import streamlit as st

st.set_page_config(page_title="恒星运动学与动力学工作台",page_icon="✦",layout="wide")
st.markdown("""<style>
.block-container{max-width:1600px;padding-top:4rem;padding-bottom:3rem}
.stApp{background:#f5f7fb} [data-testid="stHeader"]{background:#f5f7fb}
h1{font-size:2rem!important;letter-spacing:-.025em;color:#12213a}
h2{font-size:1.35rem!important;color:#12213a} h3{font-size:1.12rem!important}
[data-testid="stMetric"]{background:white;border:1px solid #e1e7f1;border-radius:12px;padding:14px}
div[data-testid="stVerticalBlockBorderWrapper"]>div{border-radius:12px}
.lead{color:#53647a;font-size:1rem;margin-top:-.6rem;margin-bottom:1.2rem}
.tag{display:inline-block;background:#e8edff;color:#324ec3;padding:4px 11px;border-radius:6px;font-size:.88rem;margin-right:8px}
.smallnote{color:#64748b;font-size:.88rem} .stButton>button[kind="primary"]{background:#3456d1;border:0}
/* 无边框红色备注字体 */
.stApp .borderless-red-note{color:#B4232D;font-size:0.875rem;line-height:1.35}
.st-key-model_conditions{gap:.25rem}
.st-key-model_conditions:has(.stExpander details[open]) .st-key-model_summary{display:none}
.model-summary-card{display:flex;flex-wrap:wrap;gap:.55rem 1.2rem;padding:.55rem .8rem;
    background:white;border:1px solid #dfe5ed;border-radius:.65rem}
.model-summary-fields{display:flex;flex-wrap:wrap;gap:.45rem 1.2rem;min-width:0;margin:0}
.model-summary-fields>div{min-width:0}
.model-summary-fields dt{color:#53647a;font-size:.84rem;line-height:1.2}
.model-summary-fields dd{color:#12213a;font-size:1rem;font-weight:600;line-height:1.35;margin:.12rem 0 0;
    overflow-wrap:anywhere;font-variant-numeric:tabular-nums}
.model-summary-fields sub{line-height:0}
.model-summary-unit{color:#53647a;font-size:.84rem;font-weight:400}
.st-key-mc_plot_type [data-testid="stWidgetLabel"] p{font-size:1.0625rem;font-weight:600}
@media(max-width:800px){[data-testid="stHorizontalBlock"]{flex-wrap:wrap!important}
[data-testid="stColumn"]{min-width:100%!important;width:100%!important;flex:1 1 100%!important}}
:is(.st-key-mc_x_axis_limits,.st-key-mc_y_axis_limits) [data-testid="stHorizontalBlock"]{flex-wrap:nowrap!important}
:is(.st-key-mc_x_axis_limits,.st-key-mc_y_axis_limits) [data-testid="stColumn"]{min-width:0!important;width:auto!important;flex:1 1 0!important}
:is(.st-key-mc_x_axis_limits,.st-key-mc_y_axis_limits) [data-testid="stColumn"]:first-child{flex:0 0 6.25rem!important}
:is(.st-key-mc_x_axis_limits,.st-key-mc_y_axis_limits) [data-testid="stMarkdown"] p{font-size:.875rem}
</style>""",unsafe_allow_html=True)
ss=st.session_state
for key,val in {"target":None,"candidate_result":None,"distances":[],"rv_queries":{},"final_rv":None,
                "active_run":None,"view_run":None,"links":None,"confirmed_link":None,
                "final_distance":None,"final_distance_signature":None}.items():
    if key not in ss:
        ss[key]=val
if "mc_seed" not in ss:
    randomize_mc_seed()


def set_target(target):
    source_id(target["source_id"])
    clear_literature_view(ss)
    ss.target=target
    ss.distances=[]
    ss.rv_queries={}
    ss.final_rv=None
    ss.links=None
    ss.confirmed_link=None
    ss.selected_link=None
    ss.link_query_error=None
    ss.link_request_signature=None
    ss.catalog_distance_signature=None
    ss.final_distance=None
    ss.final_distance_signature=None
    ss.target_revision=fingerprint(target)


def set_dr3_distance_link(row, rule):
    linked_id=source_id(row["dr3_source_id"]) if row else None
    if ss.confirmed_link is not None and ss.confirmed_link!=linked_id:
        ss.rv_queries={}
        ss.final_rv=None
    ss.confirmed_link=linked_id
    ss.selected_link={**row,"adoption_rule":rule} if row else None


def fetch_external_distance_records(target,refresh=False):
    with st.spinner("查询 Bailer-Jones 2021 与 StarHorse2021…"):
        try:
            ss.distances=external_distances(ss.confirmed_link,"both",refresh,position_target=target)
        except Exception as exc:
            ss.distances=[dict(key="bj2021_geo",label="Bailer-Jones 2021 geometric",status="request_failed",reason=str(exc)),
                          dict(key="bj2021_photogeo",label="Bailer-Jones 2021 photogeometric",status="request_failed",reason=str(exc)),
                          dict(key="starhorse",label="StarHorse2021",status="request_failed",reason=str(exc))]
    ss.distance_query_type="both"
    ss.final_distance_signature=None


def ensure_catalog_distances(target,retry=False):
    """Fetch both BJ estimates once per confirmed target; reruns reuse records."""
    signature=fingerprint(dict(target=ss.target_revision,catalogues="bj_both_starhorse_v1"))
    if ss.get("catalog_distance_signature")==signature and not retry:
        return
    ss.final_distance_signature=None
    if target["release"]=="DR3":
        set_dr3_distance_link(dict(dr3_source_id=target["source_id"]),"当前 DR3 source_id 精确关联")
    elif ss.get("link_request_signature")!=ss.target_revision or (retry and not ss.confirmed_link):
        try:
            with st.spinner("自动匹配官方 DR4 → DR3 source ID…"):
                ss.links=dr3_links(target,TapClient(refresh=retry))
            ss.link_query_error=None
            if len(ss.links["rows"])==1:
                set_dr3_distance_link(ss.links["rows"][0],"官方关联仅一条，自动采用")
            else:
                set_dr3_distance_link(None,None)
        except Exception as exc:
            ss.links=None
            set_dr3_distance_link(None,None)
            ss.link_query_error=f"{getattr(exc,'status','request_failed')} · {exc}"
        ss.link_request_signature=ss.target_revision
    if ss.confirmed_link:
        fetch_external_distance_records(target,refresh=retry)
    else:
        state="request_failed" if ss.get("link_query_error") else ("ambiguous" if ss.links and ss.links["rows"] else "no_match")
        reason=ss.get("link_query_error") or ("有多个 DR3 对应源，须确认关联" if state=="ambiguous" else "没有官方 DR3 对应源")
        ss.distances=[dict(key="bj2021_geo",label="Bailer-Jones 2021 geometric",status=state,reason=reason),
                      dict(key="bj2021_photogeo",label="Bailer-Jones 2021 photogeometric",status=state,reason=reason),
                      dict(key="starhorse",label="StarHorse2021",status=state,reason=reason)]
        ss.distance_query_type="both"
    ss.catalog_distance_signature=signature


st.markdown('<span class="tag">LOCAL · SINGLE STAR</span><span class="tag">AGAMA · SHARED MC</span>',unsafe_allow_html=True)
st.title("恒星运动学与动力学工作台")
st.markdown('<p class="lead">计算给定坐标或Gaia source id恒星的动力学参数，部分初始设置支持自定义</p>',unsafe_allow_html=True)

with st.container(border=True):
    a,b,c=st.columns([1.2,1.1,3.8])
    if ss.get("query_release")=="EDR3":
        ss.query_release="DR4"
    release=a.selectbox("Gaia 发布版本",["DR4","DR3"],key="query_release")
    mode=b.selectbox("目标输入类型",["Gaia source ID","坐标"],index=1,key="query_mode")
    native_epoch=2017.5 if release=="DR4" else 2016.
    if mode=="Gaia source ID":
        sid=c.text_input("Gaia source ID（精确字符串）",placeholder="例如 5853498713190525696",key="query_sid")
        query_args={"sid":sid}
    else:
        c1,c2,c3,c4=c.columns([1.5,1.5,1,1])
        ra_text=c1.text_input("RA（度 / 时分秒）",value="180.000000000",key="query_ra",placeholder="180.0 或 12:19:35.934",
                              help="单个数值按度；分段输入按时、分、秒。支持 12:19:35.934 或 12 19 35.934，也可省略秒。")
        dec_text=c2.text_input("Dec（度 / 度分秒）",value="30.000000000",key="query_dec",placeholder="30.0 或 -12:19:35.934",
                               help="单个数值按度；分段输入按度、角分、角秒。支持 -12:19:35.934 或 -12 19 35.934，正负号写在最前面。")
        coordinate_error=None
        try:
            ra,dec=parse_coordinates(ra_text,dec_text)
        except ValueError as exc:
            ra=dec=None
            coordinate_error=str(exc)
        radius=c3.number_input("半径 [arcsec]",min_value=.1,max_value=120.,value=2.,step=.5)
        epoch=c4.number_input("坐标历元 [Jyear]",min_value=1900.,max_value=2100.,value=native_epoch,step=.5,key="query_epoch_"+release)
        query_args=dict(ra=ra,dec=dec,radius=radius,epoch=epoch)
    query_signature=fingerprint({"release":release,"mode":mode,**query_args})
    st.caption("ICRS；DR3参考历元J2016，DR4参考历元J2017.5，不同历元间坐标转换仅考虑自行影响")
    q1,q2=st.columns([1.3,5])
    refresh=q2.checkbox("本次强制重新请求服务（否则可用 24 小时查询缓存）",value=False)
    if q1.button("查询并预览",type="primary",use_container_width=True):
        try:
            if mode=="坐标" and coordinate_error:
                raise ValueError(coordinate_error)
            with st.spinner("核对 Gaia 表结构并查询…"):
                result=search_gaia(release,client=TapClient(refresh=refresh),**query_args)
            ss.candidate_result=result
            ss.last_query_signature=query_signature
            if not result["rows"]:
                ss.target=None
                st.info("查询成功，但没有匹配。")
            else:
                st.success(f"取得 {len(result['rows'])} 个候选，请在下方确认目标。")
        except Exception as exc:
            ss.candidate_result=None
            ss.last_query_signature=None
            error_message(exc)
    if ss.candidate_result and ss.candidate_result["rows"] and ss.get("last_query_signature")==query_signature:
        rows=ss.candidate_result["rows"]
        dataframe([{f"Gaia {r['release']} source id:":r["source_id"],"release":r["release"],"ra":r["ra"],"dec":r["dec"],
                    "separation_arcsec":r["match_separation_arcsec"],"G":r.get("phot_g_mean_mag")} for r in rows])
        if any(r.get("match_method") == GAIA_MATCH_MISSING_PM and number(r.get("ref_epoch")) is not None
               for r in rows):
            st.markdown(
                '<p class="borderless-red-note">'
                '历元不同，但候选源缺少至少一个自行分量。使用输入坐标计算角距离。</p>',
                unsafe_allow_html=True,
            )
        chosen=st.selectbox("选择候选目标",range(len(rows)),format_func=lambda i:f"Gaia {rows[i]['release']} source id: {rows[i]['source_id']} · G={rows[i].get('phot_g_mean_mag','—')} · Δ={rows[i]['match_separation_arcsec']} arcsec")
        if st.button("确认选中的目标"):
            set_target(rows[chosen])
            ss.target_query_signature=query_signature

left,right=st.columns([1,1.5],gap="large")
target=ss.target
pending_target=bool(target and query_signature!=ss.get("target_query_signature"))
with left:
    st.subheader("观测数据与目标身份")
    if target:
        with st.container(border=True):
            st.markdown(f"**Gaia {target['release']} source id:**")
            st.code(target["source_id"],language=None)
            st.caption(f"Gaia {target['release']} · ICRS · J{float(target['ref_epoch']):g}")
            st.write("角距离 [arcsec]：",target.get("match_separation_arcsec","未提供"))
            if target.get("data_mode")=="synthetic":
                st.warning("合成验证输入：不能作为真实恒星的查询或观测结果。")
            if pending_target:
                st.warning("查询框已改变；当前目标尚未重新查询确认，不能运行。")
            dataframe(preview(target),height=470)
        with st.expander("原始查询、相关系数与来源"):
            requested_json(target,"inspect_target_"+ss.target_revision)
        with st.expander("补充或修订必要的观测值与误差"):
            st.caption("原始查询保留在 raw；修订值及说明写入配置。缺失误差不会自动设为零。")
            with st.form("amend_target"):
                values={}
                for key in ["ra","dec","parallax","pmra","pmdec"]:
                    l,r=st.columns(2)
                    values[key]=l.text_input(key,value=str(target.get(key) or ""),key="amend_"+key+ss.target_revision)
                    values[key+"_error"]=r.text_input(key+"_error",value=str(target.get(key+"_error") or ""),key="amend_"+key+"_error"+ss.target_revision)
                note=st.text_input("修订依据 / 来源")
                apply=st.form_submit_button("应用观测修订")
            if apply:
                try:
                    if not note.strip():
                        raise ValueError("请记录修订依据")
                    amended=dict(target)
                    amended.setdefault("raw",dict(target))
                    amended.update({k:number(v) for k,v in values.items()})
                    amended["user_amendment"]={"values":values,"note":note}
                    set_target(amended)
                    st.rerun()
                except Exception as exc:
                    error_message(exc)
    else:
        st.info("先查询并确认一个目标。")

with right.container(border=True):
    st.header("距离")
    if ss.get("distance_mode") not in {None,"星表距离","用户自定义"}:
        ss.distance_mode="星表距离"
    distance_mode=st.selectbox("距离来源",["星表距离","用户自定义"],key="distance_mode")
    available=[]
    branches=[]
    distance_adoption=None
    if distance_mode=="用户自定义":
        distance=custom_distance_controls()
        if distance:
            available=[distance]
            branches=[distance]
            distance_adoption=dict(method="custom",source_key="custom",p50_kpc=distance["p50"],error_minus_kpc=distance["error_minus"],error_plus_kpc=distance["error_plus"],
                sampling=distance["sampling"],sampling_model=distance.get("sampling_model","legacy_quantiles"),
                input_definition=distance.get("input_definition",dict(kind="distance_quantiles",p16=distance["p16"],p50=distance["p50"],p84=distance["p84"])))
    else:
        retry=st.button("重新查询星表距离",disabled=target is None or pending_target,
                        help="确认目标后优先使用 24 小时内的目录缓存。点击此按钮会重新请求 Bailer-Jones 和 StarHorse。")
        if target is None:
            st.info("先在顶部查询并确认 Gaia 目标，随后自动获取四种星表距离。")
        elif pending_target:
            st.warning("目标输入已更改，请先重新查询并确认目标。")
        else:
            ensure_catalog_distances(target,retry)
        if target:
            try:
                preview_seed=int(ss.mc_seed)
                preview_signature=fingerprint(dict(target=target,seed=preview_seed,method="inverse_mc_1000_v1"))
                if ss.get("gaia_preview_signature")!=preview_signature:
                    ss.gaia_preview=gaia_distance(target,preview_seed=preview_seed)
                    ss.gaia_preview_signature=preview_signature
                gd=ss.gaia_preview
            except Exception as exc:
                gd=dict(key="gaia_zpc",label="Gaia ZPC",status="invalid_data",reason=str(exc))
            available=[gd]
            zp=gd.get("zero_point",{})
            if zp.get("status")=="ok":
                z1,z2,z3=st.columns(3)
                z1.metric("原始视差 [mas]",f"{zp['raw_parallax_mas']:.8g}")
                z2.metric("零点校正值 Z [mas]",f"{zp['zero_point_mas']:+.8g}")
                z3.metric("校正后视差 [mas]",f"{zp['corrected_parallax_mas']:.8g}")
                st.caption(f"零点校正值 Z 来自 {zp['method']}；校正后视差 = 原始视差 − Z。")
                st.caption(f"视差测量误差：{zp['parallax_error_mas']:.8g} mas；未考虑零点校正本身的系统误差。")
            else:
                st.error("Gaia 零点校正不可用："+zp.get("reason",gd.get("reason","缺少校正信息")))
            for message in gd.get("warnings",[]):
                st.warning(message)
            if gd["status"]!="ok" and zp.get("status")=="ok":
                st.warning(gd["reason"])
            if target["release"]=="DR4" and not pending_target:
                if ss.get("link_query_error"):
                    st.error("DR4 → DR3 关联查询失败："+ss.link_query_error+"。仍可采用可用的 Gaia 距离，或切换用户自定义。")
                elif ss.links is not None:
                    links=ss.links["rows"]
                    if len(links)>1:
                        if ss.confirmed_link is None:
                            st.warning("官方匹配返回多条 DR3 记录，请确认对应源；Gaia 距离仍可使用。")
                        with st.expander("Gaia DR4 → DR3 多候选关联",expanded=ss.confirmed_link is None):
                            dataframe(links)
                            idx=st.selectbox("待确认的 DR3 对应目标",range(len(links)),index=None,
                                             placeholder="选择与当前恒星对应的 DR3 目标",
                                             key="distance_dr3_candidate_"+ss.target_revision,
                                             format_func=lambda i:f"Gaia DR3 source id: {links[i]['dr3_source_id']}")
                            if st.button("确认关联并查询距离目录",disabled=idx is None):
                                set_dr3_distance_link(links[idx],"多个官方候选，由用户明确选择")
                                fetch_external_distance_records(target)
                    elif not links:
                        st.warning("没有官方 DR3 对应源，无法取得这两个外部距离；Gaia 距离仍可使用。")
                    else:
                        with st.expander("Gaia DR4 → DR3 匹配详情"):
                            st.write("唯一官方关联已自动采用 Gaia DR3 source id: "+ss.confirmed_link)
                            dataframe(links)
            if ss.distances and ss.get("distance_query_type")=="both":
                available+=ss.distances
            else:
                available += [dict(key="bj2021_geo",label="Bailer-Jones 2021 geometric",status="not_queried"),
                              dict(key="bj2021_photogeo",label="Bailer-Jones 2021 photogeometric",status="not_queried"),
                              dict(key="starhorse",label="StarHorse2021",status="not_queried")]
            dataframe([dict(来源=d["label"],状态=d["status"],距离_kpc=d.get("p50"),下侧误差=d.get("error_minus"),
                            上侧误差=d.get("error_plus"),版本=d.get("release"),说明=d.get("reason")) for d in available])
            with st.expander("距离详情、零点、质量和原始目录分位数"):
                requested_json(available,"inspect_distances_"+ss.target_revision)
            choices={d["key"]:d for d in available if d["status"]=="ok"}
            chosen_source=st.selectbox("采用的距离来源",list(choices),index=0 if choices else None,
                                       placeholder="暂无可用距离",key="distance_adopt_source",
                                       format_func=lambda key,rows=choices: rows[key]["label"],
                                       disabled=not choices or pending_target)
            chosen_distance=choices.get(chosen_source)
            distance_signature=fingerprint(dict(mode=distance_mode,target=ss.target_revision,distance=chosen_distance)) if chosen_distance else None
            if st.button("明确采用当前距离",type="primary",disabled=chosen_distance is None or pending_target):
                ss.final_distance=deepcopy(chosen_distance)
                ss.final_distance_signature=distance_signature
            distance_current=bool(chosen_distance and ss.final_distance and ss.final_distance_signature==distance_signature and not pending_target)
            if distance_current:
                branches=[deepcopy(ss.final_distance)]
                distance_adoption=dict(method="catalogue",source_key=ss.final_distance["key"],
                                       selection_signature=distance_signature,source_label=ss.final_distance["label"])
            if ss.final_distance:
                final=ss.final_distance
                st.metric("最终采用距离 [kpc]",f"{final['p50']:.8g}",
                          f"−{final['error_minus']:.6g} / +{final['error_plus']:.6g} kpc",delta_color="off")
                st.write("采用来源："+final["label"])
                if not distance_current:
                    st.warning("距离选择或记录已改变，请重新明确采用；旧距离不对应当前选择。")

model_panel=right.container(key="model_conditions")
with model_panel.expander("引力势与太阳参数",expanded=False):
    pot_name=st.selectbox("引力势",list(MODELS)+["自定义"])
    custom_text=None
    if pot_name=="自定义":
        custom_text=st.text_area("Agama INI 配置 [kpc, km/s, Msun]",value=(APP/"examples/custom_potential.ini").read_text(),height=220)
        pfile=st.file_uploader("或上传势配置",type=["ini"],key="potential_upload")
        if pfile:
            custom_text=pfile.getvalue().decode()
    potential=None
    try:
        potential=model_spec(pot_name,custom_text)
        with st.popover("查看势参数、单位、归一化与来源"):
            st.write("单位：kpc, km/s, Msun；静态轴对称；太阳参数不改变势的归一化。")
            st.write(potential["reference"])
            st.code(potential["ini_text"],language="ini")
            st.caption("SHA256: "+potential["sha256"])
    except Exception as exc:
        error_message(exc)
    st.subheader("太阳位置与速度")
    p1,p2=st.columns(2)
    r0_key=p1.selectbox("R0 [kpc]",list(R0_OPTIONS),index=list(R0_OPTIONS).index("mcmillan_mean"),
                      format_func=lambda key:R0_OPTIONS[key]["label"],key="solar_r0")
    z0_key=p2.selectbox("z0 [kpc]",list(Z0_OPTIONS),format_func=lambda key:Z0_OPTIONS[key]["label"],key="solar_z0")
    r0_custom=p1.number_input("自定义 R0 [kpc]",min_value=.01,value=8.21,step=.01,format="%.6f",key="solar_r0_custom") if r0_key=="custom" else None
    z0_custom=p2.number_input("自定义 z0 [kpc]",value=.0208,step=.001,format="%.6f",key="solar_z0_custom") if z0_key=="custom" else None
    motion_key=st.selectbox("太阳 UVW 速度 [km/s]",list(MOTION_OPTIONS),
                            format_func=lambda key:MOTION_OPTIONS[key]["label"],key="solar_motion")
    motion=MOTION_OPTIONS[motion_key]
    uvw_custom=None
    if motion_key.startswith("custom_"):
        c1,c2,c3=st.columns(3)
        suffix="本动" if motion["mode"]=="peculiar" else "总速度"
        uvw_custom=[c1.number_input("自定义 U "+suffix+" [km/s]",value=11.1,key="solar_u_custom"),
                    c2.number_input("自定义 V "+suffix+" [km/s]",value=12.24 if motion["mode"]=="peculiar" else 245.34,key="solar_v_custom_"+motion["mode"]),
                    c3.number_input("自定义 W "+suffix+" [km/s]",value=7.25,key="solar_w_custom")]
    is_total=motion["mode"]=="total"
    vlsr_key=st.selectbox("VLSR [km/s]",list(VLSR_OPTIONS),index=list(VLSR_OPTIONS).index("mcmillan_mean"),
                          format_func=lambda key:VLSR_OPTIONS[key]["label"],
                          disabled=is_total,key="solar_vlsr")
    vlsr_custom=st.number_input("自定义 VLSR [km/s]",min_value=.001,value=233.1,step=1.,key="solar_vlsr_custom") if vlsr_key=="custom" and not is_total else None
    if is_total:
        st.info(motion.get("note","当前输入为银心总速度，不再加 VLSR。"))
    solar=None
    try:
        solar=solar_spec(r0_key,z0_key,motion_key,vlsr_key,r0_custom=r0_custom,z0_custom=z0_custom,
                         uvw_custom=uvw_custom,vlsr_custom=vlsr_custom)
        st.markdown("**最终采用的太阳坐标**")
        xyz=", ".join(f"{v:.8g}" for v in solar["position_xyz_kpc"])
        uvw=", ".join(f"{v:.8g}" for v in solar["velocity_xyz_kms"])
        st.table(pd.DataFrame([dict(坐标="银心位置 (X, Y, Z)",数值="("+xyz+")",单位="kpc"),
                               dict(坐标="银心总速度 (U, V, W)",数值="("+uvw+")",单位="km/s")]))
        if solar["velocity_mode"]=="peculiar":
            peculiar=", ".join(f"{v:g}" for v in solar["peculiar_velocity_kms"])
            st.write(f"太阳本动 (U, V, W) = ({peculiar}) km/s；V 总 = {solar['vlsr']:g} + {solar['Vpec']:g} = {solar['V']:.8g} km/s。")
        st.caption("右手银心坐标：太阳位于 (−R0, 0, z0)；X/U 朝银心，Y/V 朝银河旋转方向，Z/W 朝北银极。")
        with st.popover("太阳参数来源与约定"):
            for field,info in solar["references"].items():
                refs=[ref for ref in [info.get("reference"),*info.get("additional_references",[])] if ref and ref.startswith("https://")]
                text=field+"："+info["source"]
                if refs:
                    st.markdown(text+" · "+" · ".join(f"[文献 {i+1}]({ref})" for i,ref in enumerate(refs)))
                else:
                    st.write(text)
            st.caption("R0 为太阳至银心的银盘平面半径。各参考值独立选择，不随太阳参数重标定势模型；所选值作为固定条件，文献误差未加入 MC。")
    except Exception as exc:
        error_message(exc)

model_panel.container(key="model_summary").html(model_summary(pot_name,potential,solar))

with right.container(border=True):
    st.header("Monte Carlo 设置")
    mc1,mc2,mc3=st.columns(3)
    n_samples=mc1.number_input("MC 次数 / 分支",min_value=1,max_value=100000,value=10000,step=1000)
    random_seed=mc2.checkbox("随机生成种子",value=True,key="mc_random_seed",on_change=randomize_mc_seed,
                            help="默认勾选，首次打开时生成一次并显示实际种子；其他控件变化不会重新生成。取消后可手动编辑，再次勾选生成新值。")
    seed=mc2.number_input("随机种子",min_value=0,max_value=4294967295,step=1,key="mc_seed",disabled=random_seed)
    missing=mc3.checkbox("缺失相关系数用独立近似",value=False)
    save_results=st.checkbox("保存计算结果到本地",value=True,key="mc_save_results",
        help="勾选时建立本地运行目录；取消后 MC、子结构结果和图形仅保留在当前会话内存，可主动下载。保存选择在启动计算时固定。")
    if not save_results:
        st.caption("仅保留当前会话最新一份计算结果。服务重启后无法从本地恢复；已有观测查询缓存独立于本选项。")
    with st.expander("轨道积分设置与方法限制"):
        p1,p2,p3=st.columns(3)
        periods=p1.number_input("圆轨道周期倍数",min_value=.1,max_value=100.,value=10.)
        accuracy=p2.selectbox("dop853 相对精度",[1e-8,1e-9,1e-10,1e-7,1e-6],format_func=lambda x:f"{x:.0e}")
        max_time=p3.number_input("积分时长上限 [kpc/(km/s)]",min_value=.01,max_value=100.,value=20.,
                                 help="1 kpc/(km/s)≈0.978 Gyr")
        clock=st.selectbox("周期时钟能量",["legacy_clipped","physical"],format_func=lambda x:{"legacy_clipped":"截断能量 min(E,-100)（仅束缚样本）","physical":"实际 E"}[x])
        st.caption("MC 结果中 E≥0 时，束缚轨道参数和作用量记为 NaN。")

st.divider()
st.divider()
st.subheader("视向速度：公开记录、时间序列与最终采用值")
rv1,rv2=st.columns([2,1])
surveys=rv1.multiselect("RV 数据源（all 查询全部已实现接口）",SURVEYS+["all"],default=["Gaia"])
rv_radius=rv2.number_input("交叉匹配半径 [arcsec]",min_value=.1,max_value=30.,value=2.)
st.caption(
    "已接入 Gaia 主表及公开 epoch 产品、LAMOST DR12 v2.0（LRS AFGK、MRS 单次曝光谱与叠加谱 RV）、"
    "GALAH DR3 allspec、APOGEE DR17 visits、DESI DR1 MWS 叠加谱。  \n"
    "LAMOST 低分辨率显示 g 波段 S/N，中分辨率保留 B/R 并优先显示 B 波段；DESI 显示 B arm。缺失 S/N 留空。"
)
if st.button("查询所选 RV 来源",disabled=target is None or pending_target):
    with st.spinner("分别查询所选巡天；每个来源独立处理失败…"):
        ss.rv_queries=query_surveys(surveys,target,ss.confirmed_link,rv_radius,refresh)
        ss.final_rv=None
queries=ss.rv_queries
if queries:
    dataframe([dict(巡天=k,状态=v["status"],记录数=len(v.get("records",[])),说明=v.get("reason",v.get("coverage",""))) for k,v in queries.items()])
    if "Gaia" in queries:
        gaia_query=queries["Gaia"]
        gaia_rows=gaia_query.get("records",[])
        epoch_count=sum(row["observation_id"]!="main" for row in gaia_rows)
        epoch_status=gaia_query.get("epoch_status","unknown")
        epoch_label={"ok":"成功","partial":"部分产品成功","request_failed":"请求失败","no_public_epochs":"未返回公开多历元 RV"}.get(epoch_status,epoch_status)
        cache_note="；使用 24 小时内缓存" if any(p.get("cache_used") for p in gaia_query.get("products",[])) else ""
        st.caption(f"Gaia 主表汇总 {len(gaia_rows)-epoch_count} 条；RVS 多历元 {epoch_count} 条；多历元状态：{epoch_label}{cache_note}。")
        if epoch_status not in {"ok","no_public_epochs","unknown"}:
            st.warning("Gaia 部分或全部多历元产品未取得；主表汇总及已成功取得的记录仍可使用。各产品原因见下方原始响应。")
    with st.expander("巡天原始响应与逐产品状态"):
        requested_json(queries,"inspect_rv_queries_"+ss.target_revision)
records=gaia_main(target) if target and "Gaia" not in queries else []
records += [r for q in queries.values() for r in q.get("records",[])]
with st.expander("自定义RV",expanded=not records):
    use_rv_prior,rv_prior_spec,user_v,user_e=rv_prior_controls(target,solar,pending_target)
    f1,f2=st.columns(2)
    user_fmt=f1.selectbox("时间格式",list(TIME_FORMATS),format_func=TIME_FORMATS.get,key="user_time_format",disabled=use_rv_prior)
    user_scale=f2.selectbox("时间尺度",list(TIME_SCALES),format_func=TIME_SCALES.get,key="user_time_scale",
                           disabled=use_rv_prior,help="计时标准，不是时区；应与原始观测记录一致。一般地面观测时间采用 UTC。")
    example=time_example(user_fmt,user_scale)
    user_t=st.text_input("观测时间（选填）",placeholder=f"例：{example}；留空仍可用于计算",key="user_rv_time",disabled=use_rv_prior)
    st.caption(f"所选写法示例：{example}（{user_scale.upper()}），表示 UTC 2024-01-01 00:00:00 这一时刻。MJD = JD − 2400000.5。")
    with st.popover("时间格式和时间尺度是什么？"):
        st.markdown("**时间格式**是时间的写法：同一时刻可写成 MJD `60310.0`、JD `2460310.5`、ISO `2024-01-01 00:00:00`，或带 T 的 `2024-01-01T00:00:00`（这里均为 UTC）。")
        st.markdown("**时间尺度**是计时标准，与北京时间等时区不同。同一时刻写成 UTC 是 `2024-01-01 00:00:00`，写成 TAI 是 `2024-01-01 00:00:37`，写成 TT 是 `2024-01-01 00:01:09.184`；这不是三次不同的观测。TDB、TCB 常见于太阳系质心相关数据，应按数据来源选择。")
        st.caption("北京时间须先减去 8 小时再按 UTC 输入。仅有日期可输入 YYYY-MM-DD，并标为日期精度。此处输入观测者记录的时间；BJD/HJD 还包含参考位置和光行时改正，不能仅按 JD 输入。转换使用 Astropy Time。")
    user_note=st.text_input("RV 来源 / 备注",value="用户提供",disabled=use_rv_prior)
    if st.button("添加此 RV 记录",disabled=target is None or use_rv_prior):
        try:
            r=custom_rv(user_v,user_e,user_t or None,user_fmt,user_scale,user_note)
            custom_records=ss.setdefault("custom_records",{}).setdefault(ss.target_revision,[])
            r["observation_id"]="custom:"+fingerprint([user_v,user_e,user_t,user_fmt,user_scale,user_note])[:12]
            r["record_id"]=fingerprint(r)[:20]
            if not any(x["record_id"]==r["record_id"] for x in custom_records):
                custom_records.append(r)
            ss.final_rv=None
        except Exception as exc:
            error_message(exc)
if target:
    records += ss.get("custom_records",{}).get(ss.target_revision,[])
records=deduplicate(records)
if records:
    records=prepared_rv_records(ss,records,target or {})
    record_frame=pd.DataFrame([dict(巡天=r["survey"],RV_kms=r["rv"],误差_kms=r["rv_error"],光谱SNR=r.get("snr"),SNR波段=r.get("snr_band"),
                                  版本=r["release"],采用候选=r["record_id"],对象ID=r["object_id"],观测ID=r["observation_id"],SNR定义=r.get("snr_definition"),类型=r["record_type"],质量通过=r["quality_ok"],
                                  关联已确认=r["match_confirmed"],原时间="" if r["time_raw"] is None else str(r["time_raw"]),时间格式=r["time_format"],尺度=r["time_scale"],
                                  BJD_TDB=r.get("time_bjd_tdb"),时间转换状态=r.get("time_conversion_status"),
                                  时间说明=r["time_note"]+"；"+r.get("time_conversion_note",""),重复产品=r.get("duplicate_of")) for r in records])
    quality_help = "\n".join(
        f"- **{survey}** {RV_QUALITY_RULES.get(survey, '筛选条件由该数据源的接口定义。')}"
        for survey in sorted({record["survey"] for record in records})
    )
    st.dataframe(
        record_frame, use_container_width=True, hide_index=True,
        column_config={"质量通过": st.column_config.CheckboxColumn(help=quality_help)},
    )
    uncertain={r["family"] for r in records if not r["match_confirmed"]}
    if uncertain:
        accepted=st.multiselect("确认属于当前目标的巡天对象（请检查角距离和歧义）",sorted(uncertain),key="accepted_matches_"+ss.target_revision)
        for r in records:
            if r["family"] in accepted:
                r["match_confirmed"]=True
                r["match"]={**r["match"],"user_confirmed":True}
        with st.expander("匹配角距离与原始记录"):
            requested_json(records,"inspect_rv_matches_"+ss.target_revision)
    st.subheader("RV 时间序列")
    if any(number(r.get("time_bjd_tdb")) is not None and number(r.get("rv")) is not None and not r.get("duplicate_of") for r in records):
        display=st.radio("观测时间显示",["bjd","calendar"],format_func=lambda x:{"calendar":"日期时间（TDB）","bjd":"BJD（TDB）"}[x],horizontal=True,key="rv_unified_display")
        st.caption("所有可转换记录使用同一条 BJD（TDB）时间轴。地面观测采用目标坐标、观测站位置和光行时校正；Gaia 已发布的质心时间不重复校正。")
        rv_figure=cached_rv_figure(ss,records,"unified",display)
        st.plotly_chart(rv_figure,use_container_width=True,key="rv_time_series")
        plotted=sum(rv_figure.layout.meta["plotted_by_group"].values())
        st.caption(f"图中 {plotted} 条记录：圆点为单次观测，空心菱形为合并结果，叉号为质量未通过的记录；纵向为 RV 误差，横向范围表示仅有日期或合并曝光的时间范围。悬停查看 S/N、原时间与转换方法。其余 {len(records)-plotted} 条（无时间、尺度未确认、无 RV 或重复产品）保留在表格；无时间 RV 仍可采用。")
    else:
        st.info("没有可可靠绘制的时间。无时间 RV 仍可用于最终采用值。")
    pending=[r for r in records if r.get("time_conversion_status") not in {"ok","no_time"} and not r.get("duplicate_of")]
    if pending:
        st.info("有记录因时间尺度未确认或转换条件不足而未纳入统一图；原时间与原因见表格。GALAH MJDlocal 保持未确认，不默认当作 UTC。")

adopt1,adopt2=st.columns([1.1,2])
rv_adoption_methods = {
    "采用某一条测量": "single",
    "全部独立有效测量平均": "all",
    "某一巡天项目测量值平均": "survey",
    "勾选部分测量平均": "selected",
    "采用用户自定义值": "custom",
}
adopt_method=adopt1.selectbox("最终 RV 选择方法",list(rv_adoption_methods),key="rv_adopt_method")
rv_method=rv_adoption_methods[adopt_method]
quality=True
is_average=rv_method in {"all","survey","selected"}
average_survey=None
if rv_method == "survey":
    sources_with_rv = {r["survey"] for r in records if number(r["rv"]) is not None}
    survey_options = [survey for survey in SURVEYS if survey in sources_with_rv]
    average_survey = adopt1.selectbox(
        "参与平均的巡天项目", survey_options, index=None, key="rv_average_survey",
        placeholder="请选择巡天项目" if survey_options else "暂无已查询的巡天 RV",
        disabled=not survey_options,
    )
weighting=adopt1.selectbox("平均方法",["inverse_variance","arithmetic"],format_func=lambda x:{"inverse_variance":"逆方差加权平均","arithmetic":"算术平均"}[x],key="rv_average_weighting") if is_average else None
ids=[]
effective=[]
with adopt2:
    selectable=selection_candidates(records)
    lookup={r["record_id"]:r for r in selectable}
    # Dataset identity is independent of request-completion order. Never write
    # an initial default back over a user's selection on ordinary reruns.
    choice_revision=fingerprint([ss.get("target_revision"),[(r["record_id"],r["rv"],r["rv_error"]) for r in selectable]])[:20]
    def rv_label(k):
        r=lookup[k]
        return f"{r['survey']} {r['release']} · {r['observation_id']} · {number(r['rv']):.8g} ± {number(r['rv_error']):.6g} km/s"
    if rv_method=="single" and lookup:
        ids=[st.selectbox("采用的记录",list(lookup),format_func=rv_label,key="rv_single_"+choice_revision)]
    elif rv_method=="selected":
        ids=st.multiselect("参与平均的记录",list(lookup),format_func=rv_label,key="rv_selected_"+choice_revision)
    elif rv_method in {"all", "survey"}:
        if rv_method == "all" or average_survey is not None:
            effective = eligible_records(records, quality, survey=average_survey)
            st.caption(f"当前可用独立记录 {len(effective)} 条。去重后优先使用单次记录，排除同族合并值与无效误差。")
            st.write([r["record_id"] for r in effective])
    elif rv_method=="custom":
        if use_rv_prior:
            st.caption(f"采用上方 RV 分布先验：中心 {user_v:.6g} km/s，σ={user_e:g} km/s（族群宽度）。" if rv_prior_spec else "等待有效目标与太阳参数以生成 RV 先验。")
        else:st.caption(f"采用上方自定义输入：{user_v} ± {user_e} km/s；时间可空。")
    if not lookup and rv_method!="custom":
        st.info("暂无可采用的有效测量：请确认匹配对象、检查质量与正误差，或输入自定义 RV。")
    rv_selection={"method":adopt_method,"ids":ids,"quality":quality,"weighting":weighting,
                  "records":sorted(records,key=lambda r:r["record_id"]),
                  "custom":({"prior":rv_prior_spec} if use_rv_prior else [user_v,user_e,user_t,user_fmt,user_scale,user_note]) if rv_method=="custom" else None}
    if rv_method == "survey":
        rv_selection["survey"] = average_survey
    rv_signature=fingerprint(rv_selection)
    if st.button("明确采用当前 RV",type="primary",disabled=(
        target is None
        or (rv_method=="custom" and use_rv_prior and rv_prior_spec is None)
        or (rv_method=="survey" and not effective)
    )):
        try:
            if rv_method=="custom":
                if use_rv_prior:final=adopt_prior(rv_prior_spec)
                else:
                    r=custom_rv(user_v,user_e,user_t or None,user_fmt,user_scale,user_note)
                    final=adopt_rv([r],"single",[r["record_id"]])
                    final["method"]="custom"
            else:
                final=adopt_rv(records,rv_method,ids,weighting,quality,survey=average_survey)
            ss.final_rv=final
            ss.final_rv_signature=rv_signature
        except Exception as exc:
            error_message(exc)
    rv_current=ss.final_rv is not None and ss.get("final_rv_signature")==rv_signature
    if ss.final_rv:
        f=ss.final_rv
        st.metric("最终采用 RV [km/s]",f"{f['value']:.6g}",f"± {f['error']:.5g} km/s",delta_color="off")
        if f.get("is_prior"):st.info(f["assumptions"])
        else:
            st.caption(
                f"RV测量弥散={f['scatter_kms']} km/s；χ²/dof={f['reduced_chi2']}。"
                f"{RV_ADOPTION_ASSUMPTIONS}"
            )
        if not rv_current:
            st.warning("RV 选择设置已改变，请重新明确采用；旧采用值不对应当前选择。")
        if f.get("reduced_chi2") is not None and f["reduced_chi2"]>3:
            st.warning("RV 一致性较差，可能有时间变化、双星或巡天偏移；当前形式误差可能低估不确定性。")

st.divider()
gc_problems=[]
if target is None:gc_problems.append("尚未确认目标")
if pending_target:gc_problems.append("目标查询输入已更改，需重新确认目标")
if not branches:gc_problems.append("尚未采用有效距离")
gc_config=None if gc_problems else dict(target=target,branches=branches,final_rv=ss.final_rv if rv_current else None,
    n_samples=int(n_samples),seed=int(seed),missing_correlations="independent" if missing else "error",
    distance_candidates=available,distance_adoption=distance_adoption,rv_records=records)
st.subheader("运行 Monte Carlo")
config=None
problems=[]
if not target:
    problems.append("尚未确认目标")
if pending_target:
    problems.append("查询输入已更改，尚未重新确认目标")
if not rv_current:
    problems.append("尚未明确采用与当前选择一致的最终 RV")
if not branches:
    problems.append("尚未明确采用可计算的星表距离" if distance_mode=="星表距离" else "自定义距离无效")
if not potential:
    problems.append("引力势配置无效")
if not solar:
    problems.append("太阳参数无效")
if not problems:
    config=dict(target=target,distance_mode=distance_mode,distance_adoption=distance_adoption,branches=branches,distance_candidates=available,
                rv_records=records,rv_queries=queries,final_rv=ss.final_rv,potential=potential,solar=solar,
                n_samples=int(n_samples),seed=int(seed),missing_correlations="independent" if missing else "error",
                integration=dict(periods=periods,accuracy=accuracy,max_time=max_time,clock=clock,chunk_size=64),
                cross_release_link=dict(confirmed_dr3_id=ss.confirmed_link,selected=ss.get("selected_link"),candidates=ss.links),
                sampling_assumptions=["引力势和太阳参数固定","右手银心坐标与 U/V/W 符号约定；详见科学说明"])
    try:
        validate_config(config)
    except Exception as exc:
        problems.append(str(exc))
current_fingerprint=fingerprint(config) if config else None
if problems:
    st.info("；".join(problems))
else:
    with st.expander("计算前最终输入与配置摘要",expanded=False):
        st.write(dict(source_id=target["source_id"],release=target["release"],ref_epoch=target["ref_epoch"],
                      distances=[dict(source=d["key"],p50_kpc=d["p50"],minus=d["error_minus"],plus=d["error_plus"]) for d in branches],
                      final_RV_kms=ss.final_rv["value"],RV_sigma_kms=ss.final_rv["error"],RV_kind="模型先验" if ss.final_rv.get("is_prior") else "观测/用户测量",potential=pot_name,
                      solar={k:solar[k] for k in ("R0","z0","U","V","W","units")},MC_per_branch=int(n_samples),seed=int(seed),integration=config["integration"]))
        st.caption("输入配置 SHA256："+current_fingerprint)
running=current_job()
if running:
    ss.active_run=str(running)
memory_active=active_memory_job()
if memory_active and memory_active.kind=="mc":ss["_memory_job"]=memory_active
save_name = ""
if save_results:
    save_name = st.text_input(
        "保存文件名（选填）", key="mc_save_name", placeholder="留空使用自动名称",
        help="用作本次运行目录和整次下载 ZIP 的名称。同名时自动追加编号。",
    )
if st.button("运行并保存 MC" if save_results else "运行 MC（不保存）",type="primary",
             disabled=bool(problems) or running is not None or memory_active is not None):
    try:
        if save_results:
            path=start_job(config, save_name=save_name)
            release_memory(ss)
            ss.active_run=str(path);ss.view_run=str(path);ss["_memory_view"]=False
        else:
            job=start_memory_mc(config)
            release_memory(ss)
            ss["_memory_job"]=job;ss["_memory_view"]=True
            ss.active_run=None;ss.view_run=None
        clear_view_cache(ss);clear_association_view(ss);clear_literature_view(ss)
        st.rerun()
    except Exception as exc:
        error_message(exc)


memory_job=ss.get("_memory_job")
memory_running=memory_job is not None and memory_job.status()["state"] not in {"complete","complete_with_errors","failed"}
@st.fragment(run_every=2 if ss.active_run or memory_running else None)
def job_progress():
    if ss.active_run:
        path=Path(ss.active_run)
        status=read_json(path/"status.json")
        st.progress(float(status.get("fraction",0)),text=status.get("message",""))
        st.caption("run_id："+path.name+" · 状态："+status["state"])
        if status["state"] in {"complete","complete_with_errors","failed"}:
            ss.view_run=str(path)
            ss.active_run=None
            st.rerun()
    job=ss.get("_memory_job")
    if job is not None:
        status=job.status()
        st.progress(float(status.get("fraction",0)),text=status.get("message",""))
        st.caption("本次任务：仅内存，不自动保存本地结果")
        if status["state"] in {"complete","complete_with_errors","failed"}:
            if job.result is not None and ss.get("_memory_result") is not job.result:
                ss["_memory_result"]=job.result;ss["_memory_view"]=True
                st.rerun()
            if status["state"]=="failed":
                st.error(status.get("message","计算失败"))
                if st.button("查看内存任务日志"):st.code(job.log_text(),language=None)

job_progress()

results_panel(current_fingerprint,target=target,gc_config=gc_config,gc_persistent=save_results,gc_blocked=gc_problems)

with st.expander("运行环境、原文件完整性与使用说明"):
    st.write("新程序、环境、查询缓存、日志、临时文件与运行结果都位于 stellar_dynamics_web。原程序不会被直接作为批处理脚本导入。")
    if st.button("核对原项目文件哈希"):
        st.json(verify_originals())
    st.caption("启动与使用说明见仓库根目录的 README.md。科学说明见 stellar_dynamics_web/docs/。")
