"""Prior checkbox and read-only derived fields, preserving manual RV drafts."""
import streamlit as st
from .common import fingerprint
from .rv_prior import model_for_target
from .ui_helpers import error_message


def mode_changed():
    ss=st.session_state
    invalidate=True
    if ss.get("user_rv_distribution_prior"):
        ss["_rv_prior_previous_method"]=ss.get("rv_adopt_method","采用某一条测量")
        ss["rv_adopt_method"]="采用用户自定义值"
    elif "_rv_prior_previous_method" in ss:
        previous=ss.pop("_rv_prior_previous_method")
        current=ss.get("rv_adopt_method")
        if current=="采用用户自定义值":ss["rv_adopt_method"]=previous
        else:invalidate=bool((ss.get("final_rv") or {}).get("is_prior"))
        ss["_manual_rv_defaults"]=dict(ss.get("_manual_rv_draft",{}))
    if invalidate:
        ss["final_rv"]=None
        ss.pop("final_rv_signature",None)


def controls(target,solar,pending_target=False):
    enabled=st.checkbox("使用 RV distribution prior",value=False,key="user_rv_distribution_prior",on_change=mode_changed,
        help="缺少 RV 时，按银心三维速度三个独立分量 N(0,120²) 的各向同性先验补全。采用当前太阳总速度，自动计算日心 RV 中心；σ 固定为 120 km/s。")
    if not enabled:
        ss=st.session_state
        # Hidden widgets are cleaned up by Streamlit; keep these two small draft
        # values across switching to the prior, without overwriting user inputs.
        previous=ss.get("_manual_rv_defaults",{})
        r1,r2=st.columns(2)
        value=r1.number_input("RV [km/s]",value=previous.get("value",0.),format="%.5f",key="user_rv")
        error=r2.number_input("RV error [km/s]",min_value=.000001,value=previous.get("error",1.),format="%.6f",key="user_rv_error")
        ss["_manual_rv_draft"]=dict(value=value,error=error)
        return False,None,value,error
    if not target or pending_target or not solar:
        st.info("请先确认当前目标和有效太阳参数，随后自动生成 RV 先验。")
        return True,None,None,None
    try:prior=model_for_target(target,solar)
    except (ValueError,TypeError) as exc:
        error_message(exc)
        return True,None,None,None
    key="rv_prior_"+fingerprint(prior)[:16]
    r1,r2=st.columns(2)
    r1.number_input("RV [km/s]",value=prior["mean_kms"],format="%.5f",disabled=True,key=key+"_value")
    r2.number_input("RV error [km/s]",value=prior["sigma_kms"],format="%.6f",disabled=True,key=key+"_error")
    st.caption("模型先验：三个银心速度分量独立、各向同性，分别为 N(0,120²)；投影后的 σ 仍为 120 km/s，这里不是观测误差。")
    st.caption("RV 中心随目标方向和当前太阳总速度自动更新。先验无观测时间，不添加为观测记录或参与测量平均；下方仍需明确采用当前 RV。")
    return True,prior,prior["mean_kms"],prior["sigma_kms"]
