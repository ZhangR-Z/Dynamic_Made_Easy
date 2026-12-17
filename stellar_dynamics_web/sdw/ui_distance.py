"""Explicit custom-distance input definitions and analytic previews."""
import streamlit as st
from .distances import custom_distance
from .distance_models import normal_distance,lognormal_distance,modulus_distance
from .ui_helpers import error_message


def custom_distance_controls():
    kind=st.radio("自定义距离输入类型",["距离与误差","距离模数与误差"],horizontal=True,key="custom_distance_input_type")
    if kind=="距离与误差":
        mode=st.selectbox("距离采样形式",["线性高斯","log（对数正态）","非对称分位数（P16/P50/P84）"],key="custom_distance_sampling")
        if mode=="非对称分位数（P16/P50/P84）":
            c1,c2,c3=st.columns(3)
            value=c1.number_input("距离 [kpc]",min_value=.000001,value=1.,format="%.6f",key="custom_distance_value")
            for previous, current in (("lo", "minus"), ("hi", "plus")):
                old_key = "custom_distance_error_" + previous
                new_key = "custom_distance_error_" + current
                if new_key not in st.session_state:
                    st.session_state[new_key] = st.session_state.get(old_key, .1)
            error_minus=c2.number_input("下侧误差 [kpc]",min_value=.000001,value=None,format="%.6f",key="custom_distance_error_minus")
            error_plus=c3.number_input("上侧误差 [kpc]",min_value=.000001,value=None,format="%.6f",key="custom_distance_error_plus")
            st.caption("距离值为 P50，两侧误差为 P50−P16 与 P84−P50；沿用分段 lognormal 分位数近似，任意非对称输入不一定对应高斯距离模数。")
        else:
            c1,c2=st.columns(2)
            value=c1.number_input("距离 [kpc]",min_value=.000001,value=1.,format="%.6f",key="custom_distance_value")
            sigma=c2.number_input("距离误差 [kpc]",min_value=.000001,value=.1,format="%.6f",key="custom_distance_sigma")
            st.caption("输入的距离和误差分别表示线性空间的均值与标准差（1σ）。")
            st.caption("逐次在线性距离上高斯抽样；非正距离保留为失败，不取绝对值或重抽。" if mode=="线性高斯" else
                       "ln(d/kpc) 按高斯抽样；精确匹配输入的距离均值和标准差，因此距离中值可与输入均值不同。")
    else:
        mode="距离模数"
        c1,c2=st.columns(2)
        value=c1.number_input("距离模数 μ₀ [mag]",value=10.,step=.1,format="%.6f",key="custom_distance_modulus")
        sigma=c2.number_input("距离模数误差 [mag]",min_value=.000001,value=.2,step=.01,format="%.6f",key="custom_distance_modulus_error")
        st.caption("请输入已改正消光的 μ₀=(m−M)₀，或消光可忽略时的 m−M；这里不额外估计消光。误差为距离模数的标准差（1σ）。")
        st.caption("每次先高斯抽样距离模数，再按 d[kpc]=10^((μ₀−10)/5) 转换；自动得到非对称距离误差。")
    try:
        if mode=="线性高斯":distance=normal_distance(value,sigma)
        elif mode=="log（对数正态）":distance=lognormal_distance(value,sigma)
        elif mode=="距离模数":distance=modulus_distance(value,sigma)
        else:distance=custom_distance(value,error_minus,error_plus)
    except (ValueError,TypeError,OverflowError) as exc:
        error_message(exc)
        return None
    a,b,c=st.columns(3)
    a.metric("距离 P50 [kpc]",f"{distance['p50']:.8g}")
    b.metric("距离 error_minus [kpc]",f"{distance['error_minus']:.8g}")
    c.metric("距离 error_plus [kpc]",f"{distance['error_plus']:.8g}")
    if mode=="log（对数正态）":
        p=distance["model_parameters"]
        st.caption(f"等价高斯距离模数：μ₀={p['mean_modulus_mag']:.6g} mag，σμ={p['sigma_modulus_mag']:.6g} mag。")
    if mode=="线性高斯" and distance["expected_invalid_fraction"]>=.001:
        st.warning(f"该高斯分布预计有 {distance['expected_invalid_fraction']:.2%} 的距离≤0，正式 MC 将保留失败行；上方分位数仅描述正距离样本。")
    return distance
