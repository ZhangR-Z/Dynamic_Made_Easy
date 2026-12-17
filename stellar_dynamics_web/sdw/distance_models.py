"""Explicit custom-distance distributions; legacy catalogue quantiles stay separate.

Original modulus recipe: dyn_agama_MC.py:115-116 and
Action_agama_MC.py:105-106 (comments only; originals remain read-only).
"""
import numpy as np
from scipy.special import ndtr,ndtri

LN10=float(np.log(10.))
PROBABILITIES=np.array([.16,.5,.84])
MODELS={"normal_distance","lognormal_distance","normal_distance_modulus"}


def _positive(value,name):
    value=float(value)
    if not np.isfinite(value) or value<=0:raise ValueError(name+"必须为正且有限")
    return value


def _record(model,quantiles,*,parameters,inputs,sampling,assumptions,**extra):
    lo,med,hi=map(float,quantiles)
    if not np.isfinite([lo,med,hi]).all() or not 0<lo<med<hi:
        raise ValueError("距离参数超出可表示范围，无法得到有限、正且有序的距离分位数")
    return dict(key="custom",label="用户自定义",status="ok",release="用户提供",table=None,match="用户指定",unit="kpc",
        sampling_model=model,model_parameters=parameters,input_definition=inputs,sampling=sampling,assumptions=assumptions,
        p16=lo,p50=med,p84=hi,error_minus=med-lo,error_plus=hi-med,**extra)


def normal_distance(mean,sigma):
    """Untruncated Gaussian draws in kpc; preserve nonpositive failed draws."""
    mean=_positive(mean,"距离均值");sigma=_positive(sigma,"距离标准差")
    invalid=float(ndtr(-mean/sigma))
    # Display the same positive-distance population used by physical summaries.
    # This is NOT a truncation/resampling of the actual Gaussian MC stream.
    q=mean+sigma*ndtri(invalid+(1-invalid)*PROBABILITIES)
    return _record("normal_distance",q,parameters=dict(mean_kpc=mean,sigma_kpc=sigma),
        inputs=dict(kind="distance",value_kpc=mean,error_kpc=sigma,value_meaning="linear mean",error_meaning="linear standard deviation (1 sigma)"),
        sampling="距离在线性空间高斯抽样；非正值保留原始抽样，物理距离标记无效，不重抽",
        assumptions=["距离及误差分别为线性空间均值和标准差；不将其当作 P50 和分位数误差",
                     "距离独立于 Gaia 位置、自行及 RV；未重复使用 Gaia 视差",
                     "距离预览和物理汇总的分位数仅统计正距离；失败行仍保留"],
        expected_invalid_fraction=invalid,preview_interval_scope="positive-distance draws only; no resampling")


def lognormal_distance(mean,sigma):
    """Exact lognormal matching the supplied LINEAR mean and standard deviation."""
    mean=_positive(mean,"距离均值");sigma=_positive(sigma,"距离标准差")
    # logaddexp avoids squaring an overflowing ratio for unusually large errors.
    variance_ln=float(np.logaddexp(0.,2*(np.log(sigma)-np.log(mean))))
    sigma_ln=float(np.sqrt(variance_ln));mean_ln=float(np.log(mean)-variance_ln/2)
    mu=10+5*mean_ln/LN10;sigma_mu=5*sigma_ln/LN10
    with np.errstate(over="ignore",under="ignore"):
        q=np.exp(mean_ln+sigma_ln*ndtri(PROBABILITIES))
    return _record("lognormal_distance",q,
        parameters=dict(mean_ln_kpc=mean_ln,sigma_ln_distance=sigma_ln,mean_modulus_mag=mu,sigma_modulus_mag=sigma_mu),
        inputs=dict(kind="distance",value_kpc=mean,error_kpc=sigma,value_meaning="linear mean",error_meaning="linear standard deviation (1 sigma)"),
        sampling="精确匹配输入距离均值及标准差的对数正态；等价距离模数高斯抽样后逐行转换",
        assumptions=["ln(d/kpc) 为高斯；参数按输入的线性均值及标准差精确换算，不用一阶误差近似",
                     "对数正态的距离中值一般不同于输入均值；距离分位数保留不对称性",
                     "距离独立于 Gaia 位置、自行及 RV；未重复使用 Gaia 视差"],expected_invalid_fraction=0.)


def modulus_distance(modulus,sigma):
    """Gaussian extinction-corrected modulus (mag) -> lognormal distance (kpc)."""
    modulus=float(modulus);sigma=_positive(sigma,"距离模数标准差")
    if not np.isfinite(modulus):raise ValueError("距离模数必须为有限数值")
    with np.errstate(over="ignore",under="ignore"):
        q=np.power(10.,(modulus+sigma*ndtri(PROBABILITIES)-10)/5)
    return _record("normal_distance_modulus",q,
        parameters=dict(mean_modulus_mag=modulus,sigma_modulus_mag=sigma),
        inputs=dict(kind="distance_modulus",value_mag=modulus,error_mag=sigma,value_meaning="extinction-corrected modulus mean",error_meaning="modulus standard deviation (1 sigma)"),
        sampling="距离模数 μ₀ 高斯抽样，逐行 d[kpc]=10**((μ₀-10)/5)；不再按距离误差二次抽样",
        assumptions=["用户提供已改正消光的 μ₀=(m−M)₀，或消光可忽略；程序不另行估计消光",
                     "距离模数误差按高斯标准差解释；相应距离为对数正态分布",
                     "距离模数及其误差独立于 Gaia 位置、自行及 RV；未重复使用 Gaia 视差"],
        expected_invalid_fraction=0.,reference_recipe="dyn_agama_MC.py:115-116; Action_agama_MC.py:105-106 (comments)")


def sample_custom(distance,rng,n):
    """Return distance plus the actual/derived modulus on the SAME sample row."""
    model=distance["sampling_model"];p=distance["model_parameters"]
    if model=="normal_distance":
        raw=rng.normal(_positive(p["mean_kpc"],"距离均值"),_positive(p["sigma_kpc"],"距离标准差"),n)
        modulus=np.full(n,np.nan);positive=np.isfinite(raw)&(raw>0)
        modulus[positive]=10+5*np.log10(raw[positive])
    elif model in {"lognormal_distance","normal_distance_modulus"}:
        mean=float(p["mean_modulus_mag"]);sigma=_positive(p["sigma_modulus_mag"],"距离模数标准差")
        if not np.isfinite(mean):raise ValueError("距离模数必须有限")
        modulus=rng.normal(mean,sigma,n)
        with np.errstate(over="ignore",under="ignore"):
            raw=np.power(10.,(modulus-10)/5)
    else:raise ValueError("未支持的自定义距离抽样形式："+str(model))
    good=np.isfinite(raw)&(raw>0)
    d=np.where(good,raw,np.nan)
    logd=np.full(n,np.nan);logd[good]=np.log10(raw[good])
    reason=np.where(raw<=0,"nonpositive_distance",np.where(np.isfinite(raw),"ok","nonfinite_distance"))
    fields=dict(distance=d,distance_raw_sample=raw,distance_modulus=modulus,log10_distance=logd,distance_sample_reason=reason)
    metadata=dict(model=model,parameters=p,input_definition=distance["input_definition"],
        assumptions=distance["assumptions"],n_requested=n,n_valid=int(good.sum()),n_invalid=int((~good).sum()),
        modulus_role="derived from positive distance draws" if model=="normal_distance" else "direct Gaussian draw; distance is its row-wise transform")
    return fields,metadata
