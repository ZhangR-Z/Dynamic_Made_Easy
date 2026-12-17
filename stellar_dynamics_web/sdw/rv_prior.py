"""Missing-RV prior: isotropic Galactic velocity -> heliocentric LOS velocity.

Centre formula follows Eaction_agama.py:getrv (lines 40-44), read-only.
The user-specified prior is N(0,120^2 I) in three Cartesian components;
120 km/s is a population dispersion, not an observational RV uncertainty.
"""
from copy import deepcopy
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
from .common import number,source_id

MODEL="isotropic_galactic_velocity_120"
VERSION="1.0"
SIGMA_KMS=120.


def mean_from_galactic(l,b,solar_velocity):
    """l,b in degrees; U toward centre, V with rotation, W north; total Sun."""
    velocity=np.asarray(solar_velocity,dtype=float)
    if velocity.shape!=(3,) or not np.isfinite(velocity).all():raise ValueError("RV 先验需要有限的太阳银心总速度 U、V、W")
    # Keep the operation order of the original getrv recipe as well.
    l,b=np.asarray(l)/180*np.pi,np.asarray(b)/180*np.pi
    return -((velocity[1]*np.sin(l)+velocity[0]*np.cos(l))*np.cos(b)+velocity[2]*np.sin(b))


def mean_from_icrs(ra,dec,solar_velocity):
    ra,dec=np.broadcast_arrays(np.asarray(ra,dtype=float),np.asarray(dec,dtype=float))
    result=np.full(ra.shape,np.nan)
    valid=np.isfinite(ra)&np.isfinite(dec)&(np.abs(dec)<=90)
    if valid.any():
        gal=SkyCoord(ra=ra[valid]*u.deg,dec=dec[valid]*u.deg,frame="icrs").galactic
        result[valid]=mean_from_galactic(gal.l.deg,gal.b.deg,solar_velocity)
    return result


def model_for_target(target,solar):
    if not target or not solar:raise ValueError("请先确认目标和有效的太阳参数，再生成 RV 先验")
    ra,dec=number(target.get("ra")),number(target.get("dec"))
    if ra is None or dec is None or not 0<=ra<360 or not -90<=dec<=90:raise ValueError("RV 先验需要有效的 ICRS RA、Dec")
    velocity=[number(solar.get(k)) for k in ("U","V","W")]
    if any(v is None for v in velocity):raise ValueError("RV 先验需要太阳银心总速度 U、V、W")
    gal=SkyCoord(ra=ra*u.deg,dec=dec*u.deg,frame="icrs").galactic
    centre=float(mean_from_galactic(gal.l.deg,gal.b.deg,velocity))
    return dict(model=MODEL,version=VERSION,mean_kms=centre,sigma_kms=SIGMA_KMS,
        stellar_mean_galactic_kms=[0.,0.,0.],stellar_covariance_kms2=(np.eye(3)*SIGMA_KMS**2).tolist(),
        solar_total_velocity_kms=velocity,
        target=dict(source_id=source_id(target["source_id"]),release=target.get("release"),ref_epoch=target.get("ref_epoch"),
                    ra_deg=ra,dec_deg=dec,l_deg=float(gal.l.deg),b_deg=float(gal.b.deg)),
        units=dict(velocity="km/s",covariance="(km/s)^2",angles="deg"),
        formula="RV_helio = RV_GSR - (U_sun*cos(l)*cos(b)+V_sun*sin(l)*cos(b)+W_sun*sin(b))",
        assumptions=["银河系静止系三维笛卡尔速度的三个分量独立，各服从 N(0,120²) km/s；各向同性",
                     "120 km/s 是每个速度分量的标准差，不是三维速率的标准差或观测测量误差",
                     "仅取视向分量的边缘先验用于缺失 RV；Gaia 自行和距离继续按各自观测抽样",
                     "太阳总速度为当前所选值，作为固定条件；不再次叠加 VLSR",
                     "正式 MC 按每行抽样方向计算先验中心，并使用同一行 RV 计算动力学与动作量"],
        reference_recipe="Eaction_agama.py:40-44 getrv; sigma=120 km/s explicitly specified by user")


def validate_prior(prior,target=None,solar=None):
    if prior.get("model")!=MODEL or prior.get("version")!=VERSION:raise ValueError("未支持的 RV 先验模型或版本")
    if number(prior.get("sigma_kms"))!=SIGMA_KMS:raise ValueError("该 RV 先验固定采用每分量 σ=120 km/s")
    mean=np.asarray(prior.get("stellar_mean_galactic_kms"),dtype=float)
    cov=np.asarray(prior.get("stellar_covariance_kms2"),dtype=float)
    if mean.shape!=(3,) or cov.shape!=(3,3) or not np.array_equal(mean,np.zeros(3)) or not np.array_equal(cov,np.eye(3)*SIGMA_KMS**2):
        raise ValueError("RV 先验要求零均值及各向同性协方差 120² I")
    if target is not None and solar is not None:
        expected=model_for_target(target,solar)
        for key in ("target","solar_total_velocity_kms"):
            if prior.get(key)!=expected[key]:raise ValueError("目标或太阳速度已改变，请重新明确采用当前 RV 先验")
        if not np.isclose(prior.get("mean_kms",np.nan),expected["mean_kms"],rtol=0,atol=1e-10):raise ValueError("RV 先验中心与当前目标/太阳参数不一致")


def adopt_prior(prior):
    validate_prior(prior)
    return dict(value=prior["mean_kms"],error=prior["sigma_kms"],method="distribution_prior",is_prior=True,
        uncertainty_kind="population_prior_dispersion",prior=deepcopy(prior),source="RV distribution prior",
        weighting=None,record_ids=[],records=[],scatter_kms=None,chi2=None,dof=None,reduced_chi2=None,
        assumptions="模型先验：银心三维速度独立且各向同性 N(0,120² I)；该 σ 是族群先验宽度；未采用观测 RV，也不参与观测记录平均。")


def sample_prior(ra,dec,adopted,rng):
    prior=adopted["prior"];validate_prior(prior)
    if number(adopted.get("error"))!=SIGMA_KMS or not np.isclose(adopted.get("value",np.nan),prior["mean_kms"],rtol=0,atol=1e-10):
        raise ValueError("最终 RV 与已采用先验不一致，请重新采用")
    centre=mean_from_icrs(ra,dec,prior["solar_total_velocity_kms"])
    gsr=rng.normal(0.,SIGMA_KMS,len(centre))
    rv=centre+gsr
    return rv,dict(rv_prior_mean=centre,rv_gsr_prior_sample=gsr),dict(model=MODEL,version=VERSION,
        sigma_kms=SIGMA_KMS,uncertainty_kind="population_prior_dispersion",solar_total_velocity_kms=prior["solar_total_velocity_kms"],
        centre_rule="computed from each sampled ICRS direction; no additional RV measurement noise",assumptions=prior["assumptions"])
