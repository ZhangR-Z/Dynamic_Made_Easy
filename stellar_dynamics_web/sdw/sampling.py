from .fields import ASTROMETRY
from .common import number
from .distances import parallax_grid, sample_quantiles
from .distance_models import sample_custom
from .rv_prior import sample_prior
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u


def covariance(target, missing_correlations="error", names=None):
    names=ASTROMETRY if names is None else list(names)
    errors = []
    for key in names:
        err = number(target.get(key+"_error"))
        if err is None or err <= 0:
            raise ValueError(f"{key}_error 缺失或不为正；请补充有依据的误差，不能默认为零")
        errors.append(err)
    corr = np.eye(len(names))
    missing = []
    for i, a in enumerate(names):
        for j in range(i+1, len(names)):
            key = f"{a}_{names[j]}_corr"
            value = number(target.get(key))
            if value is None:
                missing.append(key)
                if missing_correlations == "independent":
                    value = 0.
                else:
                    raise ValueError(f"缺少相关系数 {key}；可明确选择缺失项独立近似")
            if abs(value) > 1:
                raise ValueError(f"相关系数越界：{key}")
            corr[i,j] = corr[j,i] = value
    cov = corr*np.outer(errors, errors)
    eigen = np.linalg.eigvalsh(cov)
    if eigen.min() < -max(np.diag(cov))*1e-10:
        raise ValueError("Gaia 协方差非半正定；不自动修正数据")
    return cov, missing


def generate_samples(target, distance, rv, n=10000, seed=42, missing_correlations="error"):
    if not isinstance(n, int) or not 1 <= n <= 100000:
        raise ValueError("MC 次数须在 1 至 100000")
    for key in ["ra", "dec", "pmra", "pmdec"]:
        if number(target.get(key)) is None:
            raise ValueError(f"缺少必要天体测量输入 {key}")
    if not (-90 <= float(target["dec"]) <= 90 and 0 <= float(target["ra"]) < 360):
        raise ValueError("目标坐标越界")
    if number(rv.get("value")) is None or number(rv.get("error")) is None or rv["error"] <= 0:
        raise ValueError("最终 RV 及正的测量误差为必要输入")
    rng = np.random.default_rng(seed)
    # External distances do not require a Gaia parallax or its error. Use the 4D marginal.
    external = distance["key"] != "gaia_zpc"
    distance_fields={}
    if external:
        cov, missing = covariance(target, missing_correlations,names=["ra","dec","pmra","pmdec"])
    else:
        cov, missing = covariance(target, missing_correlations)
    means = np.array([0., 0., 0., float(target["pmra"]), float(target["pmdec"])])
    meta = {"rng": "numpy.random.Generator / PCG64", "seed": seed, "missing_correlations": missing,
            "covariance_order": ["delta_alpha_star_mas", "delta_delta_mas", "parallax_mas", "pmra_masyr", "pmdec_masyr"],
            "covariance": cov.tolist(), "distance_sampling": distance["sampling"]}
    if external:
        idx = [0,1,3,4]
        draws4 = rng.multivariate_normal(means[idx], cov, size=n, check_valid="raise")
        meta["covariance_order"]=["delta_alpha_star_mas","delta_delta_mas","pmra_masyr","pmdec_masyr"]
        draws = np.full((n,5), np.nan)
        draws[:,idx] = draws4
        if distance["key"]=="custom" and distance.get("sampling_model"):
            distance_fields,custom_meta=sample_custom(distance,rng,n)
            d=distance_fields["distance"]
            meta["custom_distance_model"]=custom_meta
        else:
            d = sample_quantiles(distance, rng, n)
        meta["joint_assumption"] = "外部距离与 Gaia 4D 边缘天体测量独立；视差未被用作额外约束"
    else:
        zpc = distance["zero_point"]
        p = zpc["corrected_parallax_mas"]
        means[2] = p
        inference = distance["inference"]
        if inference == "edsd":
            # Only for explicitly labelled, previously saved configurations.
            grid, cdf = parallax_grid(p, zpc["parallax_error_mas"], distance["prior_length_kpc"])
            d = np.interp(rng.random(n), cdf, grid)
            true_p = 1/d
            idx = [0,1,3,4]
            gain = cov[idx,2]/cov[2,2]
            conditional_cov = cov[np.ix_(idx,idx)] - np.outer(cov[idx,2], cov[2,idx])/cov[2,2]
            conditional_mean = means[idx] + (true_p-p)[:,None]*gain
            draws = np.empty((n,5))
            draws[:,idx] = conditional_mean + rng.multivariate_normal(np.zeros(4), conditional_cov, n, check_valid="raise")
            draws[:,2] = true_p
            meta["joint_assumption"] = "先抽 p(r|ϖcorr)，再以 ϖtrue=1/r 对其余 4D 高斯条件抽样；位置/自行平坦先验"
        elif inference in {"inverse_mc", "inverse_high_snr"}:
            if p <= 0:
                raise ValueError("校正后视差≤0，不适用直接倒数距离")
            if inference == "inverse_high_snr" and p/zpc["parallax_error_mas"] < 10:
                raise ValueError("旧版高 S/N 倒数配置要求 S/N≥10")
            draws = rng.multivariate_normal(means, cov, n, check_valid="raise")
            d = np.divide(1., draws[:,2], out=np.full(n,np.nan), where=draws[:,2]>0)
            meta["joint_assumption"] = "5D 联合高斯视差抽样；非正视差不取倒数，保留失败行"
            meta["nonpositive_parallax_samples"] = int((draws[:,2] <= 0).sum())
            meta["distance_preview_used_as_constraint"] = False
        else:
            raise ValueError(f"未知 Gaia 距离方法：{inference}")
    cosdec = np.cos(np.deg2rad(float(target["dec"])))
    if abs(cosdec) < 1e-7:
        raise ValueError("近天极：当前切平面线性 RA 传播不适用")
    ra = (float(target["ra"]) + draws[:,0]/(3.6e6*cosdec)) % 360
    dec = float(target["dec"]) + draws[:,1]/3.6e6
    rv_fields={}
    if rv.get("method")=="distribution_prior":
        rv_draw,rv_fields,rv_meta=sample_prior(ra,dec,rv,rng)
        meta["rv_prior"]=rv_meta
    else:
        rv_draw = rng.normal(rv["value"], rv["error"], n)
    valid = np.isfinite(d) & (d>0) & (np.abs(dec)<=90) & np.isfinite(draws[:,[0,1,3,4]]).all(axis=1)
    l, b = np.full(n,np.nan), np.full(n,np.nan)
    c = SkyCoord(ra=ra[valid]*u.deg, dec=dec[valid]*u.deg, frame="icrs").galactic
    l[valid], b[valid] = c.l.deg, c.b.deg
    reasons = np.where(valid, "ok", "invalid_distance_or_coordinates")
    if distance_fields:
        reasons=np.where(distance_fields["distance_sample_reason"]!="ok",distance_fields["distance_sample_reason"],reasons)
    if not external:
        reasons = np.where(draws[:,2] <= 0, "nonpositive_parallax", reasons)
    out = {"sample_id": np.arange(n,dtype=np.int64), "ra":ra, "dec":dec,
           "delta_ra_star":draws[:,0], "delta_dec":draws[:,1], "distance":d,
           "pmra":draws[:,3], "pmdec":draws[:,4], "rv":rv_draw, "l":l, "b":b,
           "input_valid":valid, "input_reason":reasons}
    if not external:
        out["parallax_corrected_sample"] = draws[:,2]
        out["parallax_sample"] = draws[:,2] + distance["zero_point"]["zero_point_mas"]
    out.update(distance_fields)
    out.update(rv_fields)
    return out, meta
