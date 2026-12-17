"""Adapter for existing MC, plus explicit partial-observable draws without RV.

This module shares the project's covariance and distance sampling functions.
It does not invent an RV, call dynamics, or feed a prior back into the app.
"""
import numpy as np
import pandas as pd
from ..common import number


def draw_observations(target, distance, final_rv=None, *, n=10000, seed=42, missing_correlations="error"):
    from ..sampling import generate_samples, covariance
    from ..distances import sample_quantiles
    from ..distance_models import sample_custom
    if final_rv and all(number(target.get(k)) is not None for k in ("pmra","pmdec")):
        values, meta = generate_samples(target,distance,final_rv,n,seed,missing_correlations)
        frame=pd.DataFrame(values)
        frame["source_id"]=target["source_id"];frame["distance_source"]=distance["key"]
        return frame,meta
    if not isinstance(n,int) or not 1<=n<=100000:raise ValueError("MC 次数须在 1 至 100000")
    external=distance["key"]!="gaia_zpc"
    names=[]
    means=[]
    for key in ("ra","dec","parallax","pmra","pmdec"):
        if key=="parallax" and external:continue
        if key in ("ra","dec"):
            if number(target.get(key+"_error")) is None:continue
            names.append(key);means.append(0.)
        elif key=="parallax":
            if distance.get("inference") not in ("inverse_mc","inverse_high_snr"):
                raise ValueError("独立观测入口仅支持当前 Gaia 校正视差联合高斯倒数法；旧后验配置请读取原 MC")
            names.append(key);means.append(distance["zero_point"]["corrected_parallax_mas"])
        elif number(target.get(key)) is not None:
            names.append(key);means.append(float(target[key]))
    rng=np.random.default_rng(seed)
    cov,missing=covariance(target,missing_correlations,names=names)
    draws=rng.multivariate_normal(means,cov,n,check_valid="raise") if names else np.empty((n,0))
    fields={key:draws[:,i] for i,key in enumerate(names)}
    extras={};custom=None
    if external:
        if distance["key"]=="custom" and distance.get("sampling_model"):
            extras,custom=sample_custom(distance,rng,n);d=extras["distance"]
        else:d=sample_quantiles(distance,rng,n)
    else:
        p=fields["parallax"];d=np.divide(1.,p,out=np.full(n,np.nan),where=p>0)
        extras["parallax_corrected_sample"]=p
        extras["parallax_sample"]=p+distance["zero_point"]["zero_point_mas"]
    values=dict(sample_id=np.arange(n,dtype=np.int64),distance=d,
                pmra=fields.get("pmra",np.full(n,np.nan)),pmdec=fields.get("pmdec",np.full(n,np.nan)),
                rv=np.full(n,np.nan),ra=np.full(n,float(target["ra"])),dec=np.full(n,float(target["dec"])))
    if final_rv:
        if final_rv.get("method")=="distribution_prior":
            from ..rv_prior import sample_prior
            values["rv"],rvfields,rvmeta=sample_prior(values["ra"],values["dec"],final_rv,rng)
            extras.update(rvfields)
        else:values["rv"]=rng.normal(final_rv["value"],final_rv["error"],n)
    values.update(extras)
    values["source_id"]=np.full(n,target["source_id"],dtype=object)
    values["distance_source"]=np.full(n,distance["key"],dtype=object)
    meta=dict(seed=seed,n_samples=n,rng="numpy.random.Generator / PCG64",covariance=cov.tolist(),
        covariance_order=names,missing_correlations=missing,distance_sampling=distance["sampling"],
        distance_independent_of_astrometry=external,spatial_coordinates="fixed target ICRS coordinate",
        missing_dimensions=[k for k in ("pmra","pmdec","rv") if not np.isfinite(values[k]).any()],
        note="直接复用 covariance / sample_custom / sample_quantiles；无 RV 时不生成 RV；不运行 AGAMA")
    if custom is not None:meta["custom_distance_model"]=custom
    return pd.DataFrame(values),meta
