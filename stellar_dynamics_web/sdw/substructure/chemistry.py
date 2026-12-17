"""Optional chemistry uncertainty, independent of the saved observation draws."""
import numpy as np
import pandas as pd
import io
import hashlib
from ..common import fingerprint
from ..paths import inside_app
from .reference_frame import sha256_file

CHEM_FIELDS=("FeH","AlFe","MgMn","MgFe","MnFe")
CHEMISTRY_VERSION="joint-normal-or-saved-posterior-v1"


def chemistry_key(config):
    config=portable_config(config)
    if config.get("posterior_file"):
        path=inside_app(config["posterior_file"])
        config["posterior_sha256"]=sha256_file(path)
        config.pop("posterior_file")
    return fingerprint(dict(version=CHEMISTRY_VERSION,config=config))


def portable_config(config):
    config=dict(config or {})
    if "posterior_bytes" in config:
        data=config.pop("posterior_bytes")
        config["posterior_sha256"]=hashlib.sha256(data).hexdigest()
    return config


def chemical_samples(sample_ids,config=None):
    config=dict(config or {});ids=list(sample_ids);n=len(ids)
    seed=int(config.get("seed",271828))
    if not 0<=seed<2**32:raise ValueError("化学随机种子必须在 0 至 2^32-1")
    rng=np.random.default_rng(seed)
    frame=pd.DataFrame({"sample_id":ids})
    notes=[];model="missing"
    if config.get("posterior_file") or "posterior_bytes" in config:
        if "posterior_bytes" in config:
            data=io.BytesIO(config["posterior_bytes"])
            posterior=pd.read_parquet(data) if config.get("posterior_format")=="parquet" else pd.read_csv(data)
        else:
            path=inside_app(config["posterior_file"])
            posterior=pd.read_parquet(path) if path.suffix==".parquet" else pd.read_csv(path)
        keys=[k for k in CHEM_FIELDS if k in posterior]
        if not len(posterior) or not keys:raise ValueError("化学后验文件没有可用丰度样本")
        if config.get("posterior_paired",False):
            if "sample_id" not in posterior or posterior.sample_id.isna().any() or posterior.sample_id.duplicated().any():
                raise ValueError("与观测联合的化学后验必须含唯一 sample_id")
            if set(ids)!=set(posterior.sample_id.tolist()):raise ValueError("联合化学后验的 sample_id 与完整观测 MC 不一致")
            frame=frame.merge(posterior[["sample_id",*keys]],on="sample_id",how="left",validate="one_to_one",sort=False)
            notes.append("User-declared chemistry/observation joint posterior paired by exact sample_id; no chemistry resampling")
            model="joint_chemistry_observation_posterior"
        else:
            chosen=rng.integers(0,len(posterior),size=n)
            for k in keys:frame[k]=pd.to_numeric(posterior[k],errors="coerce").to_numpy()[chosen]
            frame["chemical_posterior_row"]=chosen
            notes.append("Joint abundance posterior rows resampled together; chemistry assumed independent of astrometric/distance/RV MC")
            model="empirical_joint_abundance_posterior"
    else:
        values=config.get("measurements",{})
        keys=[k for k in CHEM_FIELDS if values.get(k,{}).get("value") is not None]
        mean=np.array([values[k]["value"] for k in keys],float)
        if not np.isfinite(mean).all():raise ValueError("丰度值必须为有限数值")
        sig=[]
        for k in keys:
            err=values[k].get("error")
            if err is None:
                sig.append(0.);notes.append(k+": fixed abundance; uncertainty not supplied and not propagated")
            elif not np.isfinite(float(err)) or float(err)<0:raise ValueError("丰度误差必须非负或留空")
            else:sig.append(float(err))
        sig=np.array(sig);cov=np.diag(sig**2)
        supplied=config.get("covariance")
        if supplied:
            order=supplied.get("fields",[]);matrix=np.asarray(supplied.get("matrix"),float)
            if len(set(order))!=len(order) or not set(order)<=set(keys) or matrix.shape!=(len(order),len(order)):
                raise ValueError("丰度协方差字段/矩阵维数错误")
            if not np.isfinite(matrix).all() or not np.allclose(matrix,matrix.T,atol=1e-12):raise ValueError("丰度协方差须有限且对称")
            for i,k in enumerate(order):
                for j,q in enumerate(order):cov[keys.index(k),keys.index(q)]=matrix[i,j]
            notes=[s for s in notes if not any(s.startswith(k+":") for k in order)]
            notes.append("Supplied covariance takes precedence over separate errors for its named fields (dex²)")
        else:
            for pair,rho in config.get("correlations",{}).items():
                a,b=pair.split(",")
                if a not in keys or b not in keys:raise ValueError("相关系数包含未输入的丰度")
                if not np.isfinite(rho) or abs(rho)>1:raise ValueError("丰度相关系数必须在 [-1,1]")
                i,j=keys.index(a),keys.index(b);cov[i,j]=cov[j,i]=rho*sig[i]*sig[j]
        if len(keys):
            eig=np.linalg.eigvalsh(cov)
            if eig.min()<-1e-12:raise ValueError("丰度协方差不是半正定矩阵")
            draws=rng.multivariate_normal(mean,cov,size=n,check_valid="raise",tol=1e-12)
            for i,k in enumerate(keys):frame[k]=draws[:,i]
            model="multivariate_normal_with_fixed_missing_errors"
        notes.append("Unspecified cross-covariances between abundances are set to zero; only supplied covariance/correlations are retained")
        notes.append("Chemistry assumed independent of saved astrometric/distance/RV samples unless a paired joint posterior is supplied")
    for k in CHEM_FIELDS:
        if k not in frame:frame[k]=np.nan
        frame[k]=pd.to_numeric(frame[k],errors="coerce")
    if config.get("mgmn_mode")=="derived":
        frame["MgMn"]=frame.MgFe-frame.MnFe
        notes.append("MgMn=MgFe−MnFe per same joint draw; Var(MgMn)=Var(MgFe)+Var(MnFe)−2Cov(MgFe,MnFe)")
    meta=dict(version=CHEMISTRY_VERSION,config=portable_config(config),model=model,seed=seed,source=config.get("source",""),
              chemistry_key=chemistry_key(config),assumptions=notes,
              n_finite={k:int(np.isfinite(frame[k]).sum()) for k in CHEM_FIELDS})
    return frame,meta
