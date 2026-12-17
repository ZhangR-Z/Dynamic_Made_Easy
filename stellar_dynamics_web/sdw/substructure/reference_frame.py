"""Adapt saved joint samples to an explicit, immutable reference configuration.

No observation sampling and no catalogue access take place in this module.
The legacy coordinate/numerical method is deliberately kept in sdw.science.
"""
from pathlib import Path
import hashlib
from math import isclose, ulp
import numpy as np
import pandas as pd
from ..common import fingerprint,original_hashes
from ..paths import APP

PROFILE_VERSION="mcmillan17-li24-project-v1"
FRAME_VERSION="native-cross-reflect-x-v1-sgr-vasiliev21"
REFERENCE_LABEL="Criteria evaluated in the unified McMillan2017 reference configuration"
OBSERVABLES=("ra","dec","distance","pmra","pmdec","rv")
SOLAR=dict(R0=8.2,z0=.0208,U=11.1,V=245.04,W=7.25,vlsr=232.8,Vpec=12.24)
INTEGRATION=dict(periods=10.,accuracy=1e-8,max_time=20.,clock="legacy_clipped",chunk_size=64)
UNITS={**{k:"kpc km/s" for k in ("Lx","Ly","Lz","L_perp","Jr","Jphi","Jz","Lx_native","Ly_native","Lz_native","Ly_limberg","Lz_limberg","Jphi_limberg")},
       "E":"(km/s)^2","E5":"10^5 (km/s)^2","ecc":"1","eta":"1","action_ratio":"1",
       "z":"kpc","r_peri":"kpc","r_apo":"kpc","z_max":"kpc","B_sgr":"deg","inclination_limberg":"deg",
       "FeH":"dex","AlFe":"dex","MgMn":"dex"}


def sha256_file(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def engine_identity():
    from ..storage import dependency_versions
    deps=dependency_versions()
    return dict(application_hashes={k:sha256_file(APP/k) for k in ("sdw/science.py","sdw/potentials.py","sdw/fields.py")},
                original_code_hashes=original_hashes(),
                dependencies={k:deps[k] for k in ("python","numpy","scipy","astropy","agama")})


def reference_profile():
    from ..potentials import model_spec
    spec=model_spec("McMillan2017")
    return dict(profile_version=PROFILE_VERSION,frame_version=FRAME_VERSION,potential=spec,
        solar=dict(SOLAR),integration=dict(INTEGRATION),engine=engine_identity(),units=UNITS,
        energy_zero="Phi(infinity)=0; unshifted Agama McMillan17.ini potential; specific E=Phi+v²/2",
        coordinates=dict(input="ICRS at saved observation epoch; pmra=dRA/dt*cos(dec)",
            native="right-handed; Sun=(-R0,0,z0), X toward centre, Y rotation, Z north; native prograde Lz<0",
            canonical="r'=M r, v'=M v, M=diag(-1,1,1); L'=det(M) M (r×v)=(Lx_native,-Ly_native,-Lz_native); prograde Lz>0",
            limberg="full native r×v vector, right-handed with prograde Lz<0; Jphi_limberg=Lz_native; theta=acos(Lz_native/|L_native|)",
            circularity="eta=Lz_prograde/abs(Lcirc(E)); reuse verified science.circ, never Lz/|L|",
            sgr="Li24 → Cunningham2023 §II.1 → Vasiliev2021; right-handed heliocentric Sagittarius; Euler angles 183.75,76.54,194.111534 deg (Galactic input)"),
        numerical_notes=["Fixed potential and Sun; no uncertainty resampling.",
            "Same sdw.science phase_space/compute_shared as main calculation; z0/R0 position tilt is retained, legacy velocity transform has no matching tilt.",
            "dop853 adaptive integration; finite-interval extrema from original cal_rapoper_agama; time capped at 20 kpc/(km/s).",
            "Unified project reference conditions, not strict numerical replication of all cited papers."])


def same_analysis_profile(config,metadata,reference):
    """Require physical settings AND numerical implementation provenance, not names."""
    failures=[];pot=config.get("potential",{});want=reference["potential"]
    for k in ("ini_text","sha256","units"):
        if pot.get(k)!=want.get(k):failures.append("potential."+k)
    solar = config.get("solar") or {}
    for k in ("R0", "z0", "U", "V", "W"):
        actual = solar.get(k)
        expected = reference["solar"][k]
        # V_LSR + Vpec can differ from the stored reference V by one ULP.
        if not isinstance(actual, (int, float)) or not isclose(actual, expected, rel_tol=0.0, abs_tol=ulp(expected)):
            failures.append("solar." + k)
    for k,v in reference["integration"].items():
        if config.get("integration",{}).get(k)!=v:failures.append("integration."+k)
    identity=reference["engine"]
    for group in ("application_hashes","original_code_hashes","dependencies"):
        for k,v in identity[group].items():
            if metadata.get(group,{}).get(k)!=v:failures.append(group+"."+k)
    # Legacy main runs carry the same energy zero/coordinate method through
    # exactly matching engine hashes; imported named profiles alone cannot pass.
    return not failures,failures


def observation_frame(frame,n_requested=None):
    """Stable row identity; never sort independent columns or discard failed draws."""
    frame=frame.copy();notes=[]
    if "rv" not in frame and "radial_velocity" in frame:frame["rv"]=frame["radial_velocity"]
    if "sample_id" not in frame:
        frame["sample_id"]=np.arange(len(frame),dtype=np.int64)
        notes.append("sample_id created from row order in this single joint table; separate-array pairing is not inferred")
    if frame.sample_id.isna().any() or frame.sample_id.duplicated().any():raise ValueError("MC 文件必须具有不缺失且唯一的 sample_id")
    missing=[k for k in OBSERVABLES if k not in frame]
    if missing:raise ValueError("缺少参考配置重算所需的逐次观测量："+", ".join(missing))
    n=int(n_requested or len(frame))
    if len(frame)>n:raise ValueError("MC 行数大于声明的 N_requested")
    if len(frame)<n:
        # Only recover known zero-based identities; otherwise there is no honest
        # way to guess which draws are missing from an arbitrary external file.
        ids=pd.to_numeric(frame.sample_id,errors="coerce").to_numpy(float)
        if not (np.isfinite(ids).all() and (ids==np.floor(ids)).all() and (ids>=0).all() and (ids<n).all()):
            raise ValueError("缺失样本且无法还原其 sample_id；请提供完整联合 MC 表")
        frame=frame.set_index("sample_id").reindex(np.arange(n)).rename_axis("sample_id").reset_index()
        notes.append("Missing saved draws restored as unresolved rows; denominator retains N_requested")
    out=frame[["sample_id",*OBSERVABLES]].copy()
    for k in OBSERVABLES:out[k]=pd.to_numeric(out[k],errors="coerce").astype(float)
    good=np.isfinite(out[list(OBSERVABLES)].to_numpy()).all(axis=1)&(out.distance.to_numpy()>0)&(np.abs(out.dec.to_numpy())<=90)
    if "input_valid" in frame:good&=frame.input_valid.fillna(False).to_numpy(bool)
    out["input_valid"]=good
    out["input_reason"]=np.where(good,"ok","invalid_or_missing_saved_observations")
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    out["l"]=np.nan;out["b"]=np.nan
    if good.any():
        sky=SkyCoord(ra=out.loc[good,"ra"].to_numpy()*u.deg,dec=out.loc[good,"dec"].to_numpy()*u.deg,frame="icrs").galactic
        out.loc[good,"l"]=sky.l.deg;out.loc[good,"b"]=sky.b.deg
    if "source_id" in frame:
        present=frame.source_id.dropna()
        if not present.map(lambda x:isinstance(x,str)).all():raise ValueError("source_id 必须保留为字符串")
        out["source_id"]=frame.source_id.to_numpy()
    return out,notes


def observation_digest(frame):
    # Hash identities separately from binary float64 so integer/string IDs never
    # pass through a float. Normalize non-finite float payloads for stable hashes.
    ids=[dict(type=type(v).__name__,value=str(v)) for v in frame.sample_id.tolist()]
    a=frame[list(OBSERVABLES)].to_numpy(dtype="<f8",copy=True);a[~np.isfinite(a)]=np.nan
    h=hashlib.sha256(fingerprint(ids).encode());h.update(a.tobytes())
    h.update(frame.input_valid.to_numpy(dtype=np.uint8).tobytes())
    return h.hexdigest()


def angular_momenta(position,velocity):
    native=np.cross(np.asarray(position,float),np.asarray(velocity,float))
    M=np.diag([-1.,1.,1.])
    canonical=np.cross(np.asarray(position,float)@M,np.asarray(velocity,float)@M)
    if not np.allclose(canonical,native*np.array([1.,-1.,-1.]),equal_nan=True):
        raise RuntimeError("完整角动量向量转换检查失败")
    return native,canonical


def sgr_latitude(l,b):
    # Independent formula from published Euler rotation, as in the official Gala
    # SagittariusVasiliev21 transform. Gala is not a new dependency.
    from astropy.coordinates.matrix_utilities import rotation_matrix
    import astropy.units as u
    R=np.diag([1.,-1.,-1.])@rotation_matrix(194.111534*u.deg,"z")@rotation_matrix(76.54*u.deg,"x")@rotation_matrix(183.75*u.deg,"z")
    lr,br=np.deg2rad(l),np.deg2rad(b)
    xyz=np.column_stack([np.cos(br)*np.cos(lr),np.cos(br)*np.sin(lr),np.sin(br)])
    return np.rad2deg(np.arcsin(np.clip((xyz@R.T)[:,2],-1,1)))


def adapt_features(computed):
    frame=pd.DataFrame(computed).copy();n=len(frame)
    required=("x","y","z","vx","vy","vz","E","jphi","circ","jr","jz","ec","rperi","rapo")
    for k in required:
        if k not in frame:frame[k]=np.nan
    native,canonical=angular_momenta(frame[["x","y","z"]],frame[["vx","vy","vz"]])
    for j,k in enumerate(("Lx","Ly","Lz")):
        frame[k+"_native"]=native[:,j];frame[k]=canonical[:,j]
    good=np.isfinite(frame.Lz)&np.isfinite(frame.jphi)
    consistent=np.ones(n,dtype=bool)
    consistent[good]=np.isclose(frame.loc[good,"Lz"],frame.loc[good,"jphi"],rtol=1e-9,atol=1e-8)
    if not consistent.all():raise ValueError("保存的 jphi 与同行 r×v 不一致；不能验证联合 MC 或符号约定")
    frame["L_perp"]=np.hypot(frame.Lx,frame.Ly)
    frame["Jr"]=frame.jr;frame["Jz"]=frame.jz;frame["Jphi"]=frame.Lz
    frame["Jphi_limberg"]=frame.Lz_native;frame["Lz_limberg"]=frame.Lz_native;frame["Ly_limberg"]=frame.Ly_native
    L=np.linalg.norm(native,axis=1)
    cos=np.divide(native[:,2],L,out=np.full(n,np.nan),where=L>0)
    frame["inclination_limberg"]=np.rad2deg(np.arccos(np.clip(cos,-1,1)))
    den=frame.Jr.to_numpy()+np.abs(frame.Jphi_limberg.to_numpy())+frame.Jz.to_numpy()
    frame["action_ratio"]=np.divide((frame.Jz-frame.Jr).to_numpy(),den,out=np.full(n,np.nan),where=den>0)
    frame["eta"]=frame.circ;frame["ecc"]=frame.ec;frame["r_peri"]=frame.rperi;frame["r_apo"]=frame.rapo
    frame["E5"]=frame.E/100000
    frame["z_max"]=frame["zmax"] if "zmax" in frame else np.nan
    frame["B_sgr"]=sgr_latitude(frame.l.to_numpy(),frame.b.to_numpy())
    frame["abs_Lz"]=np.abs(frame.Lz);frame["abs_z"]=np.abs(frame.z);frame["abs_B_sgr"]=np.abs(frame.B_sgr)
    frame["angular_frame_verified"]=consistent
    return frame
