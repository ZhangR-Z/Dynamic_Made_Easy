"""Independent observable-only candidate calculation. No dynamics imports."""
import hashlib
import numpy as np
import pandas as pd
from . import VERSION
from .catalogue import load_catalogue, extensions
from .geometry import K, spatial_selection, project_systemic_velocity
from .dispersion import gc_local_sigma
from .scores import gaussian_mc_compatibility, interval_mc_fraction, joint_score, valid_values

FIELDS = ("distance", "pmra", "pmdec", "rv")
UNITS = dict(distance="kpc", pmra="mas/yr", pmdec="mas/yr", rv="km/s")


def sample_digest(frame):
    """Hash the actual paired observables, including invalid rows and sample_id."""
    cols = [c for c in ("sample_id",)+FIELDS if c in frame]
    return hashlib.sha256(pd.util.hash_pandas_object(frame[cols], index=False).values.tobytes()).hexdigest()


def _target_summary(values, key, target, distance, rv):
    valid = valid_values(values, positive=key=="distance")
    q = np.percentile(values[valid],[16,50,84]) if valid.any() else [None]*3
    center, error, source = None, None, None
    if key in ("pmra", "pmdec"):
        center, error = target.get(key), target.get(key+"_error")
        source = target.get("release")
    elif key=="rv":
        center, error, source = (rv or {}).get("value"),(rv or {}).get("error"),(rv or {}).get("method")
    else:
        center, source = distance.get("p50"), distance.get("label",distance.get("key"))
        if distance.get("sampling_model")=="normal_distance":
            p=distance["model_parameters"];center,error=p["mean_kpc"],p["sigma_kpc"]
    is_prior=key=="rv" and bool((rv or {}).get("is_prior") or (rv or {}).get("method")=="distribution_prior")
    return dict(observed_center=center, measurement_sigma=None if is_prior else error, prior_sigma=error if is_prior else None,
                value_kind="distribution_prior" if is_prior else "observation_or_user_value", source=source,
                p16=q[0],p50=q[1],p84=q[2],n_valid=int(valid.sum()),n_invalid=int((~valid).sum()),
                quantiles_role="描述 MC；不作为第二次距离约束")


def evaluate(target, samples, *, distance=None, final_rv=None, catalogue=None, branch="adopted"):
    """All spatial candidates, one branch, same sample rows; fractions in [0,1].

    Missing input columns are NaN, not fabricated observations. input_valid is
    deliberately not a cross-dimension filter: a bad distance must not discard
    valid RV and an absent RV must not discard distance or proper motion.
    """
    if not isinstance(target.get("source_id"),str):raise ValueError("Gaia source ID 必须是精确字符串")
    frame = pd.DataFrame(samples)
    if not len(frame):raise ValueError("MC 样本不能为空")
    if "sample_id" not in frame or frame.sample_id.isna().any() or frame.sample_id.duplicated().any():
        raise ValueError("GC/dwarf 需要唯一且非空的 sample_id，不能拼接独立抽样")
    if "source_id" in frame and (not frame.source_id.map(lambda v:isinstance(v,str)).all() or not frame.source_id.eq(target["source_id"]).all()):
        raise ValueError("MC source_id 必须为与目标一致的精确字符串")
    cat = catalogue or load_catalogue()
    distance=distance or {};values={k:pd.to_numeric(frame[k],errors="coerce").to_numpy(dtype=float,na_value=np.nan) if k in frame else np.full(len(frame),np.nan) for k in FIELDS}
    obs={k:_target_summary(values[k], k, target, distance, final_rv) for k in FIELDS}
    details=[]
    for obj in cat["objects"]:
        spatial=spatial_selection(obj,float(target["ra"]),float(target["dec"]))
        if not spatial["passed"]:continue
        special=obj["kind"]=="special"
        projection=None if special else project_systemic_velocity(obj,target["ra"],target["dec"],
                                                                   missing_policy=cat.get("incomplete_perspective_policy","unavailable"))
        dispersions={}
        if obj["kind"]=="gc":
            for component in ("PM","RV"):
                # Spatial floating tolerance may put the ratio infinitesimally above 10.
                dispersions[component]=gc_local_sigma(obj,component,min(10.,spatial["r_over_rh"]),cat["profiles_by_id"][obj["id"]],cat["curve"])
        elif not special:
            dispersions={"PM":obj["dispersion"],"RV":obj["dispersion"]}
        dims,weights={},{}
        for key in FIELDS:
            refkey="pm" if key in ("pmra","pmdec") else key
            symmetric_error = obj.get(key+"_error")
            info=dict(unit=UNITS[key],target=obs[key],structure_center=obj.get(key),
                      structure_error_minus=obj.get(key+"_error_minus",obj.get(key+"_error_lo",symmetric_error)),
                      structure_error_plus=obj.get(key+"_error_plus",obj.get(key+"_error_hi",symmetric_error)),
                      reference=obj["references"].get(refkey),distance_role="reference_only" if special and key=="distance" else "comparison")
            if special and key!="distance":
                lo,hi=obj["special"]["intervals"][key]
                score,w=interval_mc_fraction(values[key],lo,hi)
                info.update(method="Li24_interval_mc",interval=[lo,hi],predicted_center=None,
                            projected_system_error=None,intrinsic_sigma=None,effective_width=None,
                            reference=obj["references"]["selection"])
            else:
                if key=="distance":
                    mean,error=obj["distance"],obj.get("distance_error")
                    intrinsic=None;effective=error
                    info["width_definition"]="结构距离测量误差；非内禀深度；非对称上下误差均值用于本版高斯宽度"
                else:
                    p=projection["components"][key];mean,error=p["mean"],p["error"]
                    component="PM" if key in ("pmra","pmdec") else "RV"
                    sigma=dispersions[component].get("sigma_kms")
                    intrinsic=sigma/(K*obj["distance"]) if sigma is not None and component=="PM" else sigma
                    effective=float(np.hypot(intrinsic,error)) if intrinsic is not None and error is not None else None
                    info["projection_status"]=p["status"]
                    info["dispersion"]=dispersions[component]
                score,w=gaussian_mc_compatibility(values[key],mean,effective,positive=key=="distance")
                if key!="distance" and mean is None:score["status"]=projection["components"][key]["status"]
                info.update(method="gaussian_mc_expectation",predicted_center=mean,projected_system_error=error,
                            intrinsic_sigma=intrinsic,effective_width=effective)
                sigma_target=obs[key]["measurement_sigma"];center_target=obs[key]["observed_center"]
                info["Z"]=(center_target-mean)/np.hypot(sigma_target,effective) if all(v is not None and np.isfinite(v) for v in (mean,effective,sigma_target,center_target)) and np.hypot(sigma_target,effective)>0 else None
            info.update(score);dims[key]=info
            if not (special and key=="distance"):weights[key]=w
        joint=joint_score(weights)
        joint["required_dimensions"]=["pmra","pmdec","rv"] if special else list(FIELDS)
        joint["completeness"]=f"{len(joint['dimensions'])}/{len(joint['required_dimensions'])}"
        notes=list(obj.get("notes",[]))
        for key,info in dims.items():
            if info["status"]!="ok":notes.append(key+": "+info["status"])
            if info.get("projection_status")=="center_mean_incomplete_perspective":notes.append(key+": 未作完整透视修正，采用文献中心均值")
        if obj["kind"]=="gc":notes += [c+": "+d["quality"] for c,d in dispersions.items() if d["quality"]!="measured_profile"]
        elif not special and obj["dispersion"]["quality"]!="measured_intrinsic":notes.append(obj["dispersion"]["quality"])
        details.append(dict(object_id=obj["id"],name=obj["name"],kind=obj["kind"],branch=branch,
            spatial=spatial,dimensions=dims,joint=joint,projection=projection,dispersions=dispersions,
            notes=list(dict.fromkeys(notes)),structure=obj))
    details.sort(key=lambda d:({"gc":0,"dwarf":1,"special":2}[d["kind"]], d["spatial"]["r_over_rh"] if d["spatial"]["r_over_rh"] is not None else d["spatial"]["theta_deg"]))
    rows=[]
    for detail in details:
        row=dict(source_id=target["source_id"],gaia_release=target.get("release"),distance_source=branch,
                 object_id=detail["object_id"],name=detail["name"],kind=detail["kind"],theta_deg=detail["spatial"]["theta_deg"],
                 r_over_rh=detail["spatial"]["r_over_rh"],spatial_method=detail["spatial"]["method"],
                 distance_role="reference_only" if detail["kind"]=="special" else "comparison",
                 method="Li24_interval_mc" if detail["kind"]=="special" else "gaussian_mc_expectation",notes="；".join(detail["notes"]))
        for key,dim in detail["dimensions"].items():
            for field in ("value","n_valid","status","predicted_center","projected_system_error","intrinsic_sigma","effective_width"):
                row[key+"_"+("compatibility" if field=="value" else field)]=dim.get(field)
        rows.append(row)
    return dict(version=VERSION,catalogue_version=cat["version"],target=target,branch=branch,
        sample_digest=sample_digest(frame),n_samples=len(frame),target_summary=obs,details=details,rows=rows,
        input_hashes=cat["input_hashes"],source_zip_sha256=cat.get("source_zip_sha256"),extensions=extensions(),
        distance_adoption=distance,final_rv=final_rv,
        assumptions=["天球位置固定；仅空间初筛，无连续空间权重", "目标误差仅通过同一行观测 MC 传播，不重复加入结构宽度",
                     "金属丰度只展示；相容度不等于成员概率；不在候选间归一化",cat.get("policy_source", "")])
