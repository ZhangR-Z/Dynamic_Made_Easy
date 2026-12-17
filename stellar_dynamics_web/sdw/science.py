"""Interface adaptation of the two MC script bodies, with one shared input matrix.

Original algorithms: cal_xyz, cal_uvw, cal_vRvphivrvtheta and cal_rapoper_agama
are imported unchanged. No batch script is imported or executed at import time.
See docs/ADAPTATION.md for every intentional difference.
"""
from .paths import PROJECT
from .fields import DYNAMICS, ACTIONS
import hashlib
import sys
import numpy as np
import agama

if str(PROJECT / "codeparts") not in sys.path:
    sys.path.insert(0,str(PROJECT / "codeparts"))
from cal_xyz import cal_xyz
from cal_uvw import cal_uvw
from cal_vRvphivrvtheta import cal_vRvphivrvtheta
from cal_rapoper_agama import cal_rapoper_agama


def phase_space(samples, solar):
    n = len(samples["sample_id"])
    pv = np.full((n,6),np.nan)
    good = samples["input_valid"]
    x,y,z = cal_xyz(dsun0=samples["distance"][good],gl0=samples["l"][good],gb0=samples["b"][good],
                    d0=solar["R0"],z0=solar["z0"],j=1)
    # Original cal_uvw checks `gsr is not None`; False does not disable solar motion.
    u,v,w = cal_uvw(model="pmradec",vrad=samples["rv"][good],ra=samples["ra"][good],dec=samples["dec"][good],
                    pmra=samples["pmra"][good],pmdec=samples["pmdec"][good],distance=samples["distance"][good],gsr=None)
    pv[good] = np.column_stack([x,y,z,u+solar["U"],v+solar["V"],w+solar["W"]])
    pv.setflags(write=False)
    return pv


def matrix_digest(pv):
    return hashlib.sha256(np.ascontiguousarray(pv,dtype="<f8").tobytes()).hexdigest()


def dynamics(pv,pot,settings):
    n = len(pv)
    out = {k:np.full(n,np.nan) for k in DYNAMICS+["integration_time"]}
    reasons = np.full(n,"invalid_input",dtype=object)
    finite = np.isfinite(pv).all(axis=1)
    ix = np.flatnonzero(finite)
    if not len(ix):
        return out,reasons
    x,y,z,u,v,w = pv[ix].T
    for k,val in zip(["x","y","z","vx","vy","vz"],[x,y,z,u,v,w]):
        out[k][ix] = val
    out["R"][ix] = np.hypot(x,y)
    out["rgc"][ix] = np.sqrt(x*x+y*y+z*z)
    vR,vphi = cal_vRvphivrvtheta(xgc=x,ygc=y,zgc=z,vxgc=u,vygc=v,vzgc=w,vrvtheta=False)
    out["vR"][ix],out["vPhi"][ix] = vR,vphi
    E = np.asarray(pot.potential(pv[ix,:3]))+.5*np.sum(pv[ix,3:]**2,axis=1)
    out["E"][ix],out["jphi"][ix] = E,-(x*v-y*u)
    bound = ix[np.isfinite(E) & (E<0)]
    reasons[ix] = "unbound_E_ge_0_or_invalid_energy; orbit_and_circularity_undefined"
    if not len(bound):
        return out,reasons
    energy = out["E"][bound]
    lmax = np.abs(2*np.pi*np.asarray(pot.Rcirc(E=energy))**2/np.asarray(pot.Tcirc(energy)))
    out["circ"][bound] = np.divide(out["jphi"][bound],lmax,out=np.full(len(bound),np.nan),where=lmax>0)
    # Match the original period-clock clamp for weakly bound orbits only.
    e_clock = np.minimum(energy,-100.) if settings["clock"]=="legacy_clipped" else energy
    times = np.asarray(pot.Tcirc(e_clock))*settings["periods"]
    capped = times > settings["max_time"]
    times = np.minimum(times,settings["max_time"])
    out["integration_time"][bound] = times
    reasons[bound] = np.where(capped,"integration_time_capped; finite_interval_extrema","ok")
    usable = np.isfinite(times) & (times>0)
    reasons[bound[~usable]] = "invalid_integration_time"
    ids = bound[usable]
    if not len(ids):
        return out,reasons

    def store(i,orb):
        values = np.asarray(cal_rapoper_agama(orb),dtype=float)
        if not np.isfinite(values).all() or (values<0).any():
            raise ValueError("轨道极值无效")
        rper,rapo,rmin,rmax,zmax = values
        for key,val in zip(["rperi","rapo","Rmin","Rmax","zmax"],values):
            out[key][i] = val
        if rper+rapo>0:
            out["ec"][i] = (rapo-rper)/(rapo+rper)
            out["a"][i] = (rapo+rper)/2
    kwargs = dict(potential=pot,dtype=object,accuracy=settings["accuracy"],method="dop853",verbose=False)
    try:
        orbits = agama.orbit(ic=pv[ids],time=out["integration_time"][ids],**kwargs)
        for i,orb in zip(ids,np.atleast_1d(orbits)):
            try:
                store(i,orb)
            except Exception as exc:
                reasons[i] = f"orbit_extrema_failed: {exc}"
    except Exception:
        # A bad sample cannot discard the rest of the batch.
        for i in ids:
            try:
                store(i,agama.orbit(ic=pv[i],time=float(out["integration_time"][i]),**kwargs))
            except Exception as exc:
                reasons[i] = f"orbit_failed: {type(exc).__name__}: {exc}"
    return out,reasons


def actions(pv,finder,energy):
    n = len(pv)
    out = {k:np.full(n,np.nan) for k in ACTIONS}
    reasons = np.full(n,"unbound_or_invalid_input",dtype=object)
    ids = np.flatnonzero(np.isfinite(pv).all(axis=1) & np.isfinite(energy) & (energy<0))
    if not len(ids):
        return out,reasons
    try:
        vals = np.atleast_2d(finder(pv[ids]))
    except Exception:
        vals = np.full((len(ids),3),np.nan)
        for j,i in enumerate(ids):
            try:
                vals[j] = finder(pv[i])
            except Exception as exc:
                reasons[i] = f"action_failed: {exc}"
    valid = np.isfinite(vals).all(axis=1) & (vals[:,:2]>=0).all(axis=1)
    for j,key in enumerate(ACTIONS):
        out[key][ids[valid]] = vals[valid,j]
    reasons[ids[valid]] = "ok"
    reasons[ids[~valid]] = "action_undefined_or_nonfinite"
    return out,reasons


def compute_shared(samples,pot,finder,solar,settings,progress=None):
    pv = phase_space(samples,solar)
    digest = matrix_digest(pv)
    n = len(pv)
    merged = dict(samples)
    fields = DYNAMICS+ACTIONS+["integration_time"]
    for key in fields:
        merged[key] = np.full(n,np.nan)
    for key in ["dynamics_reason","action_reason"]:
        merged[key] = np.full(n,"pending",dtype=object)
    size = int(settings.get("chunk_size",64))
    for start in range(0,n,size):
        stop = min(start+size,n)
        block = pv[start:stop]
        dyn,bad_dyn = dynamics(block,pot,settings)
        act,bad_act = actions(block,finder,dyn["E"])
        for key,val in {**dyn,**act}.items():
            merged[key][start:stop] = val
        merged["dynamics_reason"][start:stop] = bad_dyn
        merged["action_reason"][start:stop] = bad_act
        if progress:
            progress(stop,n)
    if matrix_digest(pv)!=digest:
        raise RuntimeError("输入矩阵被修改；无法保证两个计算入口对应")
    merged["input_sha256"] = np.array([matrix_digest(row[None,:]) for row in pv])
    merged["dyn_input_sha256"] = merged["input_sha256"].copy()
    merged["action_input_sha256"] = merged["input_sha256"].copy()
    merged["dynamics_valid"] = np.column_stack([np.isfinite(merged[k]) for k in DYNAMICS]).all(axis=1)
    merged["action_valid"] = np.isfinite(merged["jr"]) & np.isfinite(merged["jz"])
    merged["valid"] = merged["input_valid"] & merged["dynamics_valid"] & merged["action_valid"]
    return merged,{"shared_phase_space_sha256":digest,"sample_count":n,"same_inputs_verified":True,
                   "invalid_inputs":int((~merged["input_valid"]).sum()),
                   "invalid_dynamics":int((~merged["dynamics_valid"]).sum()),
                   "invalid_actions":int((~merged["action_valid"]).sum())}
