"""Algebraic selection fields from the saved reference phase-space rows.

This layer never changes the reference integration profile or its cache files.
Definitions belong in the criterion logic hash, so formula edits invalidate
decisions without re-integrating or re-sampling the observations.
"""
import numpy as np
import pandas as pd
from ..common import number

DERIVED_VERSION="substructure-selection-features-v3"
VLSR_FIELDS = {"v_lsr2_zhang2024", "v_lsr_zhang2024"}
VPHI_FORMULA = "(x*vy-y*vx)/hypot(x,y)"
VPHI_FRAME = "right-handed Galactocentric; prograde vphi<0"
DERIVED_FIELDS={
    "abs_jphi":dict(version=DERIVED_VERSION,unit="kpc km/s",inputs=["jphi"],
        formula="abs(jphi)",frame="jphi=-Lz_native; prograde jphi>0"),
    "vphi":dict(version=DERIVED_VERSION,unit="km/s",inputs=["x","y","vx","vy"],
        formula=VPHI_FORMULA,frame=VPHI_FRAME),
    "abs_vphi":dict(version=DERIVED_VERSION,unit="km/s",inputs=["x","y","vx","vy"],
        formula=f"abs({VPHI_FORMULA})",frame=VPHI_FRAME),
    "v_xz_zhang2024":dict(version=DERIVED_VERSION,unit="km/s",inputs=["vx","vz"],formula="hypot(vx,vz)"),
    "v_lsr2_zhang2024":dict(version=DERIVED_VERSION,unit="(km/s)^2",inputs=["vx","vy","vz"],
        formula="vx**2+(vy-V_LSR)**2+vz**2",parameter="toomre_vlsr_kms"),
    "v_lsr_zhang2024":dict(version=DERIVED_VERSION,unit="km/s",inputs=["vx","vy","vz"],
        formula="sqrt(vx**2+(vy-V_LSR)**2+vz**2)",parameter="toomre_vlsr_kms"),
}
DERIVED_UNITS={k:v["unit"] for k,v in DERIVED_FIELDS.items()}


def required_definitions(fields):
    return {k:DERIVED_FIELDS[k] for k in sorted(set(fields)&set(DERIVED_FIELDS))}


def evaluation_vlsr(metadata):
    if "toomre_vlsr_kms" in metadata:
        return number(metadata["toomre_vlsr_kms"])
    # Older evaluations recorded the fixed center in their derived-field definitions.
    definitions = [metadata.get("derived_feature_definitions", {})]
    definitions.extend(branch.get("evaluation", {}).get("derived_feature_definitions", {})
                       for branch in metadata.get("branches", {}).values())
    return next((fields["v_lsr_zhang2024"]["center_kms"] for fields in definitions
                 if "center_kms" in fields.get("v_lsr_zhang2024", {})), None)


def with_derived_features(features, *, vlsr=None):
    frame=features.copy();n=len(frame)
    def values(key):
        return pd.to_numeric(frame[key],errors="coerce").to_numpy(float) if key in frame else np.full(n,np.nan)
    x,y,vx,vy,vz=[values(k) for k in ("x","y","vx","vy","vz")]
    radius=np.hypot(x,y)
    lz_native = x * vy - y * vx
    if "jphi" not in frame:
        frame["jphi"] = -lz_native
    frame["abs_jphi"] = np.abs(values("jphi"))
    frame["vphi"] = np.divide(lz_native, radius, out=np.full(n,np.nan), where=np.isfinite(radius)&(radius>0))
    frame["abs_vphi"] = np.abs(frame["vphi"])
    frame["v_xz_zhang2024"]=np.hypot(vx,vz)
    relative_vy = vy - (np.nan if vlsr is None else vlsr)
    frame["v_lsr2_zhang2024"] = vx**2 + relative_vy**2 + vz**2
    frame["v_lsr_zhang2024"] = np.hypot(np.hypot(vx, relative_vy), vz)
    return frame
