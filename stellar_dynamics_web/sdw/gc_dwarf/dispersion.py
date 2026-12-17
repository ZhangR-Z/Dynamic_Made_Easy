"""Local GC 1D dispersions; profile errors select bins, never replace sigma."""
import numpy as np


def shared_factor(x, curve):
    if not np.isfinite(x) or x < 0 or x > 10+1e-9:
        raise ValueError("共享弥散曲线只用于 0≤R/Rh≤10")
    return float(np.exp(np.interp(np.log(max(.1, min(x, 10.))),
                                  np.log(curve["x"]), np.log(curve["f"]))))


def reliable(row):
    sigma = row.get("sigma_kms")
    minus = row.get("err_minus_kms", row.get("err_lo_kms"))
    plus = row.get("err_plus_kms", row.get("err_hi_kms"))
    return (all(v is not None and np.isfinite(v) for v in (sigma, minus, plus)) and
            sigma > 0 and min(minus, plus) >= 0 and max(minus, plus) <= .3*sigma+1e-10)


def _from_profile(rows, x, curve):
    rows = sorted([r for r in rows if reliable(r) and r["R_over_Rh"] > 0], key=lambda r:r["R_over_Rh"])
    if not rows:
        return None
    radii = np.array([r["R_over_Rh"] for r in rows])
    exact = np.flatnonzero(np.isclose(radii, x, rtol=1e-10, atol=1e-12))
    if len(exact):
        chosen = rows[int(exact[0])]
        return dict(sigma_kms=chosen["sigma_kms"], method="measured_bin", quality="measured_profile",
                    anchors=[chosen], radial_factor=1.)
    if len(rows) > 1 and radii[0] < x < radii[-1]:
        high = int(np.searchsorted(radii, x)); pair = rows[high-1:high+1]
        s = float(np.exp(np.interp(np.log(x), np.log(radii[high-1:high+1]),
                                  np.log([r["sigma_kms"] for r in pair]))))
        return dict(sigma_kms=s, method="measured_profile_log_interpolation", quality="measured_profile",
                    anchors=pair, radial_factor=None,
                    note="仅相邻可靠分箱 log(R)–log(σ) 插值；不将剖面误差视为成员散布")
    # Do not extrapolate the empirical template at an anchor outside its domain.
    anchors = [r for r in rows if .1 <= r["R_over_Rh"] <= 10]
    if not anchors:
        return None
    chosen = min(anchors, key=lambda r:abs(np.log(max(x,.1)/r["R_over_Rh"])))
    ratio = shared_factor(x, curve)/shared_factor(chosen["R_over_Rh"], curve)
    return dict(sigma_kms=chosen["sigma_kms"]*ratio, method="measured_anchor_shared_curve",
                quality="empirical_radial_scaling", anchors=[chosen], radial_factor=ratio,
                note="可靠实测点锚定，剖面外/单点采用共享曲线；内区 x<0.1 钳位")


def gc_local_sigma(obj, component, x, profiles, curve):
    result = _from_profile([r for r in profiles if r["component"] == component], x, curve)
    borrowed = None
    if result is None:
        other = "RV" if component == "PM" else "PM"
        result = _from_profile([r for r in profiles if r["component"] == other], x, curve)
        if result:
            borrowed = other
            result.update(quality="estimated_isotropic", borrowed_component=other,
                          note="本分量缺可靠观测，借用另一分量并假设单分量各向同性；"+result.get("note", ""))
    if result is None and obj.get("vvv_sigma") is not None:
        result = dict(sigma_kms=obj["vvv_sigma"]*shared_factor(x, curve),
                      method="small_N_RV_shared_curve", quality="low_confidence_small_N",
                      anchors=[dict(R_over_Rh=1., sigma_kms=obj["vvv_sigma"], n_members=12)],
                      radial_factor=shared_factor(x, curve),
                      note="12 颗候选 RV 扣除测量方差；有效半径未提供，近似以 Rh 锚定。未拟合双星/污染")
    if result is None:
        sigma0 = obj.get("sigma0")
        result = dict(sigma_kms=.8*sigma0*shared_factor(x, curve) if sigma0 and sigma0>0 else None,
                      method="model_0.8_sigma0_shared_curve", quality="low_confidence_model",
                      anchors=[], radial_factor=shared_factor(x, curve), sigma0=sigma0,
                      note="无可用可靠实测锚点；0.8σ₀×共享曲线为经验模型估计，非实测弥散")
    result.update(component=component, r_over_rh=x, inner_template_clamped=bool(x<.1),
                  isotropic=borrowed is not None or result["quality"] in ("low_confidence_small_N", "low_confidence_model"))
    return result
