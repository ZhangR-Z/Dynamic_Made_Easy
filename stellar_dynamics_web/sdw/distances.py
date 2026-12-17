from .common import number, source_id
from .catalogs import TapClient, ESA, AIP, CatalogError, vizier_query
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import ndtri

DR4_MODEL = "https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html"
GAIA_PREVIEW_SAMPLES = 1000


def zero_point(target):
    raw, err = number(target.get("parallax")), number(target.get("parallax_error"))
    base = {"raw_parallax_mas": raw, "parallax_error_mas": err,
            "sign_convention": "parallax_corrected = raw_parallax - zero_point；仅应用一次",
            "systematic_error": "零点作为固定校正；未传播其系统误差"}
    if target["release"] == "DR4":
        value = number(target.get("tentative_parallax_bias"))
        base.update(method="Gaia DR4 tentative_parallax_bias / Lindegren et al. 2026",
                    version="Gaia DR4 Documentation 1.0", reference=DR4_MODEL,
                    applicability="仅限 DR4 非空官方字段；近似校正，须关注 DR4 known issues")
        if value is None:
            return {**base, "status": "unavailable", "reason": "DR4 未提供有效 tentative_parallax_bias；不套用 EDR3 方法"}
    elif target["release"] in {"DR3", "EDR3"}:
        base.update(method="Lindegren et al. 2021 / gaiadr3_zeropoint (复用 RPE_thin_disk 的包)",
                    version="本地 zero_point；完整版本记于运行元数据",
                    reference="https://gitlab.com/icc-ub/public/gaiadr3_zeropoint",
                    applicability="5p/6p；6<G<21；5p:1.1<nu_eff<1.9；6p:1.24<pseudocolour<1.72")
        g = number(target.get("phot_g_mean_mag"))
        solved = number(target.get("astrometric_params_solved"))
        nu, pc, lat = [number(target.get(k)) for k in ["nu_eff_used_in_astrometry", "pseudocolour", "ecl_lat"]]
        if not (g is not None and 6 < g < 21 and lat is not None and solved in {31, 95}):
            return {**base, "status": "unavailable", "reason": "零点校正输入缺失或超出 G/解类型有效范围"}
        if (solved == 31 and not (nu is not None and 1.1 < nu < 1.9)) or (solved == 95 and not (pc is not None and 1.24 < pc < 1.72)):
            return {**base, "status": "unavailable", "reason": "零点校正颜色超出有效范围"}
        try:
            from zero_point import zpt
            zpt.load_tables()
            value = float(zpt.get_zpt(g, nu if nu is not None else np.nan,
                                      pc if pc is not None else np.nan, lat, int(solved), _warnings=False))
        except Exception as exc:
            return {**base, "status": "unavailable", "reason": str(exc)}
        if not np.isfinite(value):
            return {**base, "status": "unavailable", "reason": "校正函数返回非有限值"}
    else:
        return {**base, "status": "version_unsupported", "reason": "未验证该版本的校正"}
    if raw is None or err is None or err <= 0:
        return {**base, "status": "unavailable", "reason": "视差或正的视差误差缺失"}
    return {**base, "status": "ok", "zero_point_mas": value, "corrected_parallax_mas": raw-value}


def parallax_grid(parallax, error, prior_length=1.35):
    """Numerical 1D EDSD posterior, density in r, not log r. Valid for negative parallaxes."""
    if not np.isfinite([parallax, error, prior_length]).all() or error <= 0 or prior_length <= 0:
        raise ValueError("视差误差与 EDSD 先验尺度必须为正")
    upper = max(100., 40*prior_length)
    grids = [np.geomspace(1e-7, upper, 24000)]
    if parallax > 0 and parallax/error > 3:
        # Resolve even extremely high-S/N stars; a single coarse log grid is insufficient.
        p = parallax + np.linspace(-12, 12, 10001) * error
        grids.append(1/p[p > 0])
    r = np.unique(np.concatenate(grids))
    logp = 2*np.log(r) - r/prior_length - .5*((parallax-1/r)/error)**2
    density = np.exp(logp-logp.max())
    cdf = cumulative_trapezoid(density, r, initial=0)
    if cdf[-1] <= 0 or density[-1] > density.max()*1e-7:
        raise ValueError("距离后验未被当前积分范围包围；请调整先验或使用外部距离")
    cdf /= cdf[-1]
    keep = np.r_[True, np.diff(cdf)>0]
    return r[keep], cdf[keep]


def gaia_distance(target, *, preview_seed=42):
    """Preview the inverse of 1,000 corrected-parallax draws, without a prior.

    The preview quantiles never become a second distance likelihood. The full
    scientific run draws the joint astrometry and inverts its own parallax row.
    """
    zpc = zero_point(target)
    result = {"key": "gaia_zpc", "label": "Gaia parallax + 零点校正", "release": target["release"],
              "table": target["table"], "unit": "kpc", "zero_point": zpc,
              "inference": "inverse_mc", "match": target.get("match_method"),
              "sampling": "联合高斯视差抽样后逐行取倒数；非正视差保留为失败，不重抽",
              "preview_n_samples": GAIA_PREVIEW_SAMPLES, "preview_seed": int(preview_seed),
              "preview_rng": "numpy.random.Generator / PCG64",
              "assumptions": ["零点固定且只减一次，未传播零点系统误差",
                              "距离预览为 1000 次高斯视差抽样的倒数分位数，无距离先验",
                              "正式 MC 直接使用同一行联合天体测量的视差倒数，不按预览误差二次抽样"]}
    if zpc["status"] != "ok":
        return {**result, "status": zpc["status"], "reason": zpc["reason"]}
    p, e = zpc["corrected_parallax_mas"], zpc["parallax_error_mas"]
    result["signal_to_noise"] = p/e
    if p <= 0:
        return {**result, "status": "unavailable", "reason": "校正后视差≤0，不适用直接倒数距离；请选用外部目录或自定义距离"}
    draws = np.random.default_rng(preview_seed).normal(p, e, GAIA_PREVIEW_SAMPLES)
    valid = np.isfinite(draws) & (draws > 0)
    n_valid = int(valid.sum())
    result.update(preview_n_valid=n_valid, preview_n_failed=GAIA_PREVIEW_SAMPLES-n_valid,
                  preview_parallax_quantiles_mas=dict(zip(["p16", "p50", "p84"], np.percentile(draws, [16, 50, 84]))))
    if n_valid == 0:
        return {**result, "status": "unavailable", "reason": "1000 次预览中没有正视差样本，无法给出倒数距离"}
    q16, med, q84 = np.percentile(1/draws[valid], [16, 50, 84])
    result["preview_interval_scope"] = "仅正视差样本的距离分位数；非正样本不重抽，单独统计"
    warnings = []
    if p/e < 10:
        warnings.append("校正视差 S/N<10，直接倒数可能偏斜且有长尾；本结果不是距离后验")
    if n_valid < GAIA_PREVIEW_SAMPLES:
        warnings.append(f"预览中 {GAIA_PREVIEW_SAMPLES-n_valid}/1000 次视差非正；距离区间只统计正视差样本")
    return {**result, "status": "ok", "p16": q16, "p50": med, "p84": q84,
            "error_minus": med-q16, "error_plus": q84-med, "warnings": warnings}


def quantile_distance(key, label, low, med, high, **meta):
    low, med, high = map(number, [low, med, high])
    if any(v is None for v in [low, med, high]) or not 0 < low < med < high:
        return dict(key=key, label=label, status="invalid_data", reason="需要 0<P16<P50<P84", **meta)
    return dict(key=key, label=label, status="ok", p16=low, p50=med, p84=high,
                error_minus=med-low, error_plus=high-med, unit="kpc",
                sampling="以 P16/P50/P84 校准的分段 lognormal 分位函数；保留非对称性，仅为后验近似",
                assumptions=["外部距离与 Gaia 位置、自行采用边缘独立近似；未再使用视差约束距离",
                             "公开接口仅返回有限分位数，未获得逐星完整后验样本"], **meta)


def sample_quantiles(distance, rng, n):
    low, med, high = [float(distance[k]) for k in ["p16", "p50", "p84"]]
    z = rng.normal(size=n)
    z84 = ndtri(.84)
    scale = np.where(z < 0, np.log(med/low)/z84, np.log(high/med)/z84)
    return med*np.exp(z*scale)


def custom_distance(median, error_minus, error_plus=None):
    if error_plus is None:
        error_plus = error_minus
    if not np.isfinite([median, error_minus, error_plus]).all() or median <= 0 or min(error_minus, error_plus) <= 0:
        raise ValueError("自定义距离及两侧误差必须为正且有限；固定距离请使用明确的样本输入接口")
    if error_minus >= median:
        raise ValueError("下侧误差必须小于距离，保证 P16>0")
    return quantile_distance("custom", "用户自定义", median-error_minus, median, median+error_plus,
                             release="用户提供", table=None, match="用户指定")


def external_distances(edr3_sid, bj_type="geometric", refresh=False, clients=None, position_target=None):
    """Independent failures. Same linked EDR3 identity for both catalogs; no averaging."""
    sid = source_id(edr3_sid)
    injected=clients is not None
    clients = clients or {"bj": TapClient(ESA, refresh), "sh": TapClient(AIP, refresh,timeout=12)}
    out = []
    position_cache={}
    def cds_by_id(table):
        if not position_cache:
            if position_target is not None:
                from .rv import propagated_position
                coord=propagated_position(position_target,2016.)
                ra,dec=coord.ra.deg,coord.dec.deg
                provenance={"method":"采用已确认关联目标的位置，自行传播到 J2016；忽略透视加速度，Source ID 仍精确过滤",
                            "target_source_id":position_target["source_id"],"linked_edr3_id":sid,"ra":ra,"dec":dec,"epoch":2016.}
            else:
                provenance=clients["bj"].query(f"SELECT source_id,ra,dec FROM gaiadr3.gaia_source WHERE source_id={sid}")
                if len(provenance["rows"])!=1:
                    raise CatalogError("无法取得已确认 EDR3 关联的目录坐标","match_required")
                pos=provenance["rows"][0]
                ra,dec=float(pos["ra"]),float(pos["dec"])
            position_cache.update(ra=ra,dec=dec,provenance=provenance)
        ra,dec=position_cache["ra"],position_cache["dec"]
        res=vizier_query(table,{"-c":f"{ra:.12f}{dec:+.12f}","-c.eq":"ICRS","-c.rs":"3","Source":sid},refresh)
        res["position_query"]=position_cache["provenance"]
        return res
    if bj_type not in {"geometric", "photogeometric", "both"}:
        raise ValueError("BJ 类型必须为 geometric、photogeometric 或 both")
    bj_types = ["geometric", "photogeometric"] if bj_type == "both" else [bj_type]
    def bj_fields(kind, cds=False):
        if cds:
            field = "rgeo" if kind == "geometric" else "rpgeo"
            return ["b_"+field, field, "B_"+field]
        suffix = "geo" if kind == "geometric" else "photogeo"
        return ["r_"+p+"_"+suffix for p in ["lo", "med", "hi"]]
    try:
        table = "external.gaiaedr3_distance"
        cds = False
        try:
            schema = clients["bj"].schema(table)
            if not any({"source_id", *bj_fields(kind)} <= schema.keys() for kind in bj_types):
                raise CatalogError("BJ 字段已变化", "schema_changed")
            # Both distance estimates belong to the same catalogue row.
            res = clients["bj"].query(f"SELECT * FROM {table} WHERE source_id={sid}")
        except CatalogError as exc:
            if injected:
                raise
            table = "I/352/gedr3dis"
            res = cds_by_id(table)
            schema = res["schema"]
            cds = True
            res["esa_status"] = {"status":getattr(exc,"status","request_failed"),"reason":str(exc),"fallback":"同一 BJ2021 版本的 CDS 官方镜像"}
        if len(res["rows"]) > 1:
            raise CatalogError("同 ID 返回多个 BJ 结果，拒绝任意取首条", "ambiguous")
        if res["rows"]:
            r = res["rows"][0]
            if str(r.get("source_id",r.get("Source"))) != sid:
                raise CatalogError("BJ2021 返回 Source ID 不一致", "ambiguous")
        for kind in bj_types:
            key = "bj2021_geo" if kind == "geometric" else "bj2021_photogeo"
            label = "Bailer-Jones 2021 "+kind
            if not res["rows"]:
                out.append(dict(key=key,label=label,status="no_match",catalog_type=kind,query=res))
                continue
            try:
                columns = bj_fields(kind,cds)
                if not {"Source" if cds else "source_id", *columns} <= schema.keys():
                    raise CatalogError("BJ2021 "+kind+" 字段缺失", "schema_changed")
                if cds and any(schema[c].get("unit") != "pc" for c in columns):
                    raise CatalogError("CDS BJ2021 距离单位不是 pc", "schema_changed")
                values = [number(r.get(c)) for c in columns]
                out.append(quantile_distance(key,label,*[x/1000 if x is not None else None for x in values],
                                            release="BJ2021 / Gaia EDR3",table=table,catalog_type=kind,
                                            linked_source_id=sid,match="已确认 EDR3 ID 精确关联",raw=r,query=res))
            except Exception as exc:
                out.append(dict(key=key,label=label,status=getattr(exc,"status","request_failed"),
                                catalog_type=kind,reason=str(exc),raw=r,query=res))
    except Exception as exc:
        for kind in bj_types:
            out.append(dict(key="bj2021_geo" if kind=="geometric" else "bj2021_photogeo",label="Bailer-Jones 2021 "+kind,
                            catalog_type=kind,status=getattr(exc,"status","request_failed"),reason=str(exc)))
    try:
        table = "gaiaedr3_contrib.starhorse"
        aip_failure=None
        try:
            schema = clients["sh"].schema(table)
            if not {"source_id", "dist16", "dist50", "dist84"} <= schema.keys():
                raise CatalogError("StarHorse2021 字段不兼容", "schema_changed")
            res = clients["sh"].query(f"SELECT * FROM {table} WHERE source_id={sid}")
        except CatalogError as exc:
            if injected:
                raise
            aip_failure=str(exc)
            table="I/354/starhorse2021"
            res=cds_by_id(table)
            res["aip_status"]={"status":"request_failed","reason":aip_failure,"fallback":"相同 StarHorse2021 版本的 CDS 官方镜像"}
            if res["rows"] and not {"Source","dist16","dist50","dist84"}<=res["schema"].keys():
                raise CatalogError("CDS StarHorse2021 字段不兼容","schema_changed")
        if len(res["rows"]) > 1:
            raise CatalogError("StarHorse 同 ID 多个候选", "ambiguous")
        if not res["rows"]:
            out.append(dict(key="starhorse", label="StarHorse2021", status="no_match", query=res))
        else:
            r = res["rows"][0]
            if str(r.get("source_id",r.get("Source")))!=sid:
                raise CatalogError("StarHorse 返回的 Source 与已确认 ID 不一致","ambiguous")
            out.append(quantile_distance("starhorse", "StarHorse2021 (Anders et al. 2022)",
                                        *[r.get("dist"+p) for p in ["16", "50", "84"]],
                                        release="StarHorse2021 / Gaia EDR3 / v.12", table=table, linked_source_id=sid,
                                        match="已确认 EDR3 ID 精确关联", raw=r, query=res,
                                        quality={k: r.get(k) for k in ["sh_outflag", "sh_photoflag", "fidelity", "bp_rp_excess_corr","FlagOut","FlagPhoto","BP/RPCorr"]}))
    except Exception as exc:
        out.append(dict(key="starhorse", label="StarHorse2021", status=getattr(exc, "status", "request_failed"), reason=str(exc)))
    return out
