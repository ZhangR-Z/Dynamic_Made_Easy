from .paths import RUNTIME
from .common import number, fingerprint, source_id, utcnow
from .catalogs import TapClient, ESA, NOIRLAB, CatalogError, parse_response, vizier_query
from .rv_snr import spectral_snr
import io
import zipfile
import time
import uuid
from datetime import datetime,timezone
import requests
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.utils import iers
from astropy import units as u
from concurrent.futures import ThreadPoolExecutor, as_completed

iers.conf.auto_download = False
SURVEYS = ["Gaia", "LAMOST", "GALAH", "APOGEE", "DESI"]
RV_QUALITY_RULES = {
    "Gaia": (
        "主表要求 `rv_invalid_reason` 为 0 或未提供。DR4 多历元要求单分量产品的 "
        "`rv_validity_flag` 为真。DR3 多历元默认通过。"
    ),
    "LAMOST": (
        "LRS 要求恒星分类、有效 RV 和正误差。MRS 要求有效 RV 和正误差，"
        "同一曝光的 B/R 产品 RV 及误差一致，且 `rv_br_flag`、`bad_b`、`bad_r`、"
        "`fibermask` 均为 0。MRS 单次曝光还须有有效的 `LMJM`。"
    ),
    "GALAH": (
        "要求 `Flagsp=0`。若 RV 补充表给出 `f_RVgalah` 为 2 或 4"
        "（Gaia DR2 替代值或无值），该记录未通过。"
    ),
    "APOGEE": "要求 `starflag=0`。",
    "DESI": "要求 `rvs_warn=0`。",
    "用户自定义": "输入的 RV 有限且误差为正。",
}
RV_ADOPTION_ASSUMPTIONS = (
    "误差相互独立且不考虑巡天项目间系统差；均值不自动等同于系统速度；"
    "较大速度弥散或χ² 可能来自双星/变星/零点偏移/较差数据质量等因素"
)
EXTRA_PROVIDERS = {}
TIME_FORMATS = {"mjd":"MJD（例：60310.000000）", "jd":"JD（例：2460310.500000）",
                "isot":"ISO，T 分隔（例：2024-01-01T00:00:00）", "iso":"ISO，空格分隔（例：2024-01-01 00:00:00）"}
TIME_SCALES = {"utc":"UTC（协调世界时，常用）", "tai":"TAI（国际原子时）", "tt":"TT（地球时）",
               "tdb":"TDB（太阳系质心动力学时）", "tcb":"TCB（太阳系质心坐标时）"}


def time_example(fmt="mjd", scale="utc"):
    """One fixed physical instant, expressed in the chosen format and scale."""
    if fmt not in TIME_FORMATS or scale not in TIME_SCALES:
        raise ValueError("未支持的时间格式或尺度")
    t = getattr(Time("2024-01-01T00:00:00", format="isot", scale="utc"), scale)
    return f"{getattr(t,fmt):.9f}" if fmt in {"mjd","jd"} else str(getattr(t,fmt))


def register_provider(name,query):
    """Extension contract: callable(target, linked_sid, radius, refresh) -> source result.

    Register only an implemented provider with tested catalog units and matching.
    """
    if name in SURVEYS or name in EXTRA_PROVIDERS or not callable(query):
        raise ValueError("数据源名称重复或查询接口无效")
    EXTRA_PROVIDERS[name]=query
    SURVEYS.append(name)


def yes(value):
    return value is True or str(value).lower() in {"true", "1", "t"}


def normalize_time(value=None, fmt="mjd", scale="utc", reference="observer", precision="曝光中点"):
    result = dict(time_raw=value, time_format=fmt, time_scale=scale, time_reference=reference,
                  time_precision=precision, time_mjd_utc=None, time_plot_group=None, time_plot_value=None)
    if value is None or value == "":
        return {**result, "time_note": "未提供时间，RV 仍可采用"}
    if reference in {"barycentric", "heliocentric"}:
        if fmt == "jd" and scale.lower() in {"tcb", "tdb"}:
            return {**result, "time_plot_group": ("BJD " if reference=="barycentric" else "HJD ")+scale.upper(),
                    "time_plot_value": float(value), "time_note": "保留参考位置；未转换到观测者 MJD UTC，缺少可靠的光行时转换条件"}
        return {**result, "time_note": "HJD/BJD 缺少可靠的参考位置/时间尺度转换条件，未纳入共同时间轴"}
    if not scale or scale == "unknown":
        return {**result, "time_note": "目录未明确时间尺度；保留原始时间，不混入 UTC"}
    try:
        t = Time(value if fmt in {"iso", "isot"} else float(value), format=fmt, scale=scale.lower())
        return {**result, "time_mjd_utc": float(t.utc.mjd), "time_plot_group": "MJD UTC",
                "time_plot_value": float(t.utc.mjd), "time_note": "Astropy Time 转换；"+precision}
    except Exception as exc:
        raise ValueError(f"观测时间无效：{exc}") from exc


def record(survey, release, obj, obs, value, error, *, kind="visit", family=None, quality=None,
           quality_ok=True, match=None, confirmed=True, time_info=None, raw=None, source=None, component="single"):
    obj, obs = str(obj or ""), str(obs or "")
    key = fingerprint([survey, release, obj, obs, kind, component, raw if not obs else None])[:20]
    result={"record_id": key, "survey": survey, "release": release, "object_id": obj,
            "observation_id": obs, "rv": number(value), "rv_error": number(error), "unit": "km/s",
            "record_type": kind, "component": component, "family": family or f"{survey}:{release}:{obj}",
            "quality": quality or {}, "quality_ok": bool(quality_ok), "match": match or {},
            "match_confirmed": confirmed, "source": source, "raw": raw or {},
            **(time_info or normalize_time())}
    result.update(spectral_snr(result))
    return result


def gaia_main(target):
    if number(target.get("radial_velocity")) is None:
        return []
    kind = "systemic" if yes(target.get("has_systemic_rv")) else "combined"
    return [record("Gaia", target["release"], target["source_id"], "main", target["radial_velocity"],
                   target.get("radial_velocity_error"), kind=kind,
                   quality={k:target.get(k) for k in ["rv_nb_transits", "rv_invalid_reason", "rv_assumed_sb2", "radial_velocity_origin"]},
                   quality_ok=number(target.get("rv_invalid_reason"), 0)==0,
                   match={"method":"同版本 source_id"}, raw=target.get("raw", target), source=target["table"])]


def gaia_epochs(target, refresh=False):
    records, products, statuses = [], [], []
    if target["release"] == "EDR3":
        return {"records": [], "status": "no_public_epochs", "reason": "EDR3 未发布 RV 逐历元产品"}
    if target["release"] == "DR3":
        client = TapClient(ESA, refresh)
        table = "gaiadr3.vari_epoch_radial_velocity"
        try:
            client.schema(table)
            res = client.query(f"SELECT * FROM {table} WHERE source_id={source_id(target['source_id'])}")
        except CatalogError as exc:
            return {"records": [], "status": exc.status, "reason": str(exc)}
        for row in res["rows"]:
            times = row.get("rv_time", [])
            values = row.get("radial_velocity", [])
            errors = row.get("radial_velocity_error", [])
            if not isinstance(values, list):
                values, errors, times = [values], [errors], [times]
            for i, val in enumerate(values):
                t = times[i] if isinstance(times,list) and i < len(times) else None
                err = errors[i] if isinstance(errors,list) and i < len(errors) else None
                info = normalize_time(number(t)+2455197.5 if number(t) is not None else None,
                                      "jd", "tcb", "barycentric")
                info.update(time_raw=t, time_format="BJD-2455197.5")
                records.append(record("Gaia", "DR3", target["source_id"], f"vari_epoch:{i}", val, err,
                                      time_info=info, raw=row, source=table, match={"method":"source_id"}))
        return {"records":records, "status":"ok" if records else "no_public_epochs", "query":res,
                "reason":"DR3 仅变量星子集有公开 epoch RV；未伪造其余目标逐历元数据"}
    # DR4: official DataLink, not a fictional TAP epoch table.
    for product, component in [("EPOCH_PARAMETERS_RVS_SINGLE", "single"), ("EPOCH_PARAMETERS_RVS_DOUBLE", "double")]:
        params = {"RETRIEVAL_TYPE":product, "ID":source_id(target["source_id"]), "RELEASE":"Gaia DR4",
                  "FORMAT":"VOTABLE", "DATA_STRUCTURE":"DATAMODEL_GAIA", "LINKING_PARAMETER":"SOURCE_ID"}
        try:
            digest = fingerprint(params)
            rawfile = RUNTIME/"cache"/(digest+".datalink")
            endpoint="https://gea.esac.esa.int/data-server/data"
            cached=not refresh and rawfile.is_file() and 0<rawfile.stat().st_size<=100_000_000 and 0<=time.time()-rawfile.stat().st_mtime<86400
            if cached:
                raw=rawfile.read_bytes()
                product_url=requests.Request("GET",endpoint,params=params).prepare().url
                queried_at=datetime.fromtimestamp(rawfile.stat().st_mtime,timezone.utc).isoformat()
            else:
                response = requests.get(endpoint, params=params, timeout=(8,45))
                if response.status_code in {204,404} or (response.status_code==200 and not response.content.strip()):
                    statuses.append({"product":product,"status":"no_public_epochs","cache_used":False})
                    continue
                response.raise_for_status()
                raw=response.content
                product_url=response.url
                queried_at=utcnow()
            if len(raw)>100_000_000:
                raise CatalogError("单目标 DataLink 响应超过 100 MB","response_too_large")
            parts = []
            if zipfile.is_zipfile(io.BytesIO(raw)):
                with zipfile.ZipFile(io.BytesIO(raw)) as z:
                    for entry in z.infolist():
                        if entry.file_size > 100_000_000:
                            raise CatalogError("单个 DataLink 产品超过 100 MB")
                        if not entry.is_dir():
                            parts.extend(parse_response(z.read(entry)))
            else:
                parts = parse_response(raw)
            for row in parts:
                if row.get("source_id") is None or source_id(row["source_id"])!=params["ID"]:
                    raise CatalogError("RVS 产品的 source_id 与请求目标不一致","ambiguous")
                if isinstance(row.get("radial_velocity"),list):
                    raise CatalogError("DataLink 返回未支持的数组布局；未错误展开","schema_changed")
            # Never replace a successful response with an HTML/error payload.
            if not cached:
                temporary=rawfile.with_name(rawfile.name+"."+uuid.uuid4().hex+".tmp")
                try:
                    temporary.write_bytes(raw)
                    temporary.replace(rawfile)
                finally:
                    temporary.unlink(missing_ok=True)
            products.append({"product":product,"url":product_url,"queried_at":queried_at,"cache_used":cached,
                             "query_time_origin":"缓存文件修改时间" if cached else "HTTP 请求完成时间","rows":parts,"raw_file":str(rawfile)})
            for row in parts:
                # The published DATAMODEL_GAIA representation has scalar rows per transit.
                obs = row.get("transit_id")
                t = number(row.get("obs_time_rv"))
                info = normalize_time(t+2455197.5 if t is not None else None,"jd","tcb","barycentric")
                info.update(time_raw=t,time_format="BJD-2455197.5",time_precision="RVS CCD 平均中点")
                components = [("single","radial_velocity","radial_velocity_error")] if component=="single" else [
                    ("primary","radial_velocity_primary","radial_velocity_primary_error"),
                    ("secondary","radial_velocity_secondary","radial_velocity_secondary_error")]
                for comp,v,e in components:
                    if number(row.get(v)) is not None:
                        records.append(record("Gaia","DR4",target["source_id"],obs,row[v],row.get(e),
                                              quality={k:row.get(k) for k in ["rv_validity_flag","rv_invalid_reason"]},
                                              quality_ok=yes(row.get("rv_validity_flag")) and component=="single",
                                              time_info=info,raw=row,source=product,component=comp,
                                              match={"method":"官方 DR4 DataLink / source_id"}))
            statuses.append({"product":product,"status":"ok" if parts else "no_public_epochs","cache_used":cached})
        except Exception as exc:
            statuses.append({"product":product,"status":getattr(exc,"status","request_failed"),"reason":str(exc)})
    failed=any(s["status"] not in {"ok","no_public_epochs"} for s in statuses)
    return {"records":records,"status":("partial" if failed else "ok") if records else ("request_failed" if failed else "no_public_epochs"),
            "products":products,"product_status":statuses,
            "reason":"保留全部公开产品；空 radial_velocity 的元数据行保留在原产品中"}


def propagated_position(target, epoch):
    c = SkyCoord(ra=float(target["ra"])*u.deg,dec=float(target["dec"])*u.deg,
                 pm_ra_cosdec=float(target["pmra"])*u.mas/u.yr,pm_dec=float(target["pmdec"])*u.mas/u.yr,
                 obstime=Time(float(target["ref_epoch"]),format="jyear",scale="tcb"))
    return c.apply_space_motion(new_obstime=Time(epoch,format="jyear",scale="tcb"))


def choose_column(schema, *names, required=True):
    for name in names:
        if name in schema:
            return name
    if required:
        raise CatalogError(f"未找到已支持字段 {names}","schema_changed")
    return None


def vizier_rv(survey, target, linked_sid=None, radius=2., refresh=False):
    if survey == "LAMOST":
        table, release = "V/164/stellar5", "DR5 AFGK stellar parameters (CDS V/164/stellar5)"
        c0 = propagated_position(target,2000.)
        c1 = SkyCoord(float(target["ra"])*u.deg,float(target["dec"])*u.deg)
        separation = c0.separation(c1).arcsec
        res=vizier_query(table,{"-c":f"{c0.ra.deg:.12f}{c0.dec.deg:+.12f}","-c.eq":"ICRS","-c.rs":str(radius+separation)},refresh)
        if not res["rows"]:
            return {"status":"no_match","records":[],"query":res}
        schema=res["schema"]
        ra = choose_column(schema,"RAJ2000","RAdeg","RA_ICRS")
        dec = choose_column(schema,"DEJ2000","DEdeg","DE_ICRS")
        v = choose_column(schema,"HRV","RV")
        e = choose_column(schema,"e_HRV","e_RV")
        obs = choose_column(schema,"ObsID","obsid")
        obj = choose_column(schema,"LAMOST","Designation","Target",required=False)
        # LAMOST positions have J2000 frame but no unique astrometric epoch. Query both
        # propagated J2000 and native Gaia positions; user must confirm candidates.
    else:
        table, release = "J/MNRAS/506/150/spect", "DR3 allspec v2"
        if linked_sid is None:
            raise CatalogError("GALAH 需要先确认 EDR3 关联","match_required")
        res=vizier_query(table,{"GaiaEDR3":source_id(linked_sid)},refresh)
        if not res["rows"]:
            return {"status":"no_match","records":[],"query":res}
        schema=res["schema"]
        v, e = choose_column(schema,"RVgalah"), choose_column(schema,"e_RVgalah")
        obs, obj = choose_column(schema,"GALAH"), choose_column(schema,"2MASS",required=False)
        gid = choose_column(schema,"GaiaEDR3")
        if any(str(row.get(gid))!=str(linked_sid) for row in res["rows"]):
            raise CatalogError("GALAH 返回的 Gaia ID 与请求不一致","ambiguous")
    records = []
    for row in res["rows"]:
        if survey == "LAMOST":
            match = {"method":"坐标候选；考虑自行传播覆盖的搜索区间，目录观测历元未明确，须人工确认",
                     "separation_from_j2000_arcsec":float(c0.separation(SkyCoord(float(row[ra])*u.deg,float(row[dec])*u.deg)).arcsec),
                     "radius_arcsec":radius,"ambiguity":"可能含邻星，未自动认为同一目标"}
            tm = normalize_time(row.get("MJD"),"mjd","unknown",precision="目录 MJD 日编号；未提供时刻/时间尺度")
            flags = {k:row.get(k) for k in ["Class","SubClass","snrg","snrr"] if k in row}
        else:
            match = {"method":"目录自带 Gaia EDR3 ID 精确关联","linked_source_id":linked_sid}
            tm = normalize_time(row.get("MJD"),"mjd","unknown")
            flags = {k:row.get(k) for k in ["Flagsp","redflag","flagRepeat"] if k in row}
        records.append(record(survey,release,row.get(obj) if obj else row[obs],row[obs],row.get(v),row.get(e),
                              quality=flags,quality_ok=(survey=="LAMOST" or number(row.get("Flagsp"),1)==0),
                              confirmed=(survey!="LAMOST"),match=match,time_info=tm,raw=row,source=table))
    time_products=[]
    if survey=="GALAH" and records:
        # Allspec contains no observing-time column. The RV VAC has HJD and local
        # MJD plus the actual adopted-method flag. These are related products of
        # the same spectrum, never extra independent RV records.
        def enrich(r):
            try:
                vac=vizier_query("J/MNRAS/506/150/rv",{"GALAH":r["observation_id"]},refresh)
                if len(vac["rows"])!=1:
                    return {"observation_id":r["observation_id"],"status":"ambiguous_or_no_match","query":vac}
                row=vac["rows"][0]
                if str(row.get("GALAH"))!=r["observation_id"]:
                    raise CatalogError("GALAH VAC observation ID 不一致","ambiguous")
                # The VAC supplies both HJD and an uncorrected observatory MJD.
                # Its scale is not stated; retain it pending explicit confirmation.
                tm=normalize_time(row.get("MJDlocal"),"mjd","unknown",precision="曝光中点；时间尺度未确认") if number(row.get("MJDlocal")) is not None else normalize_time(row.get("HJD"),"jd","unknown","heliocentric")
                r.update(tm)
                flag=number(row.get("f_RVgalah"))
                r["quality"]["use_rv_flag"]=flag
                r["related_products"]={"rv_vac":row,"relation":"同一光谱的替代 RV 产品，不是独立观测"}
                r["rv_convention"]="rv_obst 可能含重力红移校正；方法见 use_rv_flag。巡天间平均未补偿定义/零点差。"
                if flag in {2,4}:
                    r["quality_ok"]=False
                    r["independence_eligible"]=False
                    r["independence_note"]="GALAH best RV 来自 Gaia DR2 或无值，不能与 Gaia 产品默认视为独立"
                return {"observation_id":r["observation_id"],"status":"ok","query":vac}
            except Exception as exc:
                return {"observation_id":r["observation_id"],"status":getattr(exc,"status","request_failed"),"reason":str(exc)}
        with ThreadPoolExecutor(max_workers=3) as pool:
            time_products=list(pool.map(enrich,records))
    return {"status":"ok" if records else "no_match","records":records,"query":res,"related_time_products":time_products,
            "reason":"仅覆盖所注明的公开发布版本；不声称包括巡天的全部发布版本"}


def apogee_rv(target, radius=2., refresh=False):
    c = propagated_position(target,2000.)
    # all visits for all candidates, no TOP 1; cone also spans plausible positional epoch.
    native = SkyCoord(float(target["ra"])*u.deg,float(target["dec"])*u.deg)
    rad = radius+c.separation(native).arcsec
    query = ("SELECT v.apogee_id,v.visit_id,v.jd,v.vhelio,v.vrelerr,v.ra,v.dec,v.starflag,v.snr,v.telescope "
             "FROM apogeeVisit AS v JOIN dbo.fGetNearbyApogeeStarEq(" 
             f"{c.ra.deg:.12f},{c.dec.deg:.12f},{rad/60:.12f}) AS n ON v.apogee_id=n.apogee_id")
    response = requests.get("https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch",
                            params={"cmd":query,"format":"csv"},timeout=(8,45))
    response.raise_for_status()
    rows = parse_response(response.content)
    query_meta = {"endpoint":response.url,"query":query,"queried_at":utcnow(),"rows":rows}
    records = []
    for r in rows:
        records.append(record("APOGEE","DR17",r.get("apogee_id"),r.get("visit_id"),r.get("vhelio"),r.get("vrelerr"),
                              quality={"starflag":r.get("starflag")},quality_ok=number(r.get("starflag"),-1)==0,
                              confirmed=False,match={"method":"SDSS 天区候选；须确认 APOGEE object ID",
                              "separation_j2000_arcsec":float(c.separation(SkyCoord(float(r["ra"])*u.deg,float(r["dec"])*u.deg)).arcsec),
                              "epoch_note":"位置 epoch 未明确；检索覆盖 J2000 至 Gaia epoch 自行位移"},
                              time_info=normalize_time(r.get("jd"),"jd","utc",precision="visit 目录 JD；由 FITS DATE-OBS 的 UTC 日期计算"),raw=r,
                              source="SDSS DR17 apogeeVisit；VHELIO 实为 barycentric RV"))
    return {"status":"ok" if records else "no_match","records":records,"query":query_meta,
            "reason":"逐 visit VHELIO + VRELERR、SNR、测站；JD 按 SDSS 管线 DATE-OBS 的 UTC 约定处理；不把合并 RV 加入平均"}


def desi_rv(target, linked_sid=None, radius=2., refresh=False):
    client = TapClient(NOIRLAB,refresh)
    table = "desi_dr1.mws"
    schema = client.schema(table)
    v = choose_column(schema,"vrad","rv")
    e = choose_column(schema,"vrad_err","vrad_error","rv_err")
    gid = choose_column(schema,"gaia_source_id","source_id",required=False)
    if not gid or not linked_sid:
        raise CatalogError("DESI MWS 已验证的 Gaia ID 关联字段不可用；未以 redshift 冒充恒星 RV","schema_changed")
    if not any(term in str(schema[gid].get("description","")).lower() for term in ["gaia dr3","gaia edr3"]):
        raise CatalogError("DESI ID 的 Gaia DR3 关联语义未验证；ref_id 属于 Gaia DR2，未直接用于 DR3 匹配","schema_changed")
    # random_id is a published floating random deviate, not an identifier. Query
    # the scientific columns explicitly rather than weakening global ID checks.
    fields=list(dict.fromkeys([gid,v,e]+[key for key in ["targetid","survey","program","healpix","srcfile","rvs_warn","sn_b","sn_r","sn_z","success"] if key in schema]))
    res = client.query(f"SELECT {','.join(fields)} FROM {table} WHERE {gid}={source_id(linked_sid)}")
    if any(str(row.get(gid))!=str(linked_sid) for row in res["rows"]):
        raise CatalogError("DESI 返回的 Gaia DR3 ID 与请求不一致","ambiguous")
    records = []
    for row in res["rows"]:
        oid = row.get("targetid")
        obs = ":".join(str(row.get(k,"")) for k in ["targetid","survey","program","healpix","expid","night"])
        flag = row.get("rvs_warn")
        records.append(record("DESI","DR1 MWS",oid,obs,row.get(v),row.get(e),kind="combined",
                              quality={"rvs_warn":flag},quality_ok=number(flag,-1)==0,
                              match={"method":"MWS Gaia ID 精确关联","linked_source_id":linked_sid},raw=row,source=table,
                              time_info=normalize_time(row.get("mjd"),"mjd","unknown")))
    time_products=[]
    if records:
        try:
            time_table="desi_dr1.zpix"
            time_schema=client.schema(time_table)
            required={"targetid","survey","program","healpix","mean_mjd","min_mjd","max_mjd"}
            if not required<=time_schema.keys():raise CatalogError("DESI zpix 缺少精确关联键或曝光时间字段","schema_changed")
            ids=",".join(source_id(str(r["object_id"])) for r in records)
            times=client.query(f"SELECT targetid,survey,program,healpix,mean_mjd,min_mjd,max_mjd FROM {time_table} WHERE targetid IN ({ids})")
            time_products.append(times)
            for r in records:
                keys=("survey","program","healpix")
                matches=[row for row in times["rows"] if str(row.get("targetid"))==r["object_id"] and all(str(row.get(k))==str(r["raw"].get(k)) for k in keys)]
                if len(matches)==1:
                    t=matches[0]
                    r.update(normalize_time(t.get("mean_mjd"),"mjd","utc",precision="合并光谱各曝光开快门时刻的平均值；不是一次曝光或系统速度历元"))
                    r["related_time_product"]={"table":time_table,"match_keys":["targetid",*keys],"row":t}
                    if all(number(t.get(k)) is not None for k in ["min_mjd","max_mjd"]):r["time_range_mjd_utc"]=[t["min_mjd"],t["max_mjd"]]
                else:
                    r["time_note"]="zpix 时间关联无匹配或不唯一；未取第一条"
        except Exception as exc:
            time_products.append(dict(status=getattr(exc,"status","request_failed"),reason=str(exc)))
    return {"status":"ok" if records else "no_match","records":records,"query":res,"related_time_products":time_products,
            "reason":"当前服务为 MWS 合并产品；未接入 NERSC 全部逐曝光 RV，不能称为全巡天逐历元完整集"}


def query_surveys(selected, target, linked_sid=None, radius=2., refresh=False):
    names = SURVEYS if "all" in selected else selected
    def task(name):
        try:
            if name=="Gaia":
                epoch = gaia_epochs(target,refresh)
                records = gaia_main(target) + epoch["records"]
                return {**epoch,"records":records,"status":"ok" if records else epoch["status"],"epoch_status":epoch["status"],
                        "coverage":"主表与可公开的 epoch 产品；逐产品状态见 product_status"}
            if name=="LAMOST":
                from .lamost import lamost_rv
                return lamost_rv(target,linked_sid,radius,refresh)
            if name=="GALAH":
                return vizier_rv(name,target,linked_sid,radius,refresh)
            if name=="APOGEE":
                return apogee_rv(target,radius,refresh)
            if name=="DESI":
                return desi_rv(target,linked_sid,radius,refresh)
            if name in EXTRA_PROVIDERS:
                return EXTRA_PROVIDERS[name](target,linked_sid,radius,refresh)
            raise CatalogError("未接入的数据源","unsupported")
        except Exception as exc:
            return {"status":getattr(exc,"status","request_failed"),"records":[],"reason":str(exc)}
    out = {}
    with ThreadPoolExecutor(max_workers=min(5,max(1,len(names)))) as pool:
        pending = {pool.submit(task,name):name for name in names}
        for future in as_completed(pending):
            out[pending[future]] = future.result()
    return out


def deduplicate(records):
    seen, out = {}, []
    for raw in records:
        r = dict(raw)
        key = (r["survey"],r["release"],r["object_id"],r["observation_id"],r["record_type"],r.get("component","single"))
        if not r["observation_id"]:
            key += (r["record_id"],)
        r["duplicate_of"] = seen.get(key)
        if key not in seen:
            seen[key] = r["record_id"]
        out.append(r)
    return out


def eligible_records(records, require_quality=True, *, survey=None):
    cleaned = deduplicate(records)
    clean = [r for r in cleaned if (survey is None or r["survey"] == survey) and
             not r["duplicate_of"] and r.get("match_confirmed") and
             (r.get("quality_ok") or not require_quality) and number(r.get("rv")) is not None and
             number(r.get("rv_error")) is not None and r["rv_error"]>0 and r.get("component","single")=="single" and r.get("independence_eligible",True)]
    visits = {r["family"] for r in clean if r["record_type"]=="visit"}
    # Never average a combined value together with its own constituent visits.
    coadds={fam:sum(r["family"]==fam and r["record_type"] in {"combined","systemic"} for r in clean)
            for fam in {r["family"] for r in clean}}
    return [r for r in clean if not (r["record_type"] in {"combined","systemic"} and
                                    (r["family"] in visits or coadds[r["family"]]>1))]


def selection_candidates(records):
    """Stable single-record choices; Gaia RVS summary is the initial default.

    Keep combined measurements available for an explicit SINGLE adoption. The
    independent-average rules are applied separately by eligible_records.
    """
    rows=[r for r in deduplicate(records) if not r["duplicate_of"] and r.get("match_confirmed") and
          r.get("quality_ok") and number(r.get("rv")) is not None and number(r.get("rv_error")) is not None and
          number(r["rv_error"])>0 and r.get("component","single")=="single"]
    def priority(r):
        gaia=r["survey"]=="Gaia"
        return (0 if gaia and r["observation_id"]=="main" else 1 if gaia else 2,
                r["survey"],r["release"],r["object_id"],r["observation_id"],r["record_id"])
    return sorted(rows,key=priority)


def adopt_rv(records, method="single", ids=None, weighting="inverse_variance", require_quality=True, *, survey=None):
    if method == "survey" and not survey:
        raise ValueError("请选择参与平均的巡天项目")
    if method in {"all", "survey"}:
        used = eligible_records(records, require_quality, survey=survey if method == "survey" else None)
    else:
        wanted = set(ids or [])
        used = [r for r in deduplicate(records) if r["record_id"] in wanted and not r["duplicate_of"]]
        if len(used)!=len(wanted):
            raise ValueError("选择包含重复或不存在的记录")
        if any(not r.get("match_confirmed") for r in used):
            raise ValueError("须先确认坐标匹配候选")
        if require_quality and any(not r.get("quality_ok") for r in used):
            raise ValueError("选择包含未通过当前质量筛选的记录")
        if any(r.get("component","single")!="single" for r in used):
            raise ValueError("SB2 分量不能作为单星 RV，须另行估计系统速度")
    if not used:
        raise ValueError("没有可采用的 RV 记录")
    if method=="single" and len(used)!=1:
        raise ValueError("单条测量模式必须选择一条")
    if len(used)>1 and any(not r.get("independence_eligible",True) for r in used):
        raise ValueError("参与记录包含无法证明独立的跨目录替代 RV（如 GALAH 采用 Gaia RV），不能自动平均")
    v = np.array([number(r.get("rv"),np.nan) for r in used])
    e = np.array([number(r.get("rv_error"),np.nan) for r in used])
    if not np.isfinite(v).all() or not np.isfinite(e).all() or (e<=0).any():
        raise ValueError("参与记录必须具有有限 RV 和正误差；不能将缺失误差设为零")
    for fam in {r["family"] for r in used}:
        kinds = {r["record_type"] for r in used if r["family"]==fam}
        if "visit" in kinds and kinds & {"combined","systemic"}:
            raise ValueError("不能把合并 RV/系统 RV 与组成它的单次观测视为独立测量")
        if sum(r["family"]==fam and r["record_type"] in {"combined","systemic"} for r in used)>1:
            raise ValueError("同一对象的多个合并 RV 可能共享曝光，未证明独立前不能平均")
    if len(used)==1:
        mean, error = v[0], e[0]
    elif weighting=="arithmetic":
        mean, error = v.mean(), np.sqrt(np.sum(e**2))/len(e)
    elif weighting=="inverse_variance":
        weights = 1/e**2
        mean, error = np.sum(v*weights)/weights.sum(), 1/np.sqrt(weights.sum())
    else:
        raise ValueError("未知 RV 平均方法")
    chi2 = float(np.sum(((v-mean)/e)**2))
    result = {"value":float(mean),"error":float(error),"method":method,"weighting":weighting if len(used)>1 else None,
              "record_ids":[r["record_id"] for r in used],"records":used,
              "scatter_kms":float(np.std(v,ddof=1)) if len(v)>1 else None,
              "chi2":chi2,"dof":len(v)-1,"reduced_chi2":chi2/(len(v)-1) if len(v)>1 else None,
              "assumptions":RV_ADOPTION_ASSUMPTIONS}
    if method == "survey":
        result["survey"] = survey
    return result


def custom_rv(value, error, time_value=None, fmt="mjd", scale="utc", note=""):
    if number(value) is None or number(error) is None or error<=0:
        raise ValueError("RV 必须有限，RV error 必须为正")
    precision = "日期精度（时刻未提供）" if fmt in {"iso","isot"} and len(str(time_value))==10 else "用户提供精度"
    r = record("用户自定义","用户提供","custom","custom",value,error,
               time_info=normalize_time(time_value,fmt,scale,precision=precision),source=note,
               match={"method":"用户指定"})
    if precision.startswith("日期精度") and r.get("time_plot_value") is not None:
        r["time_bin_days"]=1.
    return r
