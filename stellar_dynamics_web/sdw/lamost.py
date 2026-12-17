"""LAMOST DR12 v2.0 public LRS/MRS RV adapter.

Field names are checked against the live TAP schema. Units and meanings follow
the release's LRS/MRS documentation: some TAP descriptions are misaligned.
No fallback to an older release is performed.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
import re

from astropy.coordinates import SkyCoord
from astropy import units as u

from .catalogs import TapClient, CatalogError
from .common import number, source_id

LAMOST_TAP = "https://www.lamost.org/dr12/v2.0/voservice/tap"
LAMOST_RELEASE = "DR12 v2.0"
LAMOST_LRS_DOC = "https://www.lamost.org/dr12/v2.0/doc/lr-data-production-description"
LAMOST_MRS_DOC = "https://www.lamost.org/dr12/v2.0/doc/mr-data-production-description"


def _literal(value):
    return "'" + str(value).replace("'", "''") + "'"


def _require(schema, *names):
    missing = set(names) - schema.keys()
    if missing:
        raise CatalogError("LAMOST DR12 表结构缺少字段：" + ", ".join(sorted(missing)), "schema_changed")


def _measurement(value):
    value = number(value)
    return None if value in {-9999., -999., 9999.} else value


def _day_time(row):
    from .rv import normalize_time
    # This is a day bin, never an invented exposure timestamp. The graph gives
    # the bin its full one-day horizontal extent and reports the precision.
    value = _measurement(row.get("mjd"))
    info = normalize_time(value, "mjd", "utc", precision="观测日编号，精度 1 天；不代表曝光时刻")
    if value is not None:
        info.update(time_bin_days=1., time_note="目录 MJD 观测日编号；横向范围为该 UTC 日，未提供曝光时刻")
    return info


def _mrs_time(row):
    from .rv import normalize_time
    lmjm = _measurement(row.get("lmjm"))
    if lmjm is None:
        return _day_time(row)
    info = normalize_time(lmjm / 1440. - 8. / 24., "mjd", "utc", precision="曝光起始时间，分钟精度")
    info.update(time_raw=row["lmjm"], time_format="LMJM（北京时间分钟）", time_zone="UTC+08:00",
                time_note="本地儒略分钟 / 1440 − 8/24 → MJD UTC；曝光起始时间，分钟精度")
    return info


def _matching(target, linked_sid, radius):
    from .rv import propagated_position
    sid = target["source_id"] if target["release"] == "DR3" else linked_sid
    if sid is not None:
        sid = source_id(sid)
        return "gaia_source_id=" + _literal(sid), dict(
            method="LAMOST 目录自带 Gaia DR3 source_id 精确关联", linked_source_id=sid,
            catalogue_match_radius_arcsec=3., radius_arcsec=radius), True, None
    radius = float(radius)
    if not 0 < radius <= 30:
        raise ValueError("交叉匹配半径须在 (0,30] arcsec")
    native = SkyCoord(float(target["ra"])*u.deg, float(target["dec"])*u.deg)
    j2000 = propagated_position(target, 2000.)
    padding = float(native.separation(j2000).arcsec)
    cone = radius + padding
    if cone > 1800:
        raise ValueError("自行传播扩展范围超过 1800 arcsec；请先取得可靠 Gaia DR3 关联")
    where = ("1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',"
             f"{j2000.ra.deg:.12f},{j2000.dec.deg:.12f},{cone/3600:.12f}))")
    return where, dict(method="坐标候选；搜索覆盖 J2000 自行传播位置至 Gaia 参考位置，输入目录位置历元不统一，须确认身份",
                       radius_arcsec=radius, search_radius_arcsec=cone,
                       ambiguity="可能包含邻星；没有自动当作同一目标"), False, j2000


def _match_row(row, match, centre):
    result = dict(match)
    if centre is not None and number(row.get("ra")) is not None and number(row.get("dec")) is not None:
        c = SkyCoord(float(row["ra"])*u.deg, float(row["dec"])*u.deg)
        result["separation_from_j2000_arcsec"] = float(centre.separation(c).arcsec)
    return result


def _query(client, table, where, required):
    schema = client.schema(table)
    _require(schema, *required)
    result = client.query(f"SELECT * FROM {table} WHERE {where}", maxrec=100000)
    sid_match = re.fullmatch(r"gaia_source_id='([0-9]+)'", where)
    if sid_match and any(row.get("gaia_source_id") != sid_match[1] for row in result["rows"]):
        raise CatalogError("LAMOST 返回的 Gaia DR3 ID 与请求不一致", "ambiguous")
    return {**result, "table": table, "schema": schema}


def _lrs(client, where, match, confirmed, centre):
    from .rv import record, normalize_time
    table = "public.stellar"
    result = _query(client, table, where, ("obsid", "uid", "gaia_source_id", "rv", "rv_err", "mjd", "ra", "dec"))
    records = []
    for row in result["rows"]:
        value, error = _measurement(row.get("rv")), _measurement(row.get("rv_err"))
        quality = {key:row.get(key) for key in ("class", "subclass", "snrg", "snrr", "fibermask", "fibertype") if key in row}
        valid = value is not None and error is not None and error > 0 and str(row.get("class", "STAR")).upper() == "STAR"
        r = record("LAMOST", LAMOST_RELEASE+" LRS AFGK", row["uid"], row["obsid"], value, error,
                   kind="combined", family=f"LAMOST:{LAMOST_RELEASE}:LRS:{row['obsid']}",
                   quality=quality, quality_ok=valid, match=_match_row(row, match, centre), confirmed=confirmed,
                   time_info=_day_time(row), raw=row, source=LAMOST_TAP+"#"+table)
        r.update(measurement_field="rv", rv_convention="LASP 日心 RV；同夜曝光合并值", product_ids=[str(row["obsid"])])
        records.append(r)
    time_products = []
    # The multi-epoch table supplies times for the SAME obsids. It never adds
    # another velocity measurement, and the lists must agree exactly in length.
    uids = sorted({str(r["object_id"]) for r in records})
    if uids:
        try:
            schema = client.schema("public.mec")
            _require(schema, "uid", "obsid_list", "midmjm_list")
            time_map = {}
            for start in range(0, len(uids), 50):
                constraint = "uid IN (" + ",".join(_literal(uid) for uid in uids[start:start+50]) + ")"
                product = client.query("SELECT uid,obsid_list,midmjm_list FROM public.mec WHERE "+constraint, maxrec=10000)
                time_products.append(product)
                for row in product["rows"]:
                    # The prose describes '-' separators; actual DR12 v2.0
                    # service responses use ';'. Accept both positive lists.
                    ids = re.split(r"[;-]", str(row.get("obsid_list") or ""))
                    minutes = re.split(r"[;-]", str(row.get("midmjm_list") or ""))
                    if len(ids) != len(minutes) or not all(re.fullmatch(r"\d+(?:\.\d+)?", t) for t in minutes):
                        raise CatalogError("LAMOST 多历元观测 ID 与时间列表不对应", "schema_changed")
                    for obs, minute in zip(ids, minutes):
                        key = (str(row["uid"]), obs)
                        if key in time_map and time_map[key] != minute:
                            raise CatalogError("同一 LAMOST 观测对应多个时间", "ambiguous")
                        time_map[key] = minute
            for r in records:
                minute = time_map.get((r["object_id"], r["observation_id"]))
                if minute is not None:
                    # Despite its unprefixed field name, the released list is
                    # in LOCAL minutes: verified against LMJMLIST and the
                    # documented Beijing DATE-BEG/DATE-END of actual spectra.
                    info = normalize_time(float(minute)/1440.-8./24., "mjd", "utc", precision="同夜多曝光中间时间，分钟精度")
                    info.update(time_raw=minute, time_format="midMJM（北京时间分钟）", time_zone="UTC+08:00",
                                time_note="public.mec 的时间与 obsid 一一对应；本地分钟 / 1440 − 8/24 → MJD UTC")
                    r.update(info)
                    r.pop("time_bin_days",None)
                    r["related_time_product"] = "public.mec"
        except Exception as exc:
            time_products.append(dict(status=getattr(exc, "status", "request_failed"), reason=str(exc)))
    return dict(status="ok" if records else "no_match", records=records, query=result,
                related_time_products=time_products, documentation=LAMOST_LRS_DOC)


def _mrs(client, where, match, confirmed, centre):
    from .rv import record
    table = "public.med_catalogue"
    result = _query(client, table, where, ("obsid", "mobsid", "uid", "gaia_source_id", "lmjm", "coadd", "band",
                                         "rv_br1", "rv_br1_err", "rv_br_flag", "ra", "dec"))
    grouped = {}
    for row in result["rows"]:
        key = (str(row["obsid"]), str(row["coadd"]), str(row.get("lmjm")))
        grouped.setdefault(key, []).append(row)
    records = []
    for (obs, coadd, minute), products in grouped.items():
        row = products[0]
        # B and R table rows repeat the SAME combined-band RV. Preserve every
        # original product but expose one BR velocity per physical exposure.
        value, error = _measurement(row.get("rv_br1")), _measurement(row.get("rv_br1_err"))
        conflict = any((_measurement(p.get("rv_br1")), _measurement(p.get("rv_br1_err"))) != (value, error) for p in products)
        flags = {key:row.get(key) for key in ("rv_br_flag", "rv_b_flag", "rv_r_flag", "bad_b", "bad_r", "fibermask", "coadd", "subproject")}
        valid = (not conflict and value is not None and error is not None and error > 0 and
                 number(row.get("rv_br_flag")) == 0 and number(row.get("bad_b")) == 0 and
                 number(row.get("bad_r")) == 0 and number(row.get("fibermask")) == 0)
        combined = str(coadd).lower() in {"1", "true", "t"}
        observation = obs+(":coadd" if combined else ":lmjm:"+minute)
        r = record("LAMOST", LAMOST_RELEASE+" MRS", row["uid"], observation, value, error,
                   kind="combined" if combined else "visit", family=f"LAMOST:{LAMOST_RELEASE}:MRS:{obs}",
                   quality=flags, quality_ok=valid, match=_match_row(row, match, centre), confirmed=confirmed,
                   time_info=_mrs_time(row), raw=row, source=LAMOST_TAP+"#"+table)
        r.update(measurement_field="rv_br1", product_ids=[str(p["mobsid"]) for p in products],
                 related_products=products, rv_convention="BR 联合模板 RV，已作巡天分光谱仪零点校正，未补偿全部曝光/光纤系统项",
                 product_relation="B/R 表行及不同模板速度共享曝光；只将 rv_br1 作为一条采用候选。全部产品与替代 RV 保留。")
        from .rv_snr import spectral_snr
        r.update(spectral_snr(r))
        if conflict:
            r.update(independence_eligible=False, independence_note="同一曝光的 B/R 产品 RV 不一致，须人工核查")
        if not combined and _measurement(row.get("lmjm")) is None:
            r.update(quality_ok=False, independence_eligible=False, independence_note="单次曝光缺少 LMJM，无法可靠识别是否重复曝光")
        records.append(r)
    return dict(status="ok" if records else "no_match", records=records, query=result, documentation=LAMOST_MRS_DOC)


def lamost_rv(target, linked_sid=None, radius=2., refresh=False, client=None):
    """All matching public DR12 LRS AFGK and MRS rows, with partial failures."""
    client = client or TapClient(LAMOST_TAP, refresh=refresh)
    where, match, confirmed, centre = _matching(target, linked_sid, radius)
    products = {}
    with ThreadPoolExecutor(max_workers=2) as pool:
        pending = {pool.submit(fn, client, where, match, confirmed, centre):name for name,fn in (("LRS AFGK",_lrs),("MRS",_mrs))}
        for future in as_completed(pending):
            name = pending[future]
            try:
                products[name] = future.result()
            except Exception as exc:
                products[name] = dict(status=getattr(exc, "status", "request_failed"), records=[], reason=str(exc))
    records = [r for name in ("LRS AFGK", "MRS") for r in products[name].get("records", [])]
    failures = [name for name,p in products.items() if p["status"] not in {"ok", "no_match"}]
    return dict(status=("partial" if failures else "ok") if records else ("request_failed" if failures else "no_match"),
                records=records, release=LAMOST_RELEASE, endpoint=LAMOST_TAP, catalogue_status=products,
                reason="公开 DR12 v2.0：LRS AFGK 同夜 RV、MRS 全部匹配曝光与合并产品；MRS 采用零点校正的 BR 联合 RV。"+
                       ((" 部分目录失败："+", ".join(failures)) if failures else ""),
                coverage="不包含只有红移但没有 RV/误差的其他 LRS 光谱类型；DR13 未公开，不回退旧版。")
