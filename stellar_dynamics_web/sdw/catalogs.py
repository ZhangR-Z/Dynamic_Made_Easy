"""Read-only service clients. Tables/columns are inspected, never silently relabelled."""
from .paths import RUNTIME
from .common import number, source_id, fingerprint, write_json, read_json, utcnow
import csv
import gzip
import io
import time
import re
import xml.etree.ElementTree as ET
import requests
import numpy as np
from astropy.coordinates import SkyCoord, FK5
from astropy.time import Time
from astropy import units as u
from astropy.io.votable import parse_single_table

ESA = "https://gea.esac.esa.int/tap-server/tap"
AIP = "https://gaia.aip.de/tap"
VIZIER = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap"
NOIRLAB = "https://datalab.noirlab.edu/tap"
TABLES = {"DR4": "gaiadr4.gaia_source", "DR3": "gaiadr3.gaia_source"}
GAIA_MATCH_MISSING_PM = "缺少自行，静态位置匹配；历元不一致"
IDENTIFIERS = {"source", "gaiaedr3", "gaiadr2", "galah", "obsid", "targetid", "healpix", "solution_id", "random_index"}


class CatalogError(RuntimeError):
    def __init__(self, message, status="request_failed"):
        super().__init__(message)
        self.status = status


def get_bounded(url,params,timeout=(8,40),max_bytes=25_000_000):
    response=requests.get(url,params=params,timeout=timeout,stream=True)
    try:
        response.raise_for_status()
        chunks=[]
        size=0
        for chunk in response.iter_content(256*1024):
            size+=len(chunk)
            if size>max_bytes:
                raise CatalogError("单目标响应超过大小上限；请缩小搜索范围，未把部分数据当作完整记录","response_too_large")
            chunks.append(chunk)
        return b"".join(chunks)
    finally:
        response.close()


def identifier_column(key):
    key = key.lower()
    return key in IDENTIFIERS or key.endswith("_id") or "source_id" in key or key.endswith("obsid")


def parse_response(content):
    """No pandas coercion: 64 bit identifiers never pass through a float."""
    if content.startswith(b"\x1f\x8b"):
        content=gzip.decompress(content)
    stripped = content.lstrip()
    if b"<html" in stripped[:500].lower() or b"<!doctype html" in stripped[:500].lower():
        raise CatalogError("服务返回 HTML（可能维护中），不是目录数据")
    if stripped.startswith(b"<"):
        root = ET.fromstring(content)
        for info in root.iter():
            if info.tag.split("}")[-1] == "INFO" and info.attrib.get("name", "").lower() == "error":
                raise CatalogError(str(info.attrib.get("value",info.text or "目录请求错误")))
            if info.tag.split("}")[-1] == "INFO" and info.attrib.get("name", "").upper() == "QUERY_STATUS":
                status = info.attrib.get("value", "").upper()
                if status in {"ERROR", "OVERFLOW"}:
                    raise CatalogError((info.text or status).strip(), "truncated" if status == "OVERFLOW" else "query_error")
        # ESA uses FIELD ID="SOURCE_ID" name="source_id". The scientific column
        # name is `name`, not its XML identifier.
        table = parse_single_table(io.BytesIO(content)).to_table(use_names_over_ids=True)
        rows = []
        for row in table:
            item = {}
            for name in table.colnames:
                value = row[name]
                if np.ma.is_masked(value):
                    value = None
                elif identifier_column(name):
                    if isinstance(value, (float, np.floating)):
                        raise CatalogError(f"服务将 ID {name} 声明为浮点数；为避免精度损失拒绝读取", "schema_changed")
                    value = str(value.decode() if isinstance(value, bytes) else value)
                elif isinstance(value, np.ndarray):
                    value = value.tolist()
                elif isinstance(value, np.generic):
                    value = value.item()
                if isinstance(value, bytes):
                    value = value.decode()
                item[name] = value
            rows.append(item)
        return rows
    lines = [s for s in content.decode("utf-8-sig").splitlines() if not s.startswith("#")]
    if not lines or lines[0].lower().startswith(("error", "exception")):
        raise CatalogError("不是可识别的 CSV/VOTable 响应")
    # CSV fields stay strings, including all IDs.
    return [{k: (v if v not in ("", "null", "NaN") else None) for k, v in row.items()}
            for row in csv.DictReader(lines)]


def vizier_query(table, constraints, refresh=False):
    """CDS ASU at the official CfA mirror; same table/version, explicit provenance."""
    endpoint="https://vizier.cfa.harvard.edu/viz-bin/votable"
    requested=dict(constraints)
    constraints=dict(constraints)
    coordinate_note=None
    if constraints.get("-c.eq")=="ICRS":
        # ASU -c.eq takes an EQUINOX (e.g. 2000), not the frame name ICRS.
        # Sending ICRS can silently clear the server's position constraint!
        match=re.fullmatch(r"([0-9.]+)([+-][0-9.]+)",constraints.get("-c",""))
        if not match:
            raise CatalogError("坐标须序列化为带符号的十进制度 RA+Dec","invalid_input")
        c=SkyCoord(float(match[1])*u.deg,float(match[2])*u.deg,frame="icrs").transform_to(FK5(equinox=Time("J2000")))
        constraints["-c"]=f"{c.ra.deg:.12f}{c.dec.deg:+.12f}"
        constraints["-c.eq"]="2000"
        coordinate_note="ICRS 查询方向已用 Astropy 旋转到 ASU 的 FK5 J2000 基准；位置历元另由上游自行传播处理"
    params={"-source":table,"-out":"**","-out.max":"100000",**constraints}
    digest=fingerprint({"asu_parser":3,"endpoint":endpoint,"params":params})
    path=RUNTIME/"cache"/(digest+".json")
    if not refresh and path.exists() and time.time()-path.stat().st_mtime<86400:
        result=read_json(path);result["cache_used"]=True
        return result
    try:
        content=get_bounded(endpoint,params)
        raw=RUNTIME/"cache"/(digest+".response");raw.write_bytes(content)
        root=ET.fromstring(content)
        fields={}
        tables=[]
        for node in root.iter():
            tag=node.tag.split("}")[-1]
            if tag=="INFO":
                name=node.attrib.get("name","").lower()
                message=node.attrib.get("value",node.text or "")
                if name=="error":
                    raise CatalogError(message,"query_error")
                if name=="warning" and any(s in message.lower() for s in ["truncat","overflow"]):
                    raise CatalogError(message,"truncated")
            if tag=="TABLE":
                tables.append(node.attrib.get("name"))
            if tag=="FIELD":
                fields[node.attrib["name"]]={"column_name":node.attrib["name"],"unit":node.attrib.get("unit"),
                                              "datatype":node.attrib.get("datatype"),
                                              "description":" ".join(node.itertext()).strip()}
        if tables and table not in tables:
            raise CatalogError(f"服务返回了其他目录 {tables}","schema_changed")
        rows=parse_response(content) if tables else []
        if len(rows)>=100000:
            raise CatalogError("VizieR 返回达到上限","truncated")
        result=dict(status="ok" if rows else "no_match",rows=rows,schema=fields,table=table,
                    endpoint=endpoint,query_parameters=params,requested_constraints=requested,coordinate_note=coordinate_note,
                    queried_at=utcnow(),cache_used=False,raw_file=str(raw))
        write_json(path,result)
        return result
    except CatalogError:
        raise
    except Exception as exc:
        raise CatalogError(f"CDS CfA 镜像 {table}: {exc}") from exc


class TapClient:
    def __init__(self, endpoint=ESA, refresh=False, timeout=40):
        self.endpoint, self.refresh, self.timeout = endpoint.rstrip("/"), refresh, timeout

    def query(self, query, maxrec=100000):
        key = fingerprint({"parser_version":3,"endpoint": self.endpoint, "query": query, "maxrec": maxrec})
        dest = RUNTIME / "cache" / (key + ".json")
        if not self.refresh and dest.exists() and time.time() - dest.stat().st_mtime < 86400:
            result = read_json(dest)
            result["cache_used"] = True
            return result
        params = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "QUERY": query, "MAXREC": maxrec}
        stamp = utcnow()
        try:
            raw = get_bounded(self.endpoint + "/sync",params,timeout=(8,self.timeout),max_bytes=64_000_000)
            rows = parse_response(raw)
            if len(rows) >= maxrec:
                raise CatalogError("返回记录达到上限；拒绝把截断结果当作全部记录", "truncated")
        except CatalogError:
            raise
        except Exception as exc:
            raise CatalogError(f"{self.endpoint}: {type(exc).__name__}: {exc}") from exc
        raw_path = RUNTIME / "cache" / (key + ".response")
        raw_path.write_bytes(raw)
        result = {"status": "ok" if rows else "no_match", "rows": rows, "table_query": query,
                  "endpoint": self.endpoint, "queried_at": stamp, "cache_used": False,
                  "raw_file": str(raw_path), "raw_sha256": __import__("hashlib").sha256(raw).hexdigest()}
        write_json(dest, result)
        return result

    def schema(self, table):
        safe = table.replace("'", "''")
        result = self.query(f"SELECT column_name, datatype, unit, description FROM TAP_SCHEMA.columns WHERE table_name='{safe}'")
        if not result["rows"]:
            raise CatalogError(f"服务未发布或不支持表 {table}", "version_unsupported")
        return {r["column_name"]: r for r in result["rows"]}


def search_gaia(release, *, sid=None, ra=None, dec=None, radius=2., epoch=None, max_pm=15000., client=None):
    if release not in TABLES:
        raise CatalogError("不支持该 Gaia 版本", "version_unsupported")
    client = client or TapClient()
    table = TABLES[release]
    schema = client.schema(table)
    required = {"source_id", "ra", "dec", "ref_epoch"}
    if not required <= schema.keys():
        raise CatalogError(f"{table} 缺少必需字段 {required - schema.keys()}", "schema_changed")
    native_epoch = 2017.5 if release == "DR4" else 2016.
    query_epoch = native_epoch if epoch is None else float(epoch)
    if sid is not None:
        query = f"SELECT * FROM {table} WHERE source_id={source_id(sid)}"
    else:
        ra, dec, radius = float(ra), float(dec), float(radius)
        if not (np.isfinite([ra, dec, radius, query_epoch, max_pm]).all() and 0 <= ra < 360 and -90 <= dec <= 90 and 0 < radius <= 120):
            raise ValueError("坐标范围：0≤RA<360，-90≤Dec≤90；半径 (0,120] arcsec")
        pad = abs(query_epoch - native_epoch) * max_pm / 1000
        if pad + radius > 1800:
            raise ValueError("历元差过大，请先传播输入坐标；扩展检索半径不得超过 1800 arcsec")
        query = (f"SELECT * FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
                 f"CIRCLE('ICRS',{ra:.12f},{dec:.12f},{(radius+pad)/3600:.12f}))")
    result = client.query(query, maxrec=10000)
    rows = []
    for raw in result["rows"]:
        target = dict(raw)
        target["source_id"] = source_id(str(raw["source_id"]))
        target.update(release=release, table=table, query_epoch=query_epoch, raw=raw)
        if sid is None:
            c = SkyCoord(float(raw["ra"])*u.deg, float(raw["dec"])*u.deg)
            note = "同历元角距离"
            if query_epoch != number(raw.get("ref_epoch")):
                if number(raw.get("pmra")) is not None and number(raw.get("pmdec")) is not None:
                    c = SkyCoord(ra=c.ra, dec=c.dec, pm_ra_cosdec=float(raw["pmra"])*u.mas/u.yr,
                                 pm_dec=float(raw["pmdec"])*u.mas/u.yr,
                                 obstime=Time(float(raw["ref_epoch"]), format="jyear", scale="tcb"))
                    c = c.apply_space_motion(new_obstime=Time(query_epoch, format="jyear", scale="tcb"))
                    note = "自行传播；未含透视加速度；扩展搜索假设 |μ|≤%g mas/yr" % max_pm
                else:
                    note = GAIA_MATCH_MISSING_PM
            sep = SkyCoord(ra*u.deg, dec*u.deg).separation(c).arcsec
            if sep > radius:
                continue
            target.update(match_separation_arcsec=float(sep), match_method=note)
        else:
            target.update(match_separation_arcsec=None, match_method="同版本 source_id 精确查询")
        target["query_provenance"] = {k: v for k, v in result.items() if k != "rows"}
        rows.append(target)
    return {**result, "rows": rows, "status": "ok" if rows else "no_match", "schema": schema}


def dr3_links(target, client=None):
    if target["release"]=="DR3":
        return {"status": "ok", "rows": [{"dr3_source_id": target["source_id"], "probable_match": True}],
                "method": "当前目标为 Gaia DR3，使用其 source_id"}
    if target["release"]!="DR4":
        raise CatalogError("跨版本关联仅支持 Gaia DR4 与 DR3", "version_unsupported")
    client = client or TapClient()
    table = "gaiadr4.dr3_neighbourhood"
    client.schema(table)
    result = client.query(f"SELECT * FROM {table} WHERE source_id={source_id(target['source_id'])}")
    result["method"] = "官方 gaiadr4.dr3_neighbourhood；角距离单位 mas；唯一关联自动采用，多候选需确认"
    return result


def preview(target):
    rows = []
    for key, unit in [("ra", "deg"), ("dec", "deg"), ("pmra", "mas/yr"), ("pmdec", "mas/yr"),
                      ("parallax", "mas"), ("radial_velocity", "km/s")]:
        error=number(target.get(key+"_error"))
        rows.append({"字段": key, "数值": target.get(key), "误差": error if error is not None else "",
                     "单位": unit})
    for band in ["g", "bp", "rp"]:
        key = f"phot_{band}_mean_"
        flux, err = number(target.get(key+"flux")), number(target.get(key+"flux_error"))
        mag_err = ""
        if flux is not None and err is not None and flux > 0 and err > 0:
            snr = flux / err
            if snr >= 10:
                mag_err = f"{2.5/np.log(10)/snr:.6g}"
            else:
                mag_err = (f"-{2.5*np.log10(1+err/flux):.5g}/+{(-2.5*np.log10(1-err/flux)):.5g}"
                           if err < flux else "")
        rows.append({"字段": key+"mag", "数值": target.get(key+"mag"), "误差": mag_err,
                     "单位": "mag"})
    quality = ["ruwe", "astrometric_params_solved", "astrometric_params", "astrometry_origin", "unreliable_astrometry",
               "astrometric_excess_noise", "visibility_periods_used", "duplicated_source", "rv_nb_transits",
               "rv_expected_sig_to_noise", "rv_chisq_pvalue", "rv_renormalised_gof", "rv_invalid_reason",
               "radial_velocity_origin", "rv_assumed_sb2", "has_systemic_rv", "non_single_star"]
    for key in quality:
        if key in target:
            rows.append({"字段": key, "数值": target[key], "误差": "", "单位": "—"})
    return rows
