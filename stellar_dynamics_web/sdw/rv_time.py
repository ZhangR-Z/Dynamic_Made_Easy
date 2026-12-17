"""RV timestamps on one BJD(TDB) axis, retaining native time and provenance."""
from functools import lru_cache
import warnings

from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time,TimeDelta
from astropy import units as u
from astropy.utils import iers

from .paths import APP
from .common import read_json,number

iers.conf.auto_download=False
SITES=read_json(APP/"config/observatories.json")
TIME_GROUP="BJD TDB"


def observer_site(record):
    if record.get("observatory"):
        return record["observatory"]
    if record["survey"]=="LAMOST":return "BAO"
    if record["survey"]=="GALAH":return "sso"
    if record["survey"]=="DESI":return "kpno"
    if record["survey"]=="APOGEE":
        telescope=str(record.get("raw",{}).get("telescope","")).lower()
        return "lco" if telescope.startswith("lco") else "apo" if telescope.startswith("apo") else None
    return None


def _native(record):
    """Return canonical numeric time without reinterpreting a local-minute field."""
    group=record.get("time_plot_group") or ""
    if group.startswith(("BJD ","HJD ")):
        return record.get("time_plot_value"),"jd",record.get("time_scale"),record.get("time_reference")
    if number(record.get("time_mjd_utc")) is not None:
        return record["time_mjd_utc"],"mjd","utc","observer"
    value,fmt=record.get("time_raw"),record.get("time_format")
    if fmt=="BJD-2455197.5" and number(value) is not None:
        value,fmt=float(value)+2455197.5,"jd"
    return value,fmt,record.get("time_scale"),record.get("time_reference","observer")


@lru_cache(maxsize=512)
def _convert(value,fmt,scale,reference,site,ra,dec,pmra,pmdec,epoch,width):
    """All numeric work is cached and uses the installed ERFA ephemeris offline."""
    location=EarthLocation.from_geocentric(0,0,0,u.m) if site is None else EarthLocation.from_geodetic(
        SITES["sites"][site]["longitude"]*u.deg,SITES["sites"][site]["latitude"]*u.deg,SITES["sites"][site]["elevation"]*u.m)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        warnings.filterwarnings("ignore",message=".*distance overridden.*")
        native=Time(value,format=fmt,scale=scale,location=location)
        direction=SkyCoord(ra=ra*u.deg,dec=dec*u.deg,frame="icrs")
        propagated=reference!="barycentric" and all(v is not None for v in (pmra,pmdec,epoch))
        if propagated:
            moving=SkyCoord(ra=ra*u.deg,dec=dec*u.deg,pm_ra_cosdec=pmra*u.mas/u.yr,
                            pm_dec=pmdec*u.mas/u.yr,obstime=Time(epoch,format="jyear",scale="tcb"))
            moved=moving.apply_space_motion(new_obstime=native)
            direction=SkyCoord(ra=moved.ra,dec=moved.dec,frame="icrs")
        def barycentre(t):
            if reference=="barycentric":return t.tdb
            if reference=="heliocentric":
                # HJD is a corrected arrival timestamp. Recover the observer
                # time iteratively, then apply the barycentric correction once.
                observed=t
                for _ in range(5):
                    observed=t-observed.light_travel_time(direction,kind="heliocentric",ephemeris="builtin")
                return observed.tdb+observed.light_travel_time(direction,kind="barycentric",ephemeris="builtin")
            return t.tdb+t.light_travel_time(direction,kind="barycentric",ephemeris="builtin")
        corrected=barycentre(native)
        interval_end=Time(native.utc.mjd+width,format="mjd",scale="utc",location=location) if width and scale=="utc" else native+TimeDelta(width,format="jd")
        end=barycentre(interval_end) if width else None
    return (float(corrected.jd),float(end.jd) if end is not None else None,
            float((corrected-native.tdb).to_value(u.s)),propagated,tuple(dict.fromkeys(str(w.message) for w in caught)))


def unified_time(record,target,scale_override=None):
    value,fmt,scale,reference=_native(record)
    result=dict(time_bjd_tdb=None,time_bjd_tdb_start=None,time_bjd_tdb_end=None,time_conversion_status="no_time",
                time_conversion_note="未提供时间，RV 仍可采用",time_conversion_method=None)
    if value is None or value=="":return result
    if scale_override:
        scale=scale_override
    if not scale or scale=="unknown":
        return {**result,"time_conversion_status":"scale_required","time_conversion_note":"目录未声明时间尺度，须确认后转换；原时间已保留"}
    if fmt not in {"jd","mjd","iso","isot"} or reference not in {"observer","barycentric","heliocentric"}:
        return {**result,"time_conversion_status":"unsupported","time_conversion_note":"时间格式或参考位置不明确，未强行转换"}
    site=observer_site(record)
    ra,dec=number(target.get("ra")),number(target.get("dec"))
    if (ra is None or dec is None) and reference!="barycentric":
        return {**result,"time_conversion_status":"target_required","time_conversion_note":"缺少目标 ICRS 坐标，不能计算光行时"}
    try:
        width=number(record.get("time_bin_days"),0.)
        if record.get("related_time_product")=="public.mec" and str(record.get("time_format","")).startswith("midMJM"):
            # Old saved records may retain their original day-bin flag after
            # enrichment with an actual minute timestamp. Use that finer time.
            width=0.
        bjd,end,correction,propagated,notes=_convert(str(value) if fmt in {"iso","isot"} else float(value),fmt,scale.lower(),reference,site,
            ra or 0.,dec or 0.,number(target.get("pmra")),number(target.get("pmdec")),number(target.get("ref_epoch")),width)
        start=bjd
        interval=record.get("time_range_mjd_utc")
        if interval and len(interval)==2 and all(number(t) is not None for t in interval):
            bounds=[]
            for boundary in interval:
                bounds.append(_convert(float(boundary),"mjd","utc","observer",site,ra,dec,
                    number(target.get("pmra")),number(target.get("pmdec")),number(target.get("ref_epoch")),0.)[0])
            if not bounds[0]<=bjd<=bounds[1]:raise ValueError("合并光谱平均时间不在已发布观测范围内")
            start,end=bounds
        method=scale.upper()+"→TDB 尺度转换；已为质心时间，不重复加光行时" if reference=="barycentric" else (
            "迭代还原 HJD 的测站时间，再计算质心光行时" if reference=="heliocentric" else "Astropy Time.tdb + light_travel_time(barycentric)")
        details=[method]
        if scale_override:details.append("时间尺度由用户指定为 "+scale.upper())
        if reference!="barycentric":
            details.append(SITES["sites"][site]["name"] if site else "未提供测站，使用地心近似；测站位置项最多约 21.3 ms")
            details.append("方向已按自行传播" if propagated else "缺少完整自行，使用已给定 ICRS 方向")
        details.extend(notes)
        return dict(time_bjd_tdb=bjd,time_bjd_tdb_start=start,time_bjd_tdb_end=end,time_conversion_status="ok",time_conversion_note="；".join(details),
                    time_bin_days=width,
                    time_native_note=record.get("time_note",""),
                    time_note="保留已发布的原始 BJD；当前绘图已统一为 BJD（TDB）" if reference=="barycentric" else record.get("time_note",""),
                    time_conversion_method=method,time_light_travel_seconds=correction,
                    time_observatory="published barycentre" if reference=="barycentric" else site or "geocenter",
                    time_ephemeris="not required (published barycentric time)" if reference=="barycentric" else "Astropy builtin ERFA",
                    time_scale_adopted=scale.lower(),time_scale_user_override=bool(scale_override),
                    time_direction_propagated=propagated,time_observatory_source=None if reference=="barycentric" else SITES["source"])
    except Exception as exc:
        return {**result,"time_conversion_status":"conversion_failed","time_conversion_note":str(exc)}
