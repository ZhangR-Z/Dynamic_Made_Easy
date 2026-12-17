"""Published spectral S/N values; never infer S/N from RV precision."""
from .common import number


def spectral_snr(record):
    raw=record.get("raw") or {}
    survey,release=record["survey"],record["release"]
    values={}
    def published(key,band,meaning,row=raw):
        value=number(row.get(key))
        if value is not None and value>=0:
            item=dict(value=value,band=band,field=key,definition=meaning)
            values[key if key not in values else band+":"+key]=item
            return item
    chosen=None
    if survey=="Gaia":
        if record.get("observation_id")=="main":
            measured=published("rvs_spec_sig_to_noise","RVS","合并 RVS 光谱的 flux/flux_error 中值")
            expected=published("rv_expected_sig_to_noise","RVS","RV 所用 CCD 光谱组合的预期 S/N（目录定义）")
            chosen=measured or expected
        else:
            chosen=published("expected_sig_to_noise","RVS","本次 transit 所用 CCD 光谱组合的预期 S/N")
    elif survey=="LAMOST":
        if "MRS" in release:
            products=record.get("related_products") or [raw]
            by_band={}
            for row in products:
                band=str(row.get("band","")).upper()
                if band in {"B","R"}:
                    by_band[band]=published("snr",band,"MRS "+band+" 波段目录 S/N；中分辨率未定义 g 波段",row)
            chosen=by_band.get("B") or by_band.get("R")
        else:
            for band in "ugriz":
                item=published("snr"+band,band,band+" 波段每像素 S/N 的中值")
                if band=="g":chosen=item
    elif survey=="DESI":
        for band in ["b","r","z"]:
            item=published("sn_"+band,band.upper(),"RVSpecfit "+band.upper()+" arm 每像素 S/N 的中值")
            if band=="b":chosen=item
    elif survey=="APOGEE":
        chosen=published("snr","H","本次 visit 光谱的每像素 S/N")
    elif survey=="GALAH":
        for i in range(1,5):
            item=published("snrc"+str(i)+"iraf","CCD"+str(i),"GALAH CCD"+str(i)+" 每像素平均 S/N")
            if i==3:chosen=item
    return dict(snr=chosen["value"] if chosen else None,snr_band=chosen["band"] if chosen else "",
                snr_field=chosen["field"] if chosen else "",snr_definition=chosen["definition"] if chosen else "目录未提供对应光谱的 S/N",
                snr_values=values)
