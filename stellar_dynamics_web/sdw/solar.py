"""Observer parameters with explicit literature references.

U points toward the Galactic centre, V with rotation, W to the north pole.
Total-velocity presets are distinct from peculiar-velocity presets.
"""
from copy import deepcopy
import math
from .common import number

MCMILLAN = "https://arxiv.org/abs/1608.00971"

R0_OPTIONS = {
    "mcmillan_best": dict(value=8.21, label="8.21 kpc（McMillan 2017，表 3 最佳拟合）", source="McMillan 2017，表 3 最佳拟合", reference=MCMILLAN),
    "mcmillan_mean": dict(value=8.20, label="8.20 kpc（McMillan 2017，后验均值）", source="McMillan 2017，表 2/6 后验均值", reference=MCMILLAN),
    "bovy2015": dict(value=8.00, label="8.00 kpc（Bovy 2015，MWPotential2014 参考尺度）", source="Bovy 2015，MWPotential2014 的参考尺度，并非新的独立测距", reference="https://arxiv.org/abs/1412.3451"),
    "gravity2019": dict(value=8.178, label="8.178 kpc（GRAVITY Collaboration 2019）", source="GRAVITY Collaboration 2019，S2 轨道测距", reference="https://arxiv.org/abs/1904.05721"),
    "reid2019": dict(value=8.15, label="8.15 kpc（Reid et al. 2019，脉泽测距）", source="Reid et al. 2019", reference="https://arxiv.org/abs/1910.03357"),
    "custom": dict(value=None, label="用户自定义", source="用户提供", reference=None),
}
Z0_OPTIONS = {
    "bennett2019": dict(value=.0208, label="0.0208 kpc（Bennett & Bovy 2019）", source="Bennett & Bovy 2019，20.8 pc", reference="https://arxiv.org/abs/1809.03507"),
    "juric2008": dict(value=.025, label="0.025 kpc（Jurić et al. 2008）", source="Jurić et al. 2008，约 25 pc", reference="https://arxiv.org/abs/astro-ph/0510520"),
    "mcmillan_software": dict(value=.014, label="0.014 kpc（McMillan 2017，附录采用值）", source="McMillan 2017，附录中的太阳高度采用值（14 pc）", reference=MCMILLAN),
    "custom": dict(value=None, label="用户自定义", source="用户提供", reference=None),
}
VLSR_OPTIONS = {
    "mcmillan_best": dict(value=233.1, label="233.1 km/s（McMillan 2017，表 3 最佳拟合）", source="McMillan 2017，表 3 最佳拟合", reference=MCMILLAN),
    "mcmillan_mean": dict(value=232.8, label="232.8 km/s（McMillan 2017，后验均值）", source="McMillan 2017，表 2/6 后验均值", reference=MCMILLAN),
    "iau1985": dict(value=220., label="220 km/s（IAU 1985；Kerr & Lynden-Bell 1986）", source="IAU 1985 标准；Kerr & Lynden-Bell 1986", reference="https://doi.org/10.1093/mnras/221.4.1023"),
    "reid2019": dict(value=236., label="236 km/s（Reid et al. 2019）", source="Reid et al. 2019", reference="https://arxiv.org/abs/1910.03357"),
    "eilers2019": dict(value=229., label="229 km/s（Eilers et al. 2019）", source="Eilers et al. 2019", reference="https://arxiv.org/abs/1810.09466"),
    "custom": dict(value=None, label="用户自定义", source="用户提供", reference=None),
}
MOTION_OPTIONS = {
    "schoenrich": dict(values=[11.1,12.24,7.25], mode="peculiar", label="(11.1, 12.24, 7.25)（Schönrich et al. 2010）", source="Schönrich, Binney & Dehnen 2010", reference="https://arxiv.org/abs/0912.3693"),
    "law": dict(values=[9.,12.,7.], mode="peculiar", label="(9, 12, 7)（Law & Majewski 2010）", source="Law & Majewski 2010", reference="https://arxiv.org/abs/1003.1132"),
    "hogg": dict(values=[10.1,4.,6.7], mode="peculiar", label="(10.1, 4, 6.7)（Hogg et al. 2005）", source="Hogg et al. 2005", reference="https://arxiv.org/abs/astro-ph/0505057"),
    "dehnen": dict(values=[10.,5.25,7.17], mode="peculiar", label="(10, 5.25, 7.17)（Dehnen & Binney 1998）", source="Dehnen & Binney 1998", reference="https://doi.org/10.1046/j.1365-8711.1998.01600.x"),
    "fei": dict(values=[11.69,10.16,7.67], mode="peculiar", label="(11.69, 10.16, 7.67)（Wang et al. 2021）", source="Wang et al. 2021", reference="https://arxiv.org/abs/2103.10232"),
    "bovy": dict(values=[11.1,30.24*8.,7.2], mode="total", label="总速度 (11.1, 241.92, 7.2)（Bovy et al. 2012；Schönrich et al. 2010）", source="Bovy et al. 2012（总 V 的换算）；Schönrich et al. 2010（U、W）", reference="https://arxiv.org/abs/1209.0759", additional_references=["https://arxiv.org/abs/0912.3693"], note="此项为银心总速度，不再加 VLSR。V = 30.24 × 8 = 241.92 km/s，采用参考 R0=8 kpc；U=11.1、W≈7.2 km/s。"),
    "custom_peculiar": dict(values=None, mode="peculiar", label="用户自定义本动速度", source="用户提供", reference=None),
    "custom_total": dict(values=None, mode="total", label="用户自定义银心总速度", source="用户提供", reference=None),
}


def _scalar(options, key, custom, name):
    info=deepcopy(options[key])
    value=custom if key=="custom" else info["value"]
    if value is None or not math.isfinite(float(value)):
        raise ValueError(f"{name} 必须是有限数值")
    info["value"]=float(value)
    return float(value),info


def solar_spec(r0_key="mcmillan_mean",z0_key="bennett2019",motion_key="schoenrich",vlsr_key="mcmillan_mean",
               *,r0_custom=None,z0_custom=None,uvw_custom=None,vlsr_custom=None):
    r0,r0_info=_scalar(R0_OPTIONS,r0_key,r0_custom,"R0")
    z0,z0_info=_scalar(Z0_OPTIONS,z0_key,z0_custom,"z0")
    if r0<=0:
        raise ValueError("R0 必须为正")
    motion=deepcopy(MOTION_OPTIONS[motion_key])
    values=uvw_custom if motion_key.startswith("custom_") else motion["values"]
    if values is None or len(values)!=3 or not all(math.isfinite(float(v)) for v in values):
        raise ValueError("太阳 UVW 速度需要三个有限数值")
    u,v,w=map(float,values)
    motion["values"]=[u,v,w]
    if motion["mode"]=="peculiar":
        vlsr,vlsr_info=_scalar(VLSR_OPTIONS,vlsr_key,vlsr_custom,"VLSR")
        if vlsr<=0:
            raise ValueError("VLSR 必须为正")
        vpec=v
        v=vlsr+vpec
        peculiar=[u,vpec,w]
    else:
        vlsr,vpec,peculiar=None,None,None
        vlsr_info=dict(source="所选 UVW 是银心总速度，未另加 VLSR",value=None)
    selections=dict(R0=r0_key,z0=z0_key,motion=motion_key,VLSR=vlsr_key if vlsr is not None else None)
    references=dict(R0=r0_info,z0=z0_info,motion=motion,VLSR=vlsr_info)
    return dict(R0=r0,z0=z0,U=u,V=v,W=w,vlsr=vlsr,Vpec=vpec,
                peculiar_velocity_kms=peculiar,velocity_mode=motion["mode"],
                position_xyz_kpc=[-r0,0.,z0],velocity_xyz_kms=[u,v,w],
                selections=selections,references=references,preset="独立选择的太阳参数",
                source="；".join(info["source"] for info in references.values()),
                units={"R0":"kpc","z0":"kpc","U":"km/s","V":"km/s","W":"km/s","vlsr":"km/s","Vpec":"km/s"},
                conventions="右手银心坐标；太阳 (-R0,0,z0)；U 朝银心，V 朝旋转，W 朝北银极；本动只加一次 VLSR",
                fixed_parameters=True,uncertainties_sampled=False)


def selected_vlsr(config):
    value = number((config.get("solar") or {}).get("vlsr"))
    return value if value is not None and value > 0 else None
