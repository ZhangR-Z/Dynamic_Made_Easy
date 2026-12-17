import configparser
import hashlib
import numpy as np
import agama
from pathlib import Path
from .paths import APP

MODELS = {
    "McMillan2017": {"file": "McMillan17.ini", "reference": "https://doi.org/10.1093/mnras/stw2759",
                     "description": "McMillan 2017 最佳轴对称模型；本地 Agama 原始参数，不随太阳参数缩放"},
    "MWPotential2014": {"file": "MWPotential2014.ini", "reference": "https://doi.org/10.1088/0067-0049/216/2/29",
                        "description": "Bovy 2015；Agama 随附物理单位版本（8 kpc、220 km/s 归一化），直接加载，不经其他库转换"},
    "Cautun2020": {"file": "Cautun20.ini", "reference": "https://doi.org/10.1093/mnras/staa1017",
                   "description": "Cautun et al. 2020；含收缩暗晕与 CGM，本地多极系数文件；静态轴对称近似"},
    "PriceWhelan2017": {"file": "PriceWhelan17.ini", "reference": "https://doi.org/10.21105/joss.00388",
                        "description": "Gala MilkyWayPotential 的 Agama 随附实现；盘、核球、核、NFW 晕；静态轴对称模型"},
    "PriceWhelan2022": {"file": "PriceWhelan22.ini",
                        "reference": "https://gala.adrian.pw/en/v1.10.0/api/gala.potential.potential.MilkyWayPotential2022.html",
                        "description": "Agama 随附 MilkyWayPotential22；三项 Miyamoto–Nagai 指数盘近似、Hernquist 核球与核、NFW 晕；静态轴对称模型；2022 为模型版本名"},
}
SOLAR = {
    "项目当前方案": {"R0": 8.21, "z0": .0208, "U": 11.1, "V": 245.34, "W": 7.25,
                   "vlsr": 233.1, "Vpec": 12.24,
                   "source": "原脚本；Schönrich et al. 2010 本动 (11.1,12.24,7.25) + V_LSR=233.1；R0=8.21；z0=0.0208"},
    "Astropy v4.0 数值预设": {"R0": float(np.sqrt(8.122**2-.0208**2)), "z0": .0208, "U": 12.9, "V": 245.6, "W": 7.78,
                           "galcen_distance": 8.122,
                           "source": "Astropy galactocentric_frame_defaults v4.0：三维 galcen_distance=8.122 kpc 转换为项目平面 R0；v_sun=(12.9,245.6,7.78) km/s。仅借用数值，仍使用项目坐标转换"},
}


def preset_path(name):
    return APP / "config" / "potentials" / MODELS[name]["file"]


def model_spec(name, custom_text=None):
    if name == "自定义":
        parse_custom(custom_text or "")
        text, meta = custom_text, {"description": "用户提供的静态轴对称 Agama 参数；由用户负责物理适用性", "reference": "用户自定义"}
    else:
        meta = MODELS[name]
        text = preset_path(name).read_text(encoding="utf-8")
    return {"name": name, "ini_text": text, "sha256": hashlib.sha256(text.encode()).hexdigest(),
            "units": {"length": "kpc", "velocity": "km/s", "mass": "Msun"}, **meta}


def parse_custom(text):
    parser = configparser.ConfigParser(interpolation=None)
    parser.read_string(text)
    if not parser.sections():
        raise ValueError("自定义势需要 [Potential ...] 配置段")
    allowed_types = {"disk", "spheroid", "miyamotonagai", "nfw", "dehnen", "plummer", "isochrone", "perfectellipsoid"}
    allowed_keys = {"mass", "densitynorm", "surfacedensity", "scaleradius", "scaleheight", "axisratioz", "axisratioy",
                    "gamma", "beta", "alpha", "outercutoffradius", "innercutoffradius", "cutoffstrength", "sersicindex"}
    components = []
    for section in parser.sections():
        if not section.lower().startswith("potential"):
            raise ValueError("仅允许 Potential 配置段")
        data = dict(parser[section])
        kind = data.pop("type", "")
        if kind.lower() not in allowed_types:
            raise ValueError(f"未支持或未验证的自定义势类型 {kind}")
        if not data.keys() <= allowed_keys:
            raise ValueError(f"不支持配置键 {data.keys()-allowed_keys}；不允许外部文件、旋转势或代码")
        comp = {"type": kind}
        for key, value in data.items():
            x = float(value)
            if not np.isfinite(x):
                raise ValueError("自定义势参数必须有限")
            comp[key] = x
        if comp.get("axisratioy", 1) != 1:
            raise ValueError("当前动作量方法仅支持轴对称势 (axisRatioY=1)")
        components.append(comp)
    return components


def load_potential(spec, snapshot=None):
    agama.setUnits(length=1, velocity=1, mass=1)
    agama.setNumThreads(1)
    if spec["name"] == "自定义":
        pot = agama.Potential(*[agama.Potential(**c) for c in parse_custom(spec["ini_text"])])
    else:
        # Always load the run snapshot, not mutable external settings.
        if snapshot is None:
            from .paths import RUNTIME
            snapshot = RUNTIME / "cache" / (spec["sha256"] + ".ini")
        Path(snapshot).write_text(spec["ini_text"])
        pot = agama.Potential(str(snapshot))
    check_potential(pot)
    finder = agama.ActionFinder(pot)
    # A fixed 220 km/s probe could be unbound in an otherwise valid low-mass
    # custom potential. Scale the probe to this potential's own circular speed.
    force=np.asarray(pot.force([-8.,0,.03]))
    vc=np.sqrt(max(0.,8.*force[0]))
    test = np.asarray(finder([-8., 0, .03, 0., .8*vc, .01*vc]))
    if test.shape != (3,) or not np.isfinite(test).all():
        raise ValueError("该势的动作量探针失败；拒绝静默改用其他势")
    return pot, finder


def check_potential(pot):
    p = np.array([[r, 0, z] for r in [1., 3., 8., 20.] for z in [0., .4]])
    force = np.asarray(pot.force(p))
    rotated = np.column_stack([-p[:,1], p[:,0], p[:,2]])
    expected = np.column_stack([-force[:,1], force[:,0], force[:,2]])
    if not np.isfinite(force).all() or not np.allclose(pot.force(rotated), expected, atol=1e-3, rtol=2e-4):
        raise ValueError("势的力未通过有限值/轴对称检查；不支持当前动作量方法")
    return {"R_kpc": p[:,0].tolist(), "z_kpc": p[:,2].tolist(), "force": force.tolist()}
