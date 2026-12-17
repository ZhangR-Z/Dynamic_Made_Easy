"""Names are the actual outputs of dyn_agama_MC.py and Action_agama_MC.py."""
FIELDS = {
    "ra": ("ICRS 赤经", "deg", "RA"), "dec": ("ICRS 赤纬", "deg", "DEC"),
    "delta_ra_star": ("赤经切平面扰动 Δα cosδ", "mas", ""),
    "delta_dec": ("赤纬扰动", "mas", ""),
    "parallax_sample": ("Gaia 分支的未减零点视差抽样", "mas", ""),
    "parallax_corrected_sample": ("已减零点的抽样视差", "mas", ""),
    "distance": ("采用的日心距离", "kpc", "dsun,d"),
    "distance_raw_sample": ("自定义距离原始抽样值，含非正或溢出的失败行", "kpc", ""),
    "distance_modulus": ("已改正消光的距离模数，直接抽样或由同行距离换算", "mag", "dmod,distmod"),
    "log10_distance": ("log10(d/kpc)，由同行有效距离换算", "dex", "logd"),
    "pmra": ("μ_α*=μα cosδ", "mas/yr", ""), "pmdec": ("μδ", "mas/yr", ""),
    "rv": ("最终视向速度抽样，远离为正", "km/s", "vrad"),
    "rv_prior_mean": ("按同行抽样方向计算的日心 RV 先验中心", "km/s", ""),
    "rv_gsr_prior_sample": ("缺 RV 先验的 GSR 视向速度抽样，σ=120 km/s", "km/s", ""),
    "l": ("银经", "deg", "gl"), "b": ("银纬", "deg", "gb"),
    "x": ("银心 X；太阳位于 -R0", "kpc", "xgc"),
    "y": ("银心 Y；朝银盘旋转方向", "kpc", "ygc"),
    "z": ("银心 Z；朝北银极", "kpc", "zgc"),
    "R": ("银心柱半径", "kpc", ""), "rgc": ("银心球半径", "kpc", "r"),
    "vx": ("X 速度；朝银心为正", "km/s", "u"),
    "vy": ("Y 速度", "km/s", "v"), "vz": ("Z 速度", "km/s", "w"),
    "vR": ("柱坐标径向速度；向外为正", "km/s", ""),
    "vPhi": ("柱坐标方位速度，顺行为负", "km/s", "vphi"),
    "E": ("单位质量轨道总能量", "(km/s)^2", "energy"),
    "jphi": ("规定为-Lz，顺行为正", "kpc km/s", "jp"),
    "jr": ("径向动作量 J_R", "kpc km/s", "J_R"),
    "jz": ("垂直动作量 J_z", "kpc km/s", "J_z"),
    "circ": ("jphi/|L_circ(E)|；顺行为正", "1", "circularity"),
    "rperi": ("积分中球半径最小值", "kpc", "rper"),
    "rapo": ("积分中球半径最大值", "kpc", ""),
    "ec": ("(rapo-rperi)/(rapo+rperi)", "1", "ecc,eccentricity"),
    "a": ("(rapo+rperi)/2", "kpc", ""),
    "Rmin": ("积分中柱半径最小值", "kpc", ""),
    "Rmax": ("积分中柱半径最大值", "kpc", ""),
    "zmax": ("积分中 |z| 最大值", "kpc", ""),
    "integration_time": ("实际积分时长", "kpc/(km/s)", ""),
}
DYNAMICS = ["x", "y", "z", "R", "rgc", "vx", "vy", "vz", "vR", "vPhi", "E", "jphi", "circ", "rperi", "rapo", "ec", "a", "Rmin", "Rmax", "zmax"]
ACTIONS = ["jr", "jz"]
ASTROMETRY = ["ra", "dec", "parallax", "pmra", "pmdec"]
CORRELATIONS = [f"{a}_{b}_corr" for i, a in enumerate(ASTROMETRY) for b in ASTROMETRY[i+1:]]


def label(name):
    info = FIELDS.get(name, (name, "", ""))
    return f"{name} · {info[0]} [{info[1]}]"
