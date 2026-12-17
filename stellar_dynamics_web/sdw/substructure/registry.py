"""Versioned selection criteria; numerical logic is separate from citations."""
from dataclasses import dataclass,asdict,fields
from ..common import fingerprint
from . import VERSION as REGISTRY_VERSION
from .criteria import fields_required
from .derived_features import required_definitions

STRUCTURES={"gse":"GSE","sequoia":"Sequoia","thamnos":"Thamnos","helmi":"Helmi streams",
            "wukong":"Wukong/LMS-1","pontus":"Pontus","shakti":"Shakti","shiva":"Shiva","heracles":"Heracles",
            "mwtd":"Metal-weak thick disk (MWTD)","vmpd":"Very metal-poor disk (VMPD)"}


def cut(field,op,value):return dict(field=field,op=op,value=value)
def between(field,lo,hi):return dict(field=field,op="between",lo=lo,hi=hi)
def all_of(*args):return dict(op="and",args=list(args))
def any_of(*args):return dict(op="or",args=list(args))


@dataclass(frozen=True)
class Criterion:
    criterion_id:str
    structure_id:str
    label:str
    expression:dict
    formula:str
    primary_references:tuple
    compilation_references:tuple=()
    modifications:tuple=()
    plots:tuple=(("jphi","E"),)
    required_chemistry:tuple=()
    criterion_version:str="1.0.0"

    def logic(self):
        result=dict(criterion_id=self.criterion_id,criterion_version=self.criterion_version,
                    expression=self.expression,required_chemistry=self.required_chemistry)
        derived=required_definitions(fields_required(self.expression))
        if derived:result["derived_feature_definitions"]=derived
        return result

    def snapshot(self):
        return asdict(self)

    @classmethod
    def from_snapshot(cls, definition):
        parameters = {f.name: definition[f.name] for f in fields(cls) if f.name in definition}
        parameters["primary_references"] = tuple(definition["primary_reference_ids"])
        parameters["compilation_references"] = tuple(definition.get("compilation_reference_ids", ()))
        parameters["plots"] = tuple(map(tuple, definition["plots"]))
        return cls(**parameters)

CRITERIA=(
    Criterion("gse_li24","gse","Jr–jphi Selection",
              all_of(cut("abs_jphi","lt",500),between("Jr",900,2500),cut("r_apo","lt",40)),
              "abs(jphi) < 500 AND 900 < Jr < 2500 AND r_apo < 40",("feuillet2020","wu2022"),("li2024",),
              ("采用 Li et al. (2024) Table A3 的组合；sqrt(Jr) 的 30–50 转为 Jr 的 900–2500；各边界按本项目任务使用严格不等号。",),(("jphi","Jr"),)),
    Criterion("gse_horta2023","gse","E–jphi Selection",
              all_of(cut("abs_jphi","lt",500),between("E",-160000,-110000)),
              "abs(jphi) < 500 AND -160000 < E < -110000",("horta2023",)),
    Criterion("gse_eccentricity","gse","High Eccentricity",
              all_of(cut("ecc","gt",.7),cut("abs_vphi","lt",100)),
              "ecc > 0.7 AND abs(vphi) < 100",("naidu2020","belokurov2018"),
              modifications=("Belokurov et al. (2018) 提供径向运动和弱旋转的文献依据。"
                             "本项目采用偏心率大于 0.7、方位速度绝对值小于 100 km/s 的联合选区。",),
              plots=(("ecc","vphi"),("ecc",None)),criterion_version="1.1.0"),
    Criterion("sequoia_li24_k19","sequoia","Circularity–Energy Selection",
              all_of(between("eta",-.65,-.4),between("E",-135000,-100000)),
              "-0.65 < eta < -0.4 AND -135000 < E < -100000",("koppelman2019b",),("li2024",),plots=(("jphi","E"),("eta",None))),
    Criterion("sequoia_horta2023_n20","sequoia","Broad Retrograde Region",
              all_of(cut("eta","lt",-.15),cut("jphi","lt",-700),cut("E","gt",-160000)),
              "eta < -0.15 AND jphi < -700 AND E > -160000",("horta2023","naidu2020"),
              modifications=("合并为广义 Sequoia 动力学区域，不加入丰度限制或 Action Diamond。",
                             "Naidu 的备注分区：[Fe/H]>-1.5 为 Arjuna，-2<[Fe/H]<-1.5 为 Sequoia，[Fe/H]<-2 为 I’itoi；不参与本判据。"),
              plots=(("jphi","E"),("eta",None))),
    Criterion("thamnos_li24","thamnos","Circularity–Energy Selection",
              all_of(cut("eta","lt",-.4),between("E",-180000,-160000)),
              "eta < -0.4 AND -180000 < E < -160000",("koppelman2019b","naidu2020"),("li2024",),
              ("不细分 Thamnos 1/2，不添加金属丰度或偏心率条件。",),(("eta","E"),)),
    Criterion("helmi_li24","helmi","Angular Momentum + Sgr Exclusion",
              all_of(between("jphi",750,1700),between("L_perp",1600,3200),cut("abs_B_sgr","gt",10)),
              "750 < jphi < 1700 AND 1600 < L_perp < 3200 AND abs(B_sgr) > 10",("naidu2020","koppelman2019a"),("li2024",),
              ("Sagittarius 空间排除为 Li24 附加选择；B_sgr 是 Sgr 纬度，不是银河纬度 b。",),(("jphi","L_perp"),)),
    Criterion("wukong_horta2023","wukong","Chemo-dynamical Selection",
              all_of(between("jphi",200,1000),between("E",-170000,-120000),between("ecc",.4,.7),cut("abs_z","gt",3),cut("FeH","lt",-1.45)),
              "200 < jphi < 1000 AND -170000 < E < -120000 AND 0.4 < ecc < 0.7 AND abs(z) > 3 AND FeH < -1.45",
              ("horta2023",),modifications=("z 为当前位置，不是 z_max；保留 Fe/H 条件。",),plots=(("jphi","E"),("ecc",None)),required_chemistry=("FeH",)),
    Criterion("wukong_limberg2024","wukong","Inclination–Action Selection",
              all_of(between("jphi",0,1000),cut("E","lt",-115000),cut("Ly_limberg","gt",-2000),
                     cut("action_ratio","gt",.3),between("inclination_limberg",90,120)),
              "0 < jphi < 1000 AND E < -115000 AND Ly_limberg > -2000 AND (Jz-Jr)/(Jr+abs(jphi)+Jz) > 0.3 AND 90 < inclination_limberg < 120",
              ("limberg2024",),modifications=("使用 Limberg 原文 Ly>-2000，修正 Li24 表中 +2000 的印值；不增加能量下限、ecc 或 Fe/H 条件。",
                   r"方位角动量按 $J_{\phi}=-L_z$ 换算为 $0<J_{\phi}<1000$。$L_y$ 与倾角按文献定义，倾角余弦为 $-J_{\phi}/\lvert L\rvert$。"),
              plots=(("inclination_limberg","action_ratio"),("jphi","Ly_limberg"))),
    Criterion("pontus_li24","pontus","Multi-dimensional Orbital Selection",
              all_of(between("E",-172000,-156000),between("jphi",-470,5),between("Jr",245,725),between("Jz",115,545),
                     between("L_perp",390,865),between("ecc",.5,.8),between("r_peri",1,3),between("r_apo",8,13)),
              "-172000 < E < -156000 AND -470 < jphi < 5 AND 245 < Jr < 725 AND 115 < Jz < 545 AND 390 < L_perp < 865 AND 0.5 < ecc < 0.8 AND 1 < r_peri < 3 AND 8 < r_apo < 13",
              ("horta2023","malhan2022"),("li2024",),(r"$J_{\phi}$ 阈值单位为 kpc km/s。",),(("jphi","E"),("Jr","Jz"))),
    Criterion("shakti_malhan_rix2024","shakti","E–jphi Polygon",
              dict(op="polygon",x="jphi",y="E5",vertices=[[1400,-1.66],[800,-1.66],[600,-1.72],[1200,-1.72]]),
              "Inside closed polygon (jphi, E/100000): (1400,-1.66), (800,-1.66), (600,-1.72), (1200,-1.72)",
              ("malhan_rix2024",),modifications=(r"顶点采用顺行 $J_{\phi}>0$ 的约定。斜边包含在选区内。",
                  "原文要求 -2.5≤[M/H]_XP<-1.0，本项目仅使用动力学多边形；[M/H]_XP 不等同任意光谱 Fe/H。",)),
    Criterion("shiva_malhan_rix2024","shiva","E–jphi Polygon",
              dict(op="polygon",x="jphi",y="E5",vertices=[[800,-1.82],[200,-1.82],[-200,-2.00],[400,-2.00]]),
              "Inside closed polygon (jphi, E/100000): (800,-1.82), (200,-1.82), (-200,-2.00), (400,-2.00)",
              ("malhan_rix2024",),modifications=(r"顶点采用顺行 $J_{\phi}>0$ 的约定。斜边包含在选区内。",
                  "原文要求 -2.5≤[M/H]_XP<-1.0，本项目仅使用动力学多边形；[M/H]_XP 不等同任意光谱 Fe/H。",)),
    Criterion("heracles_horta2023","heracles","Full Chemo-dynamical Selection",
              all_of(cut("ecc","gt",.6),between("E",-260000,-200000),cut("FeH","gt",-1.7),
                     any_of(all_of(cut("AlFe","lt",-.07),cut("MgMn","ge",.25)),
                            all_of(cut("AlFe","ge",-.07),dict(op="linear_ge",field="MgMn",other="AlFe",slope=4.25,intercept=.5475)))),
              "ecc > 0.6 AND -260000 < E < -200000 AND FeH > -1.7 AND ((AlFe < -0.07 AND MgMn >= 0.25) OR (AlFe >= -0.07 AND MgMn >= 4.25*AlFe+0.5475))",
              ("horta2023",),modifications=("化学选区满足两个分支中的任意一个。",
                  "关联名称：Kraken、Koala、Low-energy GC group；后续综合名称 LKH（Low-energy–Kraken–Heracles，Massari et al. 2026）；名称备注不生成重复判据。"),
              plots=(("ecc","E"),("AlFe","MgMn")),required_chemistry=("FeH","AlFe","MgMn")),
    Criterion("mwtd_project_beers2014","mwtd","Prograde Low-eccentricity Disk Selection",
              all_of(cut("jphi","gt",0),cut("ecc","lt",.4),cut("z_max","lt",3),cut("FeH","lt",-.8)),
              "jphi > 0 AND ecc < 0.4 AND z_max < 3 AND FeH < -0.8",("beers2014",),
              modifications=(r"按用户指定的四条件实现。$J_{\phi}$ 顺行为正，ecc=ec，z_max=zmax 为轨道最大绝对高度（kpc）。",
                  "Beers et al. (2014) 讨论了 e<0.4、Zmax≤3 kpc 和约 -1.8<[Fe/H]≤-0.8 的 MWTD。此处保留 [Fe/H]<-0.8 而不加下限，另明确要求顺行，采用严格 zmax<3；属于项目选区，不声称逐字复现原文完整分类。",
                  "允许与 VMPD 或其他判据重叠，不按金属丰度分区强制互斥。"),
              plots=(("ecc","z_max"),("jphi","ecc"),("FeH",None)),required_chemistry=("FeH",)),
    Criterion("vmpd_zhang2024","vmpd","Eccentricity–Height–Velocity Selection",
              all_of(between("ecc",.25,.60),cut("z_max","lt",3),cut("vphi","gt",-200),
                     cut("v_lsr_zhang2024","lt",180),cut("FeH","lt",-2)),
              "0.25 < ecc < 0.60 AND z_max < 3 AND vphi > -200 AND sqrt(vx**2+(vy-V_LSR)**2+vz**2) < 180 AND FeH < -2",
              ("zhang2024",),modifications=(
                  "采用 Zhang et al. (2024) §4.1.2 / Table C1 的运动学选区，并按用户指定显式要求 [Fe/H]<-2。",
                  r"原文 Toomre 平方和与 180 km/s 的量纲不一致。用户已确认按速度模 $<180\ \mathrm{km\,s^{-1}}$ 实现，等价于平方和 $<32400\ (\mathrm{km/s})^2$。",
                  "采用右手系的柱坐标速度 vphi，顺行为负。速度条件为 vphi>-200 km/s。",
                  r"Toomre 中心采用子结构参考计算的 $V_{\mathrm{LSR}}$。",
                  "在项目统一 McMillan2017 参考配置下逐 MC 行应用选区。MWTD 与 VMPD 可以重叠。"),
              plots=(("ecc","z_max"),("vy","v_xz_zhang2024"),("vphi",None),("FeH",None)),
              required_chemistry=("FeH",),criterion_version="1.2.0"),
)
BY_ID={c.criterion_id:c for c in CRITERIA}
assert len(BY_ID)==len(CRITERIA) and set(STRUCTURES)=={c.structure_id for c in CRITERIA}


def logic_hash(criteria=CRITERIA):return fingerprint([c.logic() for c in criteria])
