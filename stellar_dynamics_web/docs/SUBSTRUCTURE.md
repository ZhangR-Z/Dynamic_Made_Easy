# Galactic Substructure Association 使用与科学约定

本模块对**当前结果中的同一批联合 MC 行**逐条执行 11 个子结构或盘族群、15 套判据。角动量采用顺行为正的 `jphi`，方位速度采用顺行为负的 `vphi`。VMPD 的 Toomre 中心采用子结构参考动力学的 VLSR。结果既可来自已保存运行，也可来自未保存的内存计算。

结果称为 **MC Criterion Compatibility Fraction（MC 判据相容率）**。不同判据可能重叠，不能把相容率解释成经过校准的物理成员后验概率。

## 网页入口

启动命令与依赖不变，没有安装或升级依赖：

```bash
cd Dynamic_Made_Easy
./start.sh
```

1. 在“已保存结果与 MC 绘图”加载已有运行，或导入运行 ZIP。也可在新增区域导入本程序格式的联合 MC Parquet。
2. 在原 MC 结果下方找到 **Galactic Substructure Association**。可折叠输入化学丰度；不需要化学的 11 套判据可直接运行。Wukong-H23、Heracles-H23、MWTD、VMPD 共 4 套需要化学数据。加载旧版 13 套结果时，点击“执行子结构关联”即可复用参考特征缓存生成新版，旧文件保留。
3. 点击“执行子结构关联”。后台独立进程显示进度；相同输入和配置读取缓存。已有任务时不会重复启动。
4. 按 All 或某个子结构筛选，打开 Criterion Details / References 查看公式、原始文献、整理来源、修改和失败数。
5. 点击“绘制已保存的判据结果”生成图形。切换结构、投影、显示点数不会积分轨道或抽样观测。散点可交互缩放、悬停查看 sample_id。
6. 按需导出 HTML / PNG。下方原有单项下载和整次运行 ZIP 自动包含新增文件；重新加载运行或 ZIP 可以恢复分析。

直接导入联合 MC 时，必须含同行 `ra, dec, distance, pmra, pmdec, rv`（也接受 `radial_velocity` 列名），单位分别为 deg、deg、kpc、mas/yr、mas/yr、km/s。可含唯一 sample_id；缺失时只按该**单一联合表**的行序建立稳定索引，不推断独立数组之间的对应。source_id 必须为字符串。缺少原始实现的可信元数据时强制参考配置重算，不凭势名称复用上传的能量或作用量。

## 主配置与参考配置

`analysis_profile` 仍是用户主计算条件。`substructure_reference_profile` 固定为 `mcmillan17-li24-project-v1`：

| 参数 | 固定值 |
|---|---:|
| 势 | 本地 Agama 随附 `McMillan17.ini` 的完整快照及 SHA256 |
| R0 / z0 | 8.2 / 0.0208 kpc |
| U / V 本动 / W | 11.1 / 12.24 / 7.25 km/s |
| VLSR | 232.8 km/s |
| 太阳总速度 | (11.1, **245.04**, 7.25) km/s |
| 积分设置 | dop853；accuracy=1e-8；10 个周期；最长 20 kpc/(km/s) |
| 周期时钟 | `Tcirc(min(E,-100))`，沿用项目已实现的方法 |
| 能量 | 单位质量 E=Phi+v²/2，(km/s)²，McMillan 势 Phi(∞)=0，不平移能量零点 |
| Agama 单位 | length=1 kpc，velocity=1 km/s，mass=1 Msun |

参考太阳条件按任务指定的 [Li et al. (2024)](https://doi.org/10.1093/mnras/stad3817) 设置；本动对应 Schönrich et al. (2010)，z0 对应 Bennett & Bovy (2019)，势参考 [McMillan (2017)](https://doi.org/10.1093/mnras/stw2759)。势参数固定，R0 不会对势归一化重新缩放。

情况 A：完整 INI、单位、太阳五维位置/总速度参数、积分设置、相关原始文件和适配器哈希、数值依赖版本均相同时复用主计算结果。还检查 jphi 与同行位置速度的角动量是否一致。

情况 B：任一必要条件不同或未提供可信元数据时，将同一行 `(ra,dec,distance,pmra,pmdec,rv)` 传给现有 `sdw.science.compute_shared`。这只重做参考条件下的坐标与动力学计算，不调用 MC 抽样器。比较逐行输入摘要及独立 inputs/samples Parquet，保留 sample_id 和失败行；主结果不改写。

统一显示：**Criteria evaluated in the unified McMillan2017 reference configuration**。这不是严格复现每篇论文各自的势、太阳参数、轨道积分长度或选择顺序。

## 坐标、字段与单位

原生位置/速度保持项目已有方法：右手银心坐标，太阳 `(-R0,0,z0)`，X 朝银心、Y 朝盘旋转、Z 朝北；位置含 z0/R0 倾斜，但原速度旋转没有同样倾斜。本模块不改这一已有方法。原生 `r×v` 的顺行 Lz 为负。原始大小写字段完整保留，新增统一字段如下：

| 新字段 | 真实来源 / 定义 | 单位 |
|---|---|---|
| E / E5 | 原 E / E÷100000 | (km/s)² / 10⁵ (km/s)² |
| Lx_native, Ly_native, Lz_native | 同行 `(x,y,z) × (vx,vy,vz)` | kpc km/s |
| Lx, Ly, Lz | **完整**相空间反射 M=diag(-1,1,1)，由 `(Mr)×(Mv)=det(M) M(r×v)` 得到 `(Lx_native,-Ly_native,-Lz_native)` | kpc km/s |
| L_perp | hypot(Lx,Ly)，向量变换前后不变 | kpc km/s |
| Jr / Jz | 原 jr / jz | kpc km/s |
| jphi / abs_jphi | `jphi = -Lz_native`，顺行为正。绝对值用于相应判据 | kpc km/s |
| eta | 原 circ，等于 jphi / abs(Lcirc(E)) | 1 |
| ecc | 原 ec，(rapo−rperi)/(rapo+rperi) | 1 |
| r_peri / r_apo / z_max | 原 rperi / rapo / zmax | kpc |
| z | 当前采样位置的 z，绝不替换成 zmax | kpc |
| B_sgr | 右手 Sagittarius 坐标纬度，**不是 b** | deg |
| Ly_limberg | 文献采用的 Ly_native | kpc km/s |
| inclination_limberg | acos(−jphi / norm(L_native)) | deg |
| action_ratio | (Jz−Jr)/(Jr+abs(jphi)+Jz) | 1 |
| vphi / abs_vphi | `vphi = (x·vy−y·vx)/hypot(x,y)` 及其绝对值。右手系的顺行速度为负 | km/s |
| v_xz_zhang2024 | hypot(vx,vz)，Toomre 图的垂直轴 | km/s |
| v_lsr_zhang2024 | sqrt(vx²+(vy−VLSR)²+vz²) | km/s |
| v_lsr2_zhang2024 | vx²+(vy−VLSR)²+vz² | (km/s)² |

判据和投影统一使用 `jphi=-Lz_native`，顺行 `jphi>0`。方位速度 `vphi` 从同一右手银心相空间计算，顺行 `vphi<0`。原生和转换后的完整向量均可在参考特征中查看。

`B_sgr` 的定义链是 Li24 → [Cunningham et al. (2023), §II.1](https://arxiv.org/html/2307.08730#S2.SS1) → [Vasiliev et al. (2021)](https://doi.org/10.1093/mnras/staa3673)。采用 Galactic→Sagittarius 的 Euler 旋转（183.75°,76.54°,194.111534°）和右手反射约定，与官方 [Gala SagittariusVasiliev21 实现](https://github.com/adrn/gala/blob/main/src/gala/coordinates/sgr.py) 一致，不新增 Gala 依赖。独立球面极点公式也验证同一 B；Sgr 核心 (l,b)=(5.6°,−14.2°) 得 B≈1.527823°。这里只用于 Helmi 排除条件，没有实现 Sgr 成员分析。

Limberg 的原生角动量区间等价于 `0 < jphi < 1000`。其倾角仍由原生向量计算，余弦为 `-jphi / norm(L_native)`。[Limberg et al. (2024) 最终稿 §2](https://arxiv.org/html/2308.13702v3)

## 15 套判据及引用

表中单位 E 为 (km/s)²，L/J 为 kpc km/s，距离为 kpc，角度为 deg，丰度为 dex。所有普通区间按任务使用严格不等号。Li24 整理来源单独标注，主要参考文献不是内部 ID。

| 结构 / 网页方法 | Primary references | 完整采用条件 |
|---|---|---|
| GSE — Jr–jphi Selection | [Feuillet et al. 2020](https://doi.org/10.1093/mnras/staa1888)；[Wu et al. 2022](https://doi.org/10.3847/1538-4357/ac31ac) | abs(jphi)<500；900<Jr<2500；r_apo<40。整理：Li24 Table A3 |
| GSE — E–jphi Selection | [Horta et al. 2023](https://doi.org/10.1093/mnras/stac3179) | abs(jphi)<500；−160000<E<−110000 |
| GSE — High Eccentricity | [Naidu et al. 2020](https://doi.org/10.3847/1538-4357/abaef4)；[Belokurov et al. 2018](https://ui.adsabs.harvard.edu/abs/2018MNRAS.478..611B) | 本项目逐行要求 ecc>0.7 且 abs(vphi)<100 km/s |
| Sequoia — Circularity–Energy Selection | [Koppelman et al. 2019b](https://doi.org/10.1051/0004-6361/201936738) | −0.65<eta<−0.4；−135000<E<−100000。整理：Li24 |
| Sequoia — Broad Retrograde Region | Horta2023；Naidu2020 | eta<−0.15；jphi<−700；E>−160000 |
| Thamnos — Circularity–Energy Selection | Koppelman2019b；Naidu2020 | eta<−0.4；−180000<E<−160000。整理：Li24 |
| Helmi streams — Angular Momentum + Sgr Exclusion | Naidu2020；[Koppelman et al. 2019a](https://doi.org/10.1051/0004-6361/201834769) | 750<jphi<1700；1600<L_perp<3200；abs(B_sgr)>10。整理与附加 Sgr 排除：Li24 |
| Wukong/LMS-1 — Chemo-dynamical Selection | Horta2023 | 200<jphi<1000；−170000<E<−120000；0.4<ecc<0.7；abs(z)>3；FeH<−1.45 |
| Wukong/LMS-1 — Inclination–Action Selection | [Limberg et al. 2024](https://doi.org/10.1093/mnras/stae969) | 0<jphi<1000；E<−115000；**Ly_limberg>−2000**；action_ratio>0.3；90<inclination_limberg<120 |
| Pontus — Multi-dimensional Orbital Selection | Horta2023；[Malhan 2022](https://doi.org/10.3847/2041-8213/ac67da) | −172000<E<−156000；−470<jphi<5；245<Jr<725；115<Jz<545；390<L_perp<865；0.5<ecc<0.8；1<r_peri<3；8<r_apo<13。整理：Li24 |
| Shakti — E–jphi Polygon | [Malhan & Rix 2024](https://doi.org/10.3847/1538-4357/ad1885) | 闭多边形 (jphi,E5) 的顶点为 (1400,−1.66)、(800,−1.66)、(600,−1.72)、(1200,−1.72) |
| Shiva — E–jphi Polygon | Malhan & Rix2024 | 闭多边形 (jphi,E5) 的顶点为 (800,−1.82)、(200,−1.82)、(−200,−2.00)、(400,−2.00) |
| Heracles — Full Chemo-dynamical Selection | Horta2023 §2.1.2 | ecc>0.6；−260000<E<−200000；FeH>−1.7；**((AlFe<−0.07 AND MgMn≥0.25) OR (AlFe≥−0.07 AND MgMn≥4.25AlFe+0.5475))** |
| Metal-weak thick disk (MWTD) — Prograde Low-eccentricity Disk Selection | [Beers et al. 2014](https://doi.org/10.1088/0004-637X/794/1/58)，项目采用版本 | jphi>0；ecc<0.4；z_max<3；FeH<−0.8，无金属丰度下限 |
| Very metal-poor disk (VMPD) — Eccentricity–Height–Velocity Selection | [Zhang et al. 2024](https://doi.org/10.3847/1538-4357/ad31a6)，§4.1.2 / Table C1 | 0.25<ecc<0.60；z_max<3；vphi>−200；sqrt(vx²+(vy−VLSR)²+vz²)<180；FeH<−2 |

GSE 的 Jr–jphi–远心点组合采用 [Li24 Table A3](https://academic.oup.com/view-large/433401357) 的整理版本。High Eccentricity 的 100 km/s 上限是本项目的操作阈值。Belokurov et al. (2018) 提供径向各向异性与弱旋转的文献依据。旧版 High Eccentricity 结果显示运行当时保存的判据和引文。

不增加其他结构/判据：不加入 Action Diamond、DTG 或 Sgr 轨迹；Thamnos 不细分；Sequoia 的 Arjuna/I’itoi 丰度分区仅备注。Shakti/Shiva 不加入原文 XP 金属丰度限制，并明确 [M/H]_XP 不是任意光谱 [Fe/H]。Pontus 不加入额外 FeH。Heracles 的 Kraken、Koala、Low-energy GC group、后续 LKH/Massari2026 仅为任务指定的名称备注，不生成额外判据；本次未独立核查 LKH 的后续命名文献。

MWTD 和 VMPD 的选区可以重叠。MWTD 按用户指定的四条件实施。VMPD 采用速度模小于 180 km/s，中心取子结构参考配置的 VLSR。[盘族群判据](DISK_CRITERIA.md)

## 化学输入与判据命中

Chemical Abundances 支持 FeH、AlFe、MgMn，或由 MgFe−MnFe 逐样本推导。输入误差时采用联合高斯；可提供带字段顺序的对称半正定协方差矩阵（dex²），其对角线优先于单独误差。后端也支持相关系数。没有误差的已给丰度按固定值，明确记录未传播误差。

有联合丰度后验时，上传 CSV/Parquet；每次抽取一整行保留丰度间相关性。只有明确声明丰度与观测本身共同抽样、且 sample_id 全部一一匹配时才保留丰度—观测联合关系；否则记录独立近似。化学随机数单独固定种子，不重新抽样已保存的天体测量、距离或 RV。MgMn 的推导自然保留 `Var(MgFe)+Var(MnFe)−2Cov(MgFe,MnFe)`。

逐样本输出 `true`（命中）或 `false`（未命中）。只有能够确认满足完整判据的样本计为命中。对包含 OR 的判据，只要确认满足一个分支即可。只用 E 和 jphi 的判据在这两项有效时可评估。

- 相容率为 `fraction = N_hit / N_requested`。`N_requested` 包含全部抽样，`N_fail = N_requested − N_hit`。
- 缺少必需化学丰度、轨道量或其他信息而无法判断的样本计入未命中，缺失原因仍可追溯。多边形包含边界。
- 图中颜色来自完整多维判据。二维投影和可选抽稀用于显示，无法投影的样本数另行报告。
- 读取历史结果时，网页用原始命中次数和总抽样次数显示百分比，并在绘图时把原来的 `unresolved` 标记归入未命中。

## 保存、缓存与读取

主 MC 取消“保存计算结果到本地”时，子结构模块继承该选择：参考特征缓存、化学上传内容、逐样本标记和汇总仅保留内存，不调用文件式任务和导出流程。修改丰度后显式执行会复用当前内存参考特征，仍不重新抽样。图形可在内存准备 HTML 或通过图中相机下载 PNG；整次内存 ZIP 包含参考特征、判据和文献快照，并可用既有导入入口重载。见 [保存选项](OPTIONAL_SAVE.md)。以下目录说明适用于勾选保存或用户显式导入 ZIP 的情况。

所有输出追加到当前运行内，不改已有主结果：

```text
runs/<run_id>/substructure/
  features/<feature_key>/
    reference_potential.ini                         # 需要重算时
    substructure_reference_features_<branch>.parquet
    substructure_reference_metadata.json
  evaluations/<evaluation_key>/
    association_request.json / status.json
    substructure_summary.csv / substructure_summary.json
    substructure_summary_<branch>.csv / .json
    substructure_sample_flags_<branch>.parquet
    substructure_chemistry_samples_<branch>.parquet
    substructure_chemistry_metadata_<branch>.json
    substructure_derived_features_<branch>.parquet
    substructure_derived_feature_metadata.json
    substructure_reference_metadata.json
    substructure_criteria_snapshot.json
    chemical_posterior_input.csv|parquet            # 有上传时
    plots/*.html / *.png                            # 用户导出时
  presentations/<presentation_hash>/substructure_criteria_snapshot.json
  requests/<request_id>/request.json / status.json / association.log
```

参考特征键包含逐次观测二进制摘要、sample_id、完整数值参考配置、太阳、代码/依赖、主运行/距离/RV/seed 上下文。判据键包含特征键、实际逻辑及版本、缺失样本的计数规则、化学数据/模型。文献显示、链接、备注和标签不进入判据数值键，只生成新的展示快照，不重新积分。失败重试追加目录，已完成数值缓存可以重用。ZIP 内使用相对运行目录解析参考特征，移动到新导入目录后仍可读取。

```python
from sdw.substructure.cache import load_evaluation
from sdw.substructure.evaluator import evaluate

saved = load_evaluation("/absolute/path/stellar_dynamics_web/runs/.../substructure/evaluations/...", load_samples=True)
summary = saved["summary"]
branch = saved["branches"]["gaia_zpc"]
features, flags, chemistry = branch["features"], branch["flags"], branch["chemistry"]
rechecked, rechecked_flags, metadata = evaluate(features, chemistry, branch="gaia_zpc")
```

## 模块与验证入口

`sdw/substructure/` 中，registry/criteria 管理判据，references 管理文献，reference_frame 准备参考配置和逐行输入，derived_features 从参考相空间计算盘速度量。chemistry/evaluator 处理化学输入和逐行命中统计，cache/jobs/worker 管理缓存和参考计算，plotting/ui/imports 提供页面、绘图和联合 MC 文件导入。

```bash
cd Dynamic_Made_Easy/stellar_dynamics_web
../.venv/bin/python -B -m unittest discover -s tests -p 'test_substructure*.py' -v
```

回归方法见 [发布版验证](VALIDATION.md)。
