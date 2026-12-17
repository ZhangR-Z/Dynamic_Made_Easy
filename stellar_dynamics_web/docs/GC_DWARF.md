# 球状星团与银河系矮星系候选关联

按资料包 `GC_Dwarf_Codex_Implementation_Spec.md`（2026-12-13 固定快照）实现。相容度不等于成员概率；不使用金属丰度、引力势、能量、动作量或积分轨道。所有通过空间初筛的候选均保留，不按相容度裁掉，也不在对象之间归一化。

## 网页使用

先按 [安装指南](../../README.md) 启动网页。

- 已有 MC：在“计算结果与 MC 绘图”加载结果后，向下找到常显标题“球状星团（GC）与银河系矮星系候选关联”，直接点击“使用已有 MC 计算 GC／矮星系候选关联”。按钮不再折叠隐藏，读取本次运行已有的 `sample_id / distance / pmra / pmdec / rv`。
- 没有动力学 MC 或没有 RV：同一标题也会显示，此时“GC／矮星系：仅观测量分析（可无 RV）”默认展开。使用上方确认的目标、已采用距离、已明确采用的 RV 和 MC 设置。没有采用 RV 时该列为空，不生成假 RV。默认仍为 10,000 次。已有MC时，这个额外抽样入口默认折叠。
- 点击候选选择框可查看任意候选的空间参数、四维观测、结构均值、投影结果、误差、内禀／估计弥散、有效样本数、计算方法、原始来源和金属丰度参考。
- 各维相容度支持独立排序；缺失显示“—”。特殊对象的距离列是参考量，不参与 Li24 区间联合命中。
- 只有点击绘图按钮才生成四维观测直方图。普通对象叠加结构参考高斯，特殊对象用区间阴影。图形可通过图内按钮导出 PNG，或准备 HTML 下载；更改候选或排序不会重新计算相容度。
- 保存选择沿用上方“保存计算结果到本地”。取消时关联结果、图形和观测抽样仅在内存；主动下载由浏览器保存。不会先写临时结果再删除。
- 原主运行保存到其 `gc_dwarf/<evaluation_id>/` 子目录，并进入原有整次运行 ZIP。独立观测入口保存到 `stellar_dynamics_web/gc_dwarf_runs/observations_<UUID>/`，可在同一入口选择并重新加载。两种运行格式分别加载，独立观测 ZIP 不应作为轨道运行 ZIP 导入。
- 独立观测入口只有一份当前结果。更改目标、距离、RV 或抽样设置会提示旧结果不对应当前配置；控件变化不会自动启动新任务。

## 随包数据

网页读取 `reference_data/gc_dwarf/catalogue.json` 中的 166 个 GC 和 71 个矮星系。快照含系统均值、投影参数、原始来源、弥散质量、2,101 条原始分箱及三个特殊对象的配置。源资料包中 1,812 条预处理观测对应其中可用的近半光半径锚点。补充剖面来自 [Baumgardt 原始剖面表](https://people.smp.uq.edu.au/HolgerBaumgardt/globular/veldis.html)，下载 URL 和校验值见 `supplemental/manifest.json`。原工作簿、压缩包和历史重建日志是上游材料。

## 科学定义与单位

观测采用 ICRS、日心距离 kpc、Gaia `pmra = dRA/dt cos(dec)` 和 `pmdec`（mas/yr）、日心 RV（km/s）；空间初筛使用保存的目标坐标，不逐次抽位置扰动。常数 `K=4.74047 km/s/(kpc mas/yr)`。

- GC：`theta <= 10 theta_h`，`theta_h=atan[Rh_pc/(1000 D_kpc)]`。球面角距用单位向量叉积／点积的 atan2，包括 RA 跨零和近天极。
- 普通矮星系：Rh 是投影半光半长轴（arcmin）；PA 北向东，`q=1−e`，`Rell=theta sqrt(cos²ΔPA+sin²ΔPA/q²)`，要求 `Rell<=10Rh`。缺 e／PA 或无效 q 时改用圆形并标注。空间边界仅有 `1e-12 rad` 浮点容差，无额外空间权重。
- 普通对象的系统三维日心速度投影至目标方向。PM 分母始终用**结构 D**。通过解析 Jacobian 传播结构 D、PM、RV 均值误差；保留工作簿提供的 PM 相关系数，其余未提供的交叉协方差采用独立近似。没有内部转动模型。
- **用户已确认的缺项约定**：缺系统 RV 影响自行透视修正，或缺系统 PM 影响 RV 透视修正时，受影响的已有分量保留文献中心均值，标注“未作完整透视修正”。缺失速度分量保持空值，不补零。严格不受缺项影响的分量仍可投影。
- GC 弥散先筛 `sigma>0`、两侧误差均不超过 30%。可靠剖面内采用相邻分箱 log(R)–log(σ) 插值；单点／剖面外用可靠实测点锚定 `sigma_ref f(x)/f(x_ref)`，保留锚点、系数及来源。没有本分量可靠资料时，借另一分量做各向同性估计。模板以 log(x)–log(f) 插值；小于 0.1 钳位，超过 10 不外推；域外参考点不被偷偷钳位用作实测锚点。
- VVV-CL160 使用随包 12 颗候选 RV 的扣误差方差估计 `2.859446333... km/s`，有效半径未提供，近似以 Rh 锚定，标记小样本低可信度。无可靠锚点者用 `0.8 sigma0 f(x)`，明确是经验模型估计；实测锚点不再乘 0.8。
- 普通矮星系采用固定单分量 σv，无额外统一乘数。PM 宽度为各向同性换算 `sigma_v/(K D)`，不是独立测得的 PM 弥散。仅文献上限不当作实测 σ；按固定快照使用亮度估计并保留上限和参照名单。

普通对象逐维分数：`Cj = mean(exp[-0.5 ((MCj−mean_pred_j)/sigma_eff_j)²])`，只用本维有效抽样。

距离的结构宽度仅为文献 D 测量误差，不加内禀深度；非对称误差暂取上下误差平均且原始两侧均保留。速度的结构有效宽度为 `sqrt(sigma_intrinsic²+sigma_system_mean_projected²)`。目标误差已经通过 MC 传播，**不重复加到结构宽度**。有效距离要求大于零；无效抽样保留对应关系。某维缺失不影响其他维，不用整行 `input_valid` 丢掉有效 PM／RV。

辅助联合值是共同有效 `sample_id` 上**逐行权重相乘后求平均**，不是各维 C 的乘积；仅在详情显示，并标明所用维度。Z 只辅助解释，不打分；明显非高斯距离只提供 MC 分位数。若采用现有 RV distribution prior，显示为先验宽度，不冒称 RV 测量误差。

## 三个特殊对象

| 对象 | 空间中心 (RA, Dec) deg | 圆形初筛 | PMRA* mas/yr | PMDec mas/yr | RV km/s |
|---|---|---:|---|---|---|
| LMC | (80.893860, −69.756126) | 12° | [1.2, 2.5] | [−0.7, 1.5] | [160, 348] |
| SMC | (13.18687, −72.8286) | 8° | [0.2, 1.8] | [−1.8, −0.8] | [71, 220] |
| Sgr core | (283.83, −30.55) | 3.5° | [−3.5, −2.0] | [−2.5, −0.5] | [90, 220] |

运动学采用 [Li et al. 2024 Table A1](https://doi.org/10.1093/mnras/stad3817) 区间命中比例，含端点，不作高斯化或透视替换。Sgr 标注为 **Goldstein & Strigari (2025) 自定义 3.5° 空间初筛 + Li24 Table A1 运动学判据**；3.5° 不是原文 2.601° 半光半径，亦不采用原文广阔的 Sgr 天带。Sgr core 与 NGC6715/M54 独立展示。距离仅参考，不进 Li24 联合命中；缺维时标为部分判据。

## 模块与主要接口

目录 `sdw/gc_dwarf/` 中：

| 模块／接口 | 功能 |
|---|---|
| `catalogue.load_catalogue()` | 读取固定参数、全分箱、来源和哈希；进程内只缓存一份 |
| `geometry.angular_separation / elliptical_radius / spatial_selection` | 球面与椭圆空间筛选 |
| `geometry.project_systemic_velocity` | 系统速度透视投影和结构均值误差 Jacobian |
| `dispersion.gc_local_sigma` | 可靠分箱／锚点／借分量／模型后备优先级 |
| `scores.gaussian_mc_compatibility / interval_mc_fraction / joint_score` | 逐维和同一行联合统计 |
| `engine.evaluate(target, samples, distance=..., final_rv=..., branch=...)` | 单分支所有空间候选；纯 NumPy／pandas，不调用动力学 |
| `observations.draw_observations` | 仅独立入口使用；复用既有 covariance、距离分布抽样；Gaia 视差与 PM 同行抽样，不重新抽预览距离 |
| `service.evaluate_result / restore_evaluation` | 多分支评估、保存、重载及真实 MC 摘要校验 |
| `service.create_observation_result / load_observation_result` | 可无 RV 的独立观测任务与重载 |
| `service.evaluation_files / evaluation_zip / observation_zip` | 轻量结果及观测输入导出 |
| `ui`、`plots` | 显式触发、排序、详情、按需绘图和下载 |
| `extensions` | `PublishedMemberProvider`／`ExternalGalaxyProvider` 协议；当前没有注册成员数据库或 M31/M33 实现 |



## 导出格式

- `summary.csv` / `summary_<distance_source>.csv`：精确字符串 source_id、Gaia release、距离来源、对象 ID、空间参数、每维 C（0–1）、有效 MC 数、状态、预测均值、系统误差、内禀／估计弥散和有效宽度。
- `details.json`：目标值／误差／MC 分位数、原始结构行、逐量来源、锚点、透视约定、模型质量、辅助联合值、资料包及源文件 SHA256、实际配对 MC 摘要、实现文件哈希和依赖版本。
- `analysis.log`：每分支行数、候选数、MC 摘要、运行标识。
- 独立观测任务额外存 `config.json`、`metadata.json`、`branches.json` 和每分支一份 `observations_<index>.parquet`。每个候选不另复制 10,000 行样本。读取 CSV 时用 `pd.read_csv(..., dtype={"source_id":"string"})`；Parquet 和 JSON 保留原字符串精度。
- 按需导出的图形 HTML 进入当前运行的 `gc_dwarf/<evaluation_id>/figures/`；不保存模式仅保留一份当前导出图形并纳入内存完整 ZIP。

## 数据限制与验收

数据质量及缺项同时保存在候选详情和编译快照中。见 [发布版验证](VALIDATION.md)。

固定 71 dwarf 中有 57 已确认、14 候选；68 普通＋3 特殊。46 个有实测 RV 弥散、20 个采用同亮度经验估计、5 个无系统运动均值。Grus II、Tucana III 的亮度估计参照仅一个，可信度较低。Antlia II 的已知 RV 梯度没有在本版另建内部有序速度模型。

GC 原始记录覆盖为 130 双分量、27 仅 RV、VVV-CL160 一个、模型八个；严格质量筛选后是 110 双分量、24 仅可靠 RV、11 仅可靠 PM、21 两者均无可靠分箱。这 21 个中一个用 VVV 小样本，其余 20 个需要模型后备，不能把“原始有记录”等同于“实测可靠”。具体局部方法还随投影半径与覆盖区间变化。

GC 工作簿没有提供金属丰度数值，因此明确显示未提供。部分 GC 系统均值只能追溯到随包轨道汇编，没有逐团原始论文信息；未伪造缺少的引用。剖面的 `src` 原样保留并链接文献；T22 的数据库卷页有疑义，标记待核对。所有经验估计与实测使用不同质量标签。完整局部多维协方差、内部旋转、潮汐梯度、双星与污染建模均不属于本次确定模型。
