# MWTD 与 VMPD

当前注册表收录 **11 个结构或族群、15 套判据**。两项盘族群判据使用同一次 MC 的联合动力学和化学样本，选区可以重叠。

## MWTD：Metal-weak thick disk

内部 ID：`mwtd_project_beers2014`。

```text
jphi > 0
AND ecc < 0.4
AND z_max < 3 kpc
AND FeH < -0.8 dex
```

jphi 顺行为正。ecc 对应 ec，z_max 对应积分轨道的最大绝对高度。FeH 的选择保留低于 −2 dex 的恒星。

主要参考：[Beers et al. (2014), ApJ794,58](https://doi.org/10.1088/0004-637X/794/1/58)，ADS `2014ApJ...794...58B`。Zhang2024 §4.1.2 的 MWTD 背景中确实引用了这篇文章。

Beers2014 讨论低偏心率 e<0.4、Zmax≤3 kpc 和约 −1.8<[Fe/H]≤−0.8 的 MWTD 星。**本项目采用用户明确指定的四条件版本**：不加丰度下限，明确要求顺行，采用严格 zmax<3、FeH<−0.8。网页详情记录这些区别，不把这一组合称作原文完整分类的逐字复制。

## VMPD：Very metal-poor disk

内部 ID：`vmpd_zhang2024`。

主要参考：[Zhang et al. (2024), ApJ966,174](https://doi.org/10.3847/1538-4357/ad31a6)，ADS `2024ApJ...966..174Z`，§4.1.2 和 Table C1。

```text
0.25 < ecc < 0.60
AND z_max < 3 kpc
AND vphi > -200 km/s
AND sqrt(vx**2 + (vy - V_LSR)**2 + vz**2) < 180 km/s
AND FeH < -2 dex
```

最后一条按用户明确要求加入。速度来自本模块统一 McMillan2017 参考条件下的同行相空间。

### 原文 Toomre 量纲与用户确认

已查看原文 PDF 第10页和第24页的 Table C1：印刷公式将速度平方和与 `180 km/s` 比较，量纲不一致。用户已明确确认采用**速度模小于180 km/s**，等价于：

```text
vx**2 + (vy - V_LSR)**2 + vz**2 < 32400 (km/s)**2
```

这一解释及确认写入注册表 modifications、JSON 文献/公式快照和运行元数据。不会使用平方和数值<180。

### 旋转方向与参考条件

原文与项目原生笛卡尔相空间采用太阳在负 X、Y 向盘旋转的右手坐标。盘顺行的柱坐标速度为负：

```text
vphi = (x*vy - y*vx) / hypot(x,y)
```

因此采用 `vphi > -200`。同一右手系定义 `jphi=-Lz`，顺行 `jphi>0`。

Toomre 中心采用子结构参考计算的 **VLSR**。当前 McMillan2017 参考配置采用 232.8 km/s，太阳沿 Y 方向的总速度为 12.24 + 232.8 = 245.04 km/s。VMPD 的判定、半圆图和导出元数据共用该中心，记为 `toomre_vlsr_kms`。读取历史分析时使用该分析保存的中心。

按原文列出的四项运动学条件实现；没有另外增加未列出的 Jphi 条件，没有重做 FoF、DTG 成员匹配、特殊成员排除或丰度分布比较。

## 丰度、失败行与保存

两项共用 Chemical Abundances 的 FeH 输入及抽样方法，支持误差、协方差和后验样本。FeH 缺失的样本计入未命中。如果全部样本都缺少 FeH，两项的相容率均为 0%。

新增代数量从已保存参考相空间直接计算：

| 字段 | 定义 | 单位 |
|---|---|---|
| vphi | (x·vy−y·vx)/hypot(x,y)，顺行为负 | km/s |
| v_xz_zhang2024 | hypot(vx,vz) | km/s |
| v_lsr_zhang2024 | sqrt(vx²+(vy−VLSR)²+vz²) | km/s |
| v_lsr2_zhang2024 | vx²+(vy−VLSR)²+vz² | (km/s)² |

这不会重新查询、抽样或积分。新增代数量作为 `substructure_derived_features_<branch>.parquet` 保存到**新版判据结果目录**，带同一 sample_id、公式与单位；原始参考特征 Parquet 保持不变。公式定义进入数值判据缓存键，文献显示/备注修改仍不影响数值缓存。

旧版13套分析继续可读，网页会提示缺少新增判据。点击“执行子结构关联”即可复用参考特征缓存，追加15套新版结果。旧的命中、汇总、参考特征和主结果均不覆盖。

## 绘图

MWTD 提供 ecc–z_max、jphi–ecc 和 FeH 分布。VMPD 提供 ecc–z_max、Toomre 图、vphi 和 FeH 分布。VMPD 的 Toomre 图横轴为 vy，纵轴为 hypot(vx,vz)，半圆中心为 (VLSR, 0)，半径为 180 km/s。颜色表示完整判据的逐样本结果。
