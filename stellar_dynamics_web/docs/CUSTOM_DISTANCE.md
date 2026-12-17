# 自定义距离抽样

“距离 → 用户自定义”提供“距离与误差”和“距离模数与误差”。修改输入或采样形式会改变科学配置指纹，已有结果标为不对应当前配置；只有点击运行才计算。保存/仅内存两种模式使用同一个抽样器。

| 输入与形式 | 数值含义 | 抽样方式 |
|---|---|---|
| 距离与误差 → 线性高斯（默认） | 距离均值、标准差，均为 kpc | `d_raw = mean + sigma*z`，`z~N(0,1)` |
| 距离与误差 → log（对数正态） | **线性空间**的距离均值、标准差，均为 kpc | 精确匹配这两个矩，换算为高斯模数后逐行转换 |
| 距离与误差 → 非对称分位数 | P50、P50−P16、P84−P50，单位 kpc | 保留既有分段 lognormal 分位数近似 |
| 距离模数与误差 | 已改正消光的 μ₀ 均值、标准差，单位 mag | 高斯抽样模数后 `d[kpc]=10**((μ−10)/5)` |

距离模数与 log 的关系

设 `μ₀=(m−M)₀=5*log10(d/pc)−5=10+5*log10(d/kpc)`。当 μ₀ 为高斯时，`log10(d/kpc)` 也是高斯，距离为对数正态：

```text
μ_i ~ N(μ₀, σμ²)
log10(d_i/kpc) = (μ_i−10)/5
d_i[kpc] = 10**((μ_i−10)/5)
```

这一处理已出现在原 `dyn_agama_MC.py:115-116`、`Action_agama_MC.py:105-106` 的注释中。程序没有执行原脚本顶层 I/O，仅在新模块中复用该公式和逐次处理方式。公式与当前已安装的 Astropy `Distance(distmod=...).to_value(kpc)` 交叉验证。[Astropy 官方接口](https://docs.astropy.org/en/stable/api/astropy.coordinates.Distance.html)、[NumPy 对数正态定义](https://numpy.org/doc/stable/reference/random/generated/numpy.random.Generator.lognormal.html)、[SciPy lognorm 定义](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.lognorm.html)。

μ₀ 应已经改正消光，或该目标消光可忽略；本程序不自动估计 Aλ。若只有未改正消光的 m−M，应先得到同一波段的 `μ₀=m−M−Aλ` 及相应误差再输入。有相关误差时不能简单将各项误差视为独立相加。

例如 μ₀=10 mag、σμ=0.2 mag：距离中值 1 kpc，P16≈0.91248 kpc，P84≈1.09592 kpc，下侧误差≈0.08752 kpc、上侧≈0.09592 kpc。这里使用 P16/P84，即高斯的 ±0.99445788σ，按项目统一规则统计；并未把两个端点当作误差。正式汇总来自实际样本，因有限抽样会有统计波动。转换后的区间只用于预览，不作为另一分布重复抽样。

距离加 kpc 误差的 log 参数

只给一个距离和误差时，必须说明它们是均值/标准差还是中值/分位数。本界面的两个新选项明确采用前者。设输入为 `m>0`、`s>0`：

```text
variance_ln = ln(1+(s/m)**2)
mean_ln = ln(m) − variance_ln/2
ln(d/kpc) ~ N(mean_ln, variance_ln)
等价 μ 均值 = 10 + 5*mean_ln/ln(10)
等价 σμ = 5*sqrt(variance_ln)/ln(10)
```

以上是精确矩匹配，不使用 `σμ≈5/ln(10)*σd/d` 的一阶近似。NumPy lognormal 的参数是对数的均值和标准差，不能把 kpc 的距离及误差直接传作 lognormal 参数。输入距离 1±0.1 kpc 时，该 log 分布的均值仍为 1 kpc、标准差为 0.1 kpc，中值约为 0.99504 kpc，页面会分别标明。若原数据给的是中值及不对称区间，请选分位数方式；若原数据本身给了距离模数，请直接使用模数方式。

失败、保存及配对

- 线性高斯在 0 以下有尾部。真实抽样不截断、不取绝对值、不重抽；原始值保存在 `distance_raw_sample`，物理距离 `distance` 为 NaN，并记录 `nonpositive_distance`。物理汇总只统计有效值，分母及失败行保留。预览使用同一高斯模型中正距离部分的解析分位数，并展示显著的预期失败比例。
- 极端模数导致浮点上溢/下溢时同样保留输入模数和失败行，不补零。中心分位数已不可表示的配置在运行前拒绝。
- 新模式保存 `distance_modulus`（mag）、`log10_distance`（dex）、原始距离和原因；这三个数值字段可用于汇总、histogram、scatter 和表达式。线性模式的模数为从正距离行换算的派生量，log/模数模式的模数为直接高斯抽样量，角色记录于元数据。
- 对所有新自定义距离，Gaia 位置/自行保留原 4D 边缘协方差；与外部距离及 RV 采用独立近似，不额外引入 Gaia 视差。动力学和动作量继续使用完全相同的 `sample_id` 和逐行距离。
- 原来的 BJ/StarHorse/自定义分位数配置无 `sampling_model` 字段，沿用原抽样路径和随机数调用顺序；历史配置和结果不会被重写。

验证命令

```bash
../.venv/bin/python -B -m unittest tests.test_distance_models -v
```

单元与页面测试使用明确的合成输入；原生脚本使用真实 Agama 计算和专用临时验证目录，不代表恒星的观测结论。
