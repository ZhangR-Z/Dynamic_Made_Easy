# 缺失 RV 的分布先验

在“自定义RV”勾选“使用 RV distribution prior”，程序按已确认目标和当前所选太阳总速度生成 RV 中心及 σ。该选项明确采用：

```text
(vx,vy,vz)_GC ~ N([0,0,0],120² I) km/s
```

三个笛卡尔速度分量相互独立、各向同性，120 km/s 是**每个分量**的标准差，0 同时为其均值和中值。这里不把三维速率 |v| 当作零中心高斯；即使三个分量中心均为 0，速率仍为正，属于另一种分布。

投影与宽度

银经/银纬的视线单位向量为 `n=(cos(l)cos(b),sin(l)cos(b),sin(b))`，太阳银心**总**速度为 `(U,V,W)`，U 朝银心、V 朝银河旋转、W 朝北银极。固定方向和太阳参数下：

```text
RV_GSR = n · v_GC
RV_helio = RV_GSR − n · v_sun
中心 μ_RV = −[U cos(l)cos(b) + V sin(l)cos(b) + W sin(b)]
Var(RV_helio) = n^T (120² I) n = 120²
```

所以中值随方向平移，σ **仍为 120 km/s**；不是 120/√3，也不是 √3×120。太阳速度已包含 VLSR，不重复叠加。公式及运算顺序来自原 `Eaction_agama.py:40-44 getrv`，原脚本保持只读且不执行顶层文件 I/O。[Astropy 官方 GSR 示例](https://docs.astropy.org/en/stable/coordinates/example_gallery_rv_to_gsr.html)同样使用视线单位向量与太阳速度的点积转换；[NumPy 多元高斯说明](https://numpy.org/doc/stable/reference/random/generated/numpy.random.Generator.multivariate_normal.html)说明均值与协方差定义。

各向同性是 σ 不随方向变化的关键。一般三维协方差 Σ 下为 `sigma_RV=sqrt(n^T Σ n)`；各分量离散度不同或存在相关性时，会随方向变化。太阳速度若也有不确定性，会增加其视线投影的方差；当前太阳参数固定，不传播这部分不确定性。仅知道三个边缘分布的中值、标准差而不指定联合分布，也不足以唯一确定完整 RV 先验。

使用及保存

1. 确认目标后，在自定义 RV 区域勾选先验。自动按当前 ICRS 坐标转换银经/银纬，并采用所选太阳 U/V/W。RV 与 RV error 框为只读；后者显示模型标准差 120。
2. 勾选时将最终 RV 选择方法切到“采用用户自定义值”，但仍需点击“明确采用当前 RV”。这一自动选择仅发生在勾选瞬间；之后改选 Gaia 等记录会被保留，不在普通更新时重新覆盖。
3. 先验无观测时间；时间与备注输入在该模式下禁用，不能把它添加为观测记录，也不参与算术/加权平均和时间序列。已有观测记录仍保留，可显式改用。
4. 改变目标或太阳速度后，中心自动更新，需要重新明确采用。取消勾选恢复手动 RV 草稿；尚在自定义模式时恢复先前选择方法，若已经改用 Gaia/平均等测量方式则保留该选择，不覆盖已采用的测量。
5. 正式 MC 每行以实际抽到的 ICRS 方向算 `mu_i`，独立抽一份 `v_gsr_i~N(0,120²)`，令 `rv_i=mu_i+v_gsr_i`。没有另一份 RV 测量噪声。坐标误差造成的中心变化也随行保留，单行条件 σ 始终为 120；整体有限样本的标准差和中值会有抽样波动。
6. 保存 `rv_prior_mean`、`rv_gsr_prior_sample` 及实际 `rv`，同行 `sample_id` 一致。先验参数、坐标、太阳总速度和假设保存于 `final_rv.prior`；`final_rv.is_prior=true`，`uncertainty_kind=population_prior_dispersion`。主结果和子结构相容率明确说明先验来源；子结构参考轨道使用原来的 heliocentric RV 样本，不按参考太阳参数重抽先验。

这是对缺失视向分量的边缘先验，不会把 Gaia 已观测自行或全部三维结果强制改为零速度分布；结果仍受距离、自行和模型条件约束。该宽先验不保证适合所有银河系族群，后续动力学与子结构结果应按先验条件下的分析理解。

验证

```bash
../.venv/bin/python -B -m unittest tests.test_rv_prior -v
```

单位测试覆盖与原函数一致性、独立 Astropy 点积、各方向投影方差、100000 次三维模拟、正式同方向配对、无 RV 时采用、太阳变化、手动值恢复、保留 Gaia 选择以及先验不进入平均。原生脚本以明确的合成目标、无观测 RV 条件执行真实 Agama 计算和专用临时目录对照，不表示恒星的真实观测结论。
