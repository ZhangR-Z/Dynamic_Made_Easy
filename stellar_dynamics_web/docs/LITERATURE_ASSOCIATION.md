# DTG 相容度与文献成员查询

## 两种结果的使用

「文献成员交叉匹配」按 Gaia 发布版本和字符串源 ID 查找已收录的文献分类。EDR3 和 DR3 共享身份族。DR4 或 DR2 的跨版本匹配需要官方关联。无法直接比较 Gaia ID 的星流文献成员可按坐标寻找候选。匹配半径只用于坐标候选，原始坐标历元未知时保留该状态和角距离。同一恒星可以保留多篇文献、不同分组或不同候选状态。

「DTG 3σ 相容度」把同一批观测 MC 变换到各已核准文献的引力势、太阳参数和符号约定，再计算所有采用字段都落入文献群中心 ±3 倍参考散布的比例。表中列出合格模型及实际使用字段，展开可查看范围和二维投影。相容度是对宽松参考框的符合程度，物理归属仍结合原文判断。

## 公开版范围

- 17 篇 DTG 或相关研究登记 1,444 个文献分组标签和 114,953 条身份关系。其中 339 个缺作者原始 ID 的对象通过已核实的 Gaia DR3 身份线索加入。
- 同一索引包含 47 篇可查询星流文献中的 350,432 条成员、候选、非成员和未分类关系，分为 193 个文献分组。
- 1,133 个 DTG 条目有参考模型，666 个参考框启用。Shank (2022) 两篇、Shank (2023) 与 Zepeda (2023) 的 380 个框采用 McMillan2017 参考设置和动作量三维比较。Zepeda (2023) 采用 Tables 5、14、17 的群均值和弥散。
- Zhang et al. (2024) 收录公开 HR 表的 227 条成员关系及 131 个 DTG 标签。另收录 `Zhang2024 (priv. comm.)` 提供的 3,886 条 LR 成员关系及 286 个参考框，比较量是 E、Jᵣ、Jφ、J𝓏。与 HR 表有已验证对应关系的 LR 团块保留公开 DTG 名称，其余显示原始 `g` 编号。 [原始表与名称对照](../reference_data/associations/sources/Zhang2024/README.md)
- Dodd (2023) 按命名空间区分原始 Cluster 与上级 Group。原表 91 个原始簇标签保留，Cluster 67 与 86 显示论文分析排除状态。例子是 Cluster 37 对应 Sequoia。 [Dodd (2023) 图 2](https://pure.rug.nl/ws/portalfiles/portal/907287818/aa44546-22_1_.pdf#page=4)

各篇研究的势、太阳参数和兼容状态见 [逐篇核查](../reference_data/streams/dtg_potential_audit.csv)。逐组物理量、中心和区间见 [团块统计](../reference_data/associations/statistics/published_dynamics.csv) 和 [当前参考框对照](../reference_data/associations/statistics/active_boxes_vs_source.csv)。目录明细和 Parquet 可在 Cross-match 的折叠窗口里查看与下载。

如果要重新生成已收录文献的导出清单，从项目根目录执行 `.venv/bin/python -B stellar_dynamics_web/scripts/organize_membership_catalogues.py`。该脚本读取既有索引，核对输入并写入可重建的清单，不重新识别成员或计算轨道。
