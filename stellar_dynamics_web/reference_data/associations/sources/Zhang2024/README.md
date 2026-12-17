# Zhang2024 原始表和分组对照

高分辨率（HR）数据引用 Zhang et al. (2024)。低分辨率（LR）数据及据此整理的 3σ 参考框引用 `Zhang2024 (priv. comm.)`。 [论文](https://doi.org/10.3847/1538-4357/ad31a6) · [HR 数据发布页](https://doi.org/10.5281/zenodo.10780897)

| 文件 | 用途 |
|---|---|
| [LSVMP_HRdata_dynamics.csv](LSVMP_HRdata_dynamics.csv) | Zenodo 公开逐星表，352 行，其中 227 行带有作者 DTG 标签。字段说明见 [Zenodo README](readme.txt)。 |
| [VMPDR3xDR9_LSVMP_autogroup_associate_final.csv](VMPDR3xDR9_LSVMP_autogroup_associate_final.csv) | LR 逐星表，5,778 行，其中 3,886 行带有收录的分组标签。 |
| [VMPDR3xDR9_LSVMP_DTGs_associate_final.csv](VMPDR3xDR9_LSVMP_DTGs_associate_final.csv) | LR 群汇总表，286 个原始 `g` 分组。 |
| [zhang2024_group_labels.csv](zhang2024_group_labels.csv) | 各 LR 分组的显示名称、子结构标签、原始编号和来源。 |
| [Zhang2024_LR_HR_label_crosswalk.csv](Zhang2024_LR_HR_label_crosswalk.csv) | 131 对通过 Gaia DR3 source ID 核对的名称对应。 |

成员索引按 Gaia DR3 source ID 和逐星表中的 `group` 提取。已核实 HR 对应关系的团块沿用公开 DTG 名称，其余保留原始 `g` 编号。286 个参考框使用对应 LR 逐星动力学量的中值和样本标准差，分别比较能量和三个作用量。完整索引和参考框说明见 [文献关联](../../../../docs/LITERATURE_ASSOCIATION.md)。
