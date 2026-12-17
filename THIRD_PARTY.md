# 第三方数据与引用

| 资源 | 在程序中的用途 |
|---|---|
| [Agama](https://github.com/GalacticDynamics-Oxford/Agama) | 轨道积分、引力势和作用量。随包的五份势模型 INI 来自 Agama 的模型数据，参数值采用原项目核对的版本。参见 [上游许可说明](licenses/Agama-LICENSE.txt) 和 Vasiliev (2019), [MNRAS 482, 1525](https://doi.org/10.1093/mnras/sty2672)。 |
| [ESA Gaia Archive](https://gea.esac.esa.int/archive/) | DR3／DR4 天体测量、主要 RV、官方跨版本关系与公开多历元产品。 |
| [Lindegren et al. 2021](https://doi.org/10.1051/0004-6361/202039653) | Gaia (E)DR3 视差零点校正。依赖由 [gaiadr3-zeropoint](https://pypi.org/project/gaiadr3-zeropoint/) 提供。 |
| [Bailer-Jones et al. 2021](https://doi.org/10.3847/1538-3881/abd806)；[StarHorse2021](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/354) | 公开距离目录，运行时查询。 |
| [LAMOST DR12 v2.0](https://www.lamost.org/dr12/v2.0/)；[GALAH DR3](https://www.galah-survey.org/dr3/overview/)；[APOGEE DR17](https://www.sdss4.org/dr17/irspec/)；[DESI DR1](https://data.desi.lbl.gov/doc/releases/dr1/) | 公开 RV 产品，按用户所选巡天查询。 |
| [galstreams 1.2.1](https://github.com/cmateu/galstreams)；[Mateu 2023](https://doi.org/10.1093/mnras/stad321) | 预处理后的星流轨迹、宽度、构造信息与逐轨迹引用。随包保留 [galstreams 许可](licenses/galstreams-LICENSE.txt)。 |
| 各篇 DTG 和星流成员论文及其公开星表 | `reference_data/associations/` 中的预处理索引。原文及数据链接保存在文献、团块和逐源清单，以及网页详情。 |
| [Zhang et al. 2024](https://doi.org/10.3847/1538-4357/ad31a6) 的 [Zenodo HR 数据](https://doi.org/10.5281/zenodo.10780897) | 公开 HR 成员以原始 Gaia ID、名称和 DTG 标签核对，整理成成员关系索引。该公开表的发布许可为 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。 |
| `Zhang2024 (priv. comm.)` | 低分辨率逐星表、群汇总表与对应的 DTG 参考框。论文引用及原始表见 [Zhang2024 数据说明](stellar_dynamics_web/reference_data/associations/sources/Zhang2024/README.md)。 |
| [Baumgardt 星团剖面](https://people.smp.uq.edu.au/HolgerBaumgardt/globular/veldis.html)、[Vasiliev & Baumgardt 2021](https://doi.org/10.1093/mnras/stab1475) 与 [Local Volume Database](https://github.com/apace7/local_volume_database) | 球状星团、银河系矮星系的编译快照。逐对象的文献、输入哈希和弥散质量在详情与数据字段中。 |

程序使用随包的 Parquet、JSON、CSV 和 NPZ 数据。目录中的相对路径和输入哈希用于追溯。公开数据的引用和使用条款见原发布页面，通讯资料按上表注明来源。
