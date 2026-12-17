# 字段、模型与来源

变量的程序权威映射为 `sdw/fields.py:FIELDS`，每次运行也保存于 `metadata.json`，含变量名、别名、中文含义和单位。

| 字段 | 含义 | 单位/符号 |
|---|---|---|
| ra, dec | 目标 ref_epoch 的 ICRS 抽样方向 | deg |
| delta_ra_star, delta_dec | 切平面角度误差抽样 | mas |
| parallax_sample | Gaia 分支的原始视差高斯抽样 | mas；仅 Gaia 分支保存 |
| parallax_corrected_sample | 已减零点的视差抽样 | mas；非正样本保留，距离无效 |
| pmra, pmdec | μ_α*、μδ | mas/yr |
| distance, rv | 实际用于运动学的距离和最终 RV 抽样 | kpc，km/s；RV 远离为正 |
| rv_prior_mean | RV 先验模式中，按同行抽样坐标与当前固定太阳总速度计算的日心中心 | km/s |
| rv_gsr_prior_sample | RV 先验模式直接抽样的 GSR 视向速度，标准差为 120 | km/s |
| distance_raw_sample | 新自定义模式的原始距离抽样，保留非正/溢出失败值 | kpc |
| distance_modulus | 已改正消光的距离模数；在模数/log 模式直接抽样，在线性模式由同行有效距离换算 | mag；别名 dmod、distmod |
| log10_distance | log10(d/kpc)，从同行有效距离换算 | dex；别名 logd |
| distance_sample_reason | 新自定义模式的距离有效性原因 | 字符串 |
| l,b | 从该行 ICRS 方向得到的银经、银纬 | deg |
| x,y,z,R,rgc | 原项目银心直角坐标、柱/球半径 | kpc |
| vx,vy,vz,vR,vPhi | 原项目直角、柱坐标速度 | km/s；vR 向外正，vPhi 顺行负 |
| E | 单位质量动能+势能 | (km/s)^2；势零点由选定模型决定 |
| jphi | −Lz | kpc km/s；顺行正 |
| jr,jz | Agama 径向、垂直动作量 | kpc km/s |
| circ | jphi / abs(Lcirc(E)) | 无量纲 |
| rperi,rapo | 有限积分区间的球半径极值 | kpc |
| Rmin,Rmax,zmax | 柱半径和绝对高度极值 | kpc |
| ec,a | (rapo−rperi)/(rapo+rperi)，(rapo+rperi)/2 | 无量纲，kpc |
| integration_time | 实际积分时长 | kpc/(km/s) ≈0.9777922217 Gyr |
| sample_id | 分支内唯一逐样本索引 | int64，不是物理量 |
| source_id | Gaia 版本内标识 | 字符串，任何环节不转浮点 |
| input_valid,dynamics_valid,action_valid,valid | 分项/联合有效性 | bool |
| input_reason,dynamics_reason,action_reason | 不成功原因/积分截断备注 | 字符串 |
| input_sha256,dyn_input_sha256,action_input_sha256 | 同行 N×6 输入校验 | 字符串 |

汇总表依次显示 variable、p50、error_minus、error_plus、error、p16、p84，然后展示含义、单位、距离来源、别名、有效/总样本数和状态。error_minus=P50−P16，error_plus=P84−P50，error=(P84−P16)/2。新运行的 CSV 使用这些列名。网页加载旧运行时会在内存中转换误差列名并补充 error。恒星身份、RUWE 和质量标记作为观测元数据。

## 距离与 Gaia

- [Gaia DR4 主表数据模型](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html)：原生参考历元 J2017.5 TCB；RA 误差和 pmra 的 cosδ 定义；`tentative_parallax_bias` 应从原始视差减去。该字段是近似校正，存在官方 known issues；没有提供值时该分支不可用，不套用旧版本校正。
- [DR4 → DR3 官方 neighbourhood](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_cross_match/ssec_dm_dr3_neighbourhood.html)：保留角距离（mas）、星等差、自行传播和 probable_match。只有一条官方关联时自动采用，保存采用规则；多候选须明确确认，不自动取第一条。当前不隐式坐标回退。
- [(E)DR3 零点包](https://gitlab.com/icc-ub/public/gaiadr3_zeropoint)：Lindegren et al. 2021；5p/6p、G 和颜色范围在 UI 元数据展开，返回 mas，校正减一次；来源于原 RPE 笔记本导入的包。
- Gaia 距离：DR3/DR4 均显示 Z 与 `ϖcorr=ϖraw−Z`。预览以页面随机种子抽 1000 次 `N(ϖcorr,σϖ²)` 并取正视差的倒数（kpc），距离误差为 P50−P16 / P84−P50。正式 MC 直接对完整 5D 联合高斯中的同一行视差取倒数，不按预览误差再抽一次；无距离先验。校正后视差≤0 时不可用；非正抽样不取绝对值、不重抽，记录失败数；低 S/N 提示偏斜/长尾与区间仅针对正样本的限制。零点系统误差未传播。旧 EDSD 结果仍保留原方法说明。
- 当前距离流程仅分“星表距离”和“用户自定义”。星表模式按已确认目标自动取得 Gaia、BJ2021 geometric、BJ2021 photogeometric、StarHorse2021，四项同时显示，两个 BJ 类型是独立采用项，各有自己的分位数、状态和输出 key（`bj2021_geo` / `bj2021_photogeo`）。两者共用一次目录查询，任一缺值不妨碍其他有效项。显示后明确采用其中一个距离，不合并或平均。`distance_adoption` 与全部候选、正式单个分支一起保存。自定义值直接形成单个输入分支，不触发外部距离查询。历史 `all` 多分支运行仍可读取，后台兼容接口保留。
- [BJ2021 原论文](https://doi.org/10.3847/1538-3881/abd806)：ESA `external.gaiaedr3_distance`，分别使用 `r_med/lo/hi_geo` 或 `_photogeo`，pc→kpc；保存 flag 与原分位数。ESA 不可用时可回退相同发布版本 CDS `I/352/gedr3dis`，对应 `rgeo/b_rgeo/B_rgeo` 或 `rpgeo/b_rpgeo/B_rpgeo`，核实单位 pc、Source ID 一致后使用。下侧误差=median−lo，上侧=hi−median。
- [StarHorse2021 数据发布](https://data.aip.de/projects/starhorse2021.html)、[AIP 表](https://gaia.aip.de/metadata/gaiaedr3_contrib/starhorse/)、[CDS I/354 数据说明](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/I/354?format=html&tex=true)：Anders et al. 2022，EDR3，dist16/50/84 单位 kpc；保留输出/测光 flag、fidelity。CDS 镜像使用同版本表及精确 Source ID；不是将其他 StarHorse 版本覆盖进来。

测光误差：高 SNR≥10 时由 flux/error 一阶传播 `2.5/ln(10)·σF/F`，未加光度零点系统项；低 SNR 用 F±σF 的星等区间并说明它不等于星等高斯 1σ。通量下界非正则星等上误差无定义，不填零。RUWE 等无发布误差显示不适用。

## 自定义距离与距离模数

“距离与误差”现在可选择线性高斯或 log/对数正态，两者均将输入视为**线性距离均值及标准差**（kpc）。线性方式直接抽 `N(mean,sigma²)`；非正值保留在 `distance_raw_sample`，物理 `distance` 置 NaN，记录 `nonpositive_distance`，不取绝对值或重抽。预览及物理距离汇总仅描述有效正距离。

log 方式令 `s²=ln(1+(sigma/mean)²)`、`a=ln(mean)−s²/2`，严格匹配输入的线性均值及标准差；`ln(d/kpc)~N(a,s²)`，其距离中值为 `exp(a)`。等价的距离模数参数是 `mu=10+5*a/ln(10)`、`sigma_mu=5*s/ln(10)`。这与直接输入距离模数的路径共用“高斯模数→逐行距离”转换，不使用小误差线性近似。

直接输入时，`mu0=(m−M)0`、`sigma_mu` 的单位为 mag，要求已改正消光（或消光可忽略），本程序不再估计消光。每行 `mu_i~N(mu0,sigma_mu²)`，然后 `d_i[kpc]=10**((mu_i−10)/5)`。这是 `dyn_agama_MC.py:115-116` 和 `Action_agama_MC.py:105-106` 已有注释中的方法，原文件保持不变。高斯模数对应对数正态距离；一般不对称，自动由实际 MC 的 P16/P50/P84 汇总，不能把模数误差数值直接当作 kpc 误差。[Astropy 距离模数接口](https://docs.astropy.org/en/stable/api/astropy.coordinates.Distance.html)、[NumPy 对数正态定义](https://numpy.org/doc/stable/reference/random/generated/numpy.random.Generator.lognormal.html)。

原有两侧误差仍在“非对称分位数（P16/P50/P84）”中提供，保留分段 lognormal 分位数近似。任意三分位数不一定对应单个对数正态或高斯模数，不能混称。具体参数、输入含义、近似和失败统计均随配置/元数据保存。详见 [方法、公式与示例](CUSTOM_DISTANCE.md)。

## RV 数据源与时间

缺 RV 时可显式采用各向同性三维速度先验 `v_gc~N(0,120² I)`。这里的 120 是每个笛卡尔分量的标准差；太阳总速度固定，日心 `RV=RV_GSR−n·v_sun`，其中 `n=(cos(l)cos(b),sin(l)cos(b),sin(b))`。所以中心随方向改变，而条件方差 `n^T(120² I)n=120²`，σ 仍为 120 km/s。原 `Eaction_agama.py:getrv` 的投影公式和运算顺序在新增适配器中保留；原文件不导入或改写。[Astropy GSR 投影示例](https://docs.astropy.org/en/stable/coordinates/example_gallery_rv_to_gsr.html)。

该分布只为未知的视向分量提供边缘先验，不把已观测自行替换成三维零速度。正式 MC 用每行抽样 RA/Dec 计算中心，抽取 `RV_GSR~N(0,120²)` 后相加；不再叠加一份假定的 RV 测量误差。`final_rv.method=distribution_prior`、`is_prior=true`、`uncertainty_kind=population_prior_dispersion`，并保存全部模型假设、太阳总速度及目标坐标。先验无观测记录或时刻，不参与平均和 RV 时间图。主结果和子结构结果明确标注先验来源，后者复用主 MC 的同一行 RV。各向异性/相关三维速度模型未作为此选项实现，不能把同样的 σ 不变结论套用到它们。推导、限制和使用流程见 [RV_PRIOR.md](RV_PRIOR.md)。

- Gaia 主表是合并或标为 systemic 的结果，单列于记录表；它与组成它的逐次观测不能默认视为独立。DR4 epoch 按[官方单线 DataLink](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html)和双线产品查询：`EPOCH_PARAMETERS_RVS_SINGLE/DOUBLE`，RELEASE=Gaia DR4。时间 `obs_time_rv` 是 BJD TCB−2455197.5，恢复偏移仍是 BJD TCB，不伪装成 UTC。无 RV 的 metadata 行保存在原产品。SB2 分量不能作为单星 RV 平均。实际外部产品失败状态单列。
- RV 图将所有可转换记录放在同一 BJD（TDB）轴，支持质心到达日期时间（TDB）显示。Gaia 的 BJD TCB 只转换尺度，不重复加入光行时；普通观测时间用目标方向、测站位置和光行时换算。保留质量未通过的有时刻 RV，以叉号区分，最终采用的质量/独立性规则不变。无时间、无 RV、重复产品及尺度未确认的记录不造点。历史分面函数仅保留为旧记录诊断接口，页面不再使用。
- DR3 仅变量星子集 `gaiadr3.vari_epoch_radial_velocity`，不声称对所有 DR3 目标都有 epoch。EDR3 无公开 RV epoch。
- LAMOST 使用[官方 DR12 v2.0 TAP](https://www.lamost.org/dr12/v2.0/vo)：检查 `public.stellar`（LRS AFGK 的 `rv/rv_err`，日心 km/s）及 `public.med_catalogue`（MRS 的 `rv_br1/rv_br1_err`，km/s）结构，按[官方发布列表](https://www.lamost.org/lmusers/)仅启用公开版 DR12，DR13 尚属内部版。优先查询 `gaia_source_id` 字符串；DR4 须使用已确认的官方 DR3 关联，否则扩展坐标检索并要求确认。LRS 其他只有 redshift 的类型未当作 RV 接入。某子目录失败时保留另一目录的记录，不静默回退 DR5。
- [LRS 说明](https://www.lamost.org/dr12/v2.0/doc/lr-data-production-description)：保留每夜 `obsid` 对应的同夜合并 RV。以 `uid` 查 `public.mec`，将 `obsid_list` 与 `midmjm_list` 严格配对，仅补充同一条光谱的时间，不添加第二条速度。实际 DR12 使用分号分隔，兼容文档所述连字符。实测 `midmjm_list` 是本地分钟，与光谱 `LMJMLIST` 及北京时间 `DATE-BEG/END` 一致，使用 `minute/1440 − 8/24` 转为 MJD UTC。不能仅从字段未带 L 就假定 UTC。部分旧 FITS 的 DATE-OBS 与文档所称 UTC/中点不一致，不使用该字段替代已核对的多曝光中间时间。无多历元时间时仅按目录 MJD 日编号显示全天区间，不伪造曝光时刻。
- [MRS 说明](https://www.lamost.org/dr12/v2.0/doc/mr-data-production-description)：`coadd=0` 为单曝光，`coadd=1` 为同夜合并。采用官方已校正分光谱仪零点的 BR 联合模板 RV，不再加一次零点。同一 `(obsid,coadd,lmjm)` 的 B/R 行共用 BR RV，只形成一个采用候选；全部 `mobsid`、替代 RV、质量及原始产品保留。B/R 结果冲突时不自动平均。按 `obsid` 记录组成关系，有单曝光时独立平均排除同夜合并值。质量检查 BR flag、bad_b/bad_r、fibermask 及合法 RV/误差。LMJM 为北京时间的曝光起始分钟，减 8 小时后转换 UTC；无精确时刻的合并值仅按日区间显示。巡天零点校正未消除全部光纤/曝光系统项。
- [GALAH DR3 产品说明](https://www.galah-survey.org/dr3/the_catalogues/)：CDS `J/MNRAS/506/150/spect` allspec，按自带 GaiaEDR3 ID 精确查所有重复光谱；`RVgalah/e_RVgalah`，保留 GALAH 观测 ID、Flagsp、redflag 等。另按每个观测 ID 查询 RV VAC 以保留 HJD、MJDlocal 与采用方法标记。其他 RV 产品来自同一光谱，不重复作为独立测量；采用 Gaia DR2 RV 的 GALAH 产品不作为独立巡天 RV 混入平均。不同 RV 方法的重力红移修正/巡天零点差未自动抵消。
- [APOGEE DR17 RV 说明](https://www.sdss4.org/dr17/irspec/use-radial-velocities/)：SDSS `apogeeVisit` 全部 visit；VHELIO 虽命名 heliocentric，DR17 实为 barycentric RV，误差使用 VRELERR。保留 JD、visit_id、STARFLAG、SNR、telescope 和坐标候选角距离。[SDSS 管线](https://github.com/sdss/apogee_drp/blob/master/pro/apogeereduce/rv/aploadvisit.pro)从 FITS DATE-OBS 计算 JD，按 UTC 约定处理（保留 JD 和测站元数据，不将 JD 当作 BJD）；由 telescope 区分 Apache Point 与 Las Campanas。2026-12-07 已核对真实 visit 的 SNR、JD、DATEOBS 及目标，原始响应在新增 runtime 目录。
- [DESI / NOIRLab 数据访问](https://datalab.noirlab.edu/data/desi)：`desi_dr1.mws.source_id` 为 Gaia DR3 关联，`ref_id` 为较旧的 Gaia DR2 参考，不能混用。显式选择实际 RV、误差、质量、身份、S/N 及组成字段，避免把浮点随机数 `random_id` 当作 ID。按 targetid+survey+program+healpix 与 `desi_dr1.zpix` 的 mean/min/max MJD 精确关联，匹配不唯一或时间查询失败时保留 RV 与 S/N；不默认取第一条。MJD 描述组成合并光谱的各次曝光开快门时刻，平均值及范围不代表一次曝光或系统速度历元。2026-12-07 真实服务记录验证成功；完整 NERSC 逐曝光 RV 集合仍未接入。

光谱 S/N 直接读取发布字段，维度为 1，未从 RV 误差反推，也不自动改变质量筛选：

| 巡天/产品 | 默认字段与波段 | 定义与保留信息 |
|---|---|---|
| Gaia 主表 | rvs_spec_sig_to_noise；无值时 rv_expected_sig_to_noise，RVS | 前者为合并光谱 flux/error 的中值，后者为 RV 所用 CCD 光谱组合的预期 S/N；两者分别保留 |
| Gaia 逐 transit | expected_sig_to_noise，RVS | [本次 transit 所用 CCD 光谱的预期 S/N](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html)；不以主表 S/N 代替缺失的逐历元 S/N |
| LAMOST LRS | snrg，g | [g 波段每像素 S/N 的中值](https://www.lamost.org/dr12/v2.0/doc/lr-data-production-description)；其余已发布滤光片一起保存，不以 r 替代缺失的 g |
| LAMOST MRS | snr，B 优先 | 只发布 B/R，没有 g；保留两臂各自值与原产品，显示真实波段 |
| DESI MWS | sn_b，B | [RVSpecfit B arm 每像素 S/N 的中值](https://desi-mws-dr1-datamodel.readthedocs.io/en/latest/mwsall.html)。B、R、Z 的发布值均保留。 |
| GALAH DR3 | snrc3iraf，CCD3 | CDS allspec 的 CCD3 平均 SNR/px，同时保留其他 CCD 已提供值 |
| APOGEE DR17 | snr，H | 本次 visit 光谱的每像素 S/N |

记录新增 snr、snr_band、snr_field、snr_definition、snr_values；缺失为 null/空白。不同巡天的像素尺度、分辨率和 S/N 统计定义不同，不直接视为同一种质量标度。

所有外部匹配保留方法、距离与歧义。坐标匹配默认不进入平均，需确认对象；高自行传播暂忽略透视加速度并明确记录。不同来源的 RV 零点差、SB1/SB2、变量或偏离高斯的可能性由一致性/散布提示，平均值不自动称为系统速度。

原生时间信息完整保留，新增 time_bjd_tdb、time_bjd_tdb_start/end、time_conversion_status/note/method、time_light_travel_seconds、time_observatory、time_ephemeris、time_scale_adopted 等。按 [Astropy 官方方法](https://docs.astropy.org/en/stable/time/index.html#barycentric-and-heliocentric-light-travel-time-corrections)计算 `Time.tdb + light_travel_time(barycentric)`，使用离线 builtin ERFA 星历，禁止自动下载 IERS/站点表；站点是 `config/observatories.json` 中固定的 [Astropy/IRAF 名义位置快照](https://github.com/astropy/astropy-data/blob/gh-pages/coordinates/sites.json)，附原表哈希。目标方向在完整自行可用时按自行传播，忽略透视加速度；距离未进入光行时曲率校正。自定义时间缺少测站时明确采用地心近似，位置项差异最多约 21.3 ms，不能标为已知的测站精确计时。仅日期的值转换完整日区间；合并光谱保留实际发布的时间范围。已知尺度的 HJD 可迭代求回观测者时间再转换 BJD；不能仅减常数混合。按用户于 2026-12-07 的明确选择，GALAH DR3 MJDlocal 保持时间尺度未确认，原 MJDlocal/HJD 均保留，不强行放入统一图。该实现用于 RV 时间序列，未加入 Shapiro 等额外高精度计时项。

自定义格式/尺度的同一瞬间示例仍为：UTC 2024-01-01 00:00:00 = MJD 60310 = JD 2460310.5 = TAI 2024-01-01 00:00:37 = TT 2024-01-01 00:01:09.184。北京时间是时区，输入 UTC 前需减 8 小时。统一图的日期显示为 TDB，不能标成 UTC。

## MC 绘图表达式

只对所选距离分支中实际存在的数值字段计算。`E` 直接作为轴变量时除以 100000，单位标为 `10^5 (km/s)^2`；`E-30*jphi`、`E+0`、`E/1e5`、`sqrt(jz)` 等表达式始终使用原始字段数值，结果不再缩放。原始 MC 样本及汇总表保持其物理单位。表达式不推断系数单位，不自动作其他单位转换。字段区分大小写，也支持字段字典中的别名。

数学命令采用 NumPy 的逐元素数值行为，属于明确列出的子集。支持不带前缀或 `np.`、`numpy.`、`math.` 前缀；后者也按数组逐样本运算。三角函数输入/反函数输出为弧度。中英文括号、`**` 和 `^` 均可用。

| 运算 | 支持写法 | 示例 |
|---|---|---|
| 加、减、乘、除、余数 | `+  -  *  /  %` | `E-30*jphi` |
| 乘方、括号、正负号 | `** 或 ^；( )；+x、-x` | `sqrt(vx**2+vy**2+vz**2)` |
| 平方根、立方根、平方 | `sqrt(x)、cbrt(x)、square(x)` | `sqrt(jz)` |
| 绝对值、符号 | `abs(x)、sign(x)` | `abs(jphi)` |
| 自然、十进制、二进制对数 | `log(x) / ln(x)、log10(x)、log2(x)` | `log10(jz)` |
| 稳定的 log(1+x) | `log1p(x)` | `log1p(jz)` |
| 指数、exp(x)-1 | `exp(x)、expm1(x)` | `exp(-ec)` |
| 三角函数（输入为弧度） | `sin(x)、cos(x)、tan(x)` | `sin(radians(l))` |
| 反三角函数（输出为弧度） | `arcsin / asin、arccos / acos、arctan / atan、arctan2 / atan2` | `degrees(arctan2(vy,vx))` |
| 双曲函数 | `sinh(x)、cosh(x)、tanh(x)` | `tanh(ec)` |
| 平方和的平方根 | `hypot(x,y)` | `hypot(vx,vy)` |
| 逐行较小值、较大值 | `minimum(x,y)、maximum(x,y)` | `maximum(jz,1)` |
| 截取数值范围 | `clip(x,下限,上限)` | `clip(ec,0,1)` |
| 向下、向上、四舍五入（偶数舍入） | `floor(x)、ceil(x)、round(x[,小数位数])` | `round(distance,2)` |
| 角度转换 | `radians / deg2rad、degrees / rad2deg` | `radians(l)` |
| 常数 | `pi、math.pi、np.pi；math.e、np.e、euler` | `pi*ec` |

histogram 只要求 X；scatter 才要求 X、Y。绘图类型在表单外选择，因此切换时立即调整输入框，但只有“使用保存的样本生成图形”才求值。表达式通过 AST 节点解释器执行固定函数，不使用 eval/exec，不允许索引、任意属性、导入、赋值、文件或对象访问、聚合和随机函数。开根号负数、非正数对数、除零、溢出及原始缺值保持无效，不补零；scatter 对两轴同一 sample_id 使用联合有效掩码，报告各分支实际绘图/排除数。

HTML 与 PNG 使用相同求值与显示规则。导出同时保存 `<图名>_expressions.json`，记录两轴原表达式、实际字段、原始单位、直接 E 的显示除数和有效数，可据原 MC 样本重放。文件名经过规范化，公式中的 `/` 不会形成目录路径。

手动坐标范围只改变已有图形的显示视窗，不筛选样本、不改变直方图分箱与分位数、不再次计算表达式。X/Y 均可单独指定上下界，空白边界自动确定；数值必须有限，同轴两侧同时指定时须最小值小于最大值。范围按显示数值输入，直接 E 已除以 1e5，其他表达式不额外缩放；histogram 的 Y 轴为样本数。HTML 与 PNG 使用同一范围，表达式 JSON 的 `axis_ranges` 记录 X/Y 两端值（null 表示自动）。改变范围后旧导出下载入口失效，磁盘上已保存的旧图保留；新图需重新准备下载。新生成图形恢复自动范围。

随机种子仍是正式 MC 的明确固定整数。页面“随机生成种子”默认勾选，新会话首次缺少种子时，用 Python 标准库 `secrets.randbits(32)` 产生一次新整数；从未勾选变为勾选时也生成新值。这不调用或改变 NumPy 科学抽样的全局随机状态。其他控件更新、结果绘图或页面重绘不重新生成种子；已有会话的实际数值继续保留。取消勾选保留数值并允许手动编辑。生成值和手动值都原样进入 `config.seed`，Gaia 预览使用同一个 seed，MC 仍按原 PCG64/分支 SeedSequence 方法执行。复现依赖保存的实际数值，不依赖复选框状态。

## 势模型及预设

五个模型均直接读本地 Agama 随附文件，单位 kpc、km/s、Msun，静态轴对称；每次运行固化完整 INI 与 SHA256。配置全部参数在网页展开显示。

| 名称 | 本地文件 | 文献 / 实现限制 |
|---|---|---|
| McMillan2017 | McMillan17.ini | [McMillan 2017](https://doi.org/10.1093/mnras/stw2759)，最佳轴对称盘、气体、核球、暗晕模型 |
| MWPotential2014 | MWPotential2014.ini | [Bovy 2015](https://doi.org/10.1088/0067-0049/216/2/29)，本地 Agama 物理单位版本；8 kpc/220 km/s 归一化已写入质量，不随用户太阳位置改动；解析径向力比较通过 |
| Cautun2020 | Cautun20.ini | [Cautun et al. 2020](https://doi.org/10.1093/mnras/staa1017)，收缩暗晕与 CGM；本地径向多极系数离散表示 |
| PriceWhelan2017 | PriceWhelan17.ini | [Gala/Price-Whelan 2017](https://doi.org/10.21105/joss.00388)，本地四分量 MilkyWayPotential 表示；不是最新版 Gala 模型的隐式替代 |
| PriceWhelan2022 | PriceWhelan22.ini | [Gala MilkyWayPotential2022 文档](https://gala.adrian.pw/en/v1.10.0/api/gala.potential.potential.MilkyWayPotential2022.html)，三项 Miyamoto–Nagai 指数盘近似、两项 Hernquist 核/核球、NFW 晕。2022 为模型版本名，不虚构 2022 年论文；直接加载本地原文件，完整参数见运行 INI |

每个势检查有限力、绕 Z 轴旋转对称性与动作量探针。当前不作其他动力学库转换。MW2014 还与配置对应的解析 Miyamoto–Nagai、NFW 和指数截断幂律核球的力比较（相对容差 2e-4）。这不意味着对所有轨道和科学问题验证了全模型精度。

自定义只接收静态轴对称的数值 INI 分量；支持的类型和键见 `potentials.py:parse_custom`。模板不是标准银河势。不会执行上传的 Python，不允许任意外部文件依赖；不适用 ActionFinder 的势在计算前拒绝。

PriceWhelan2022 的盘质量分解中含一项负系数，这是既定三 MN 近似的一部分，不作为独立正质量盘解释。已将其平面径向力与配置对应的 MN/Hernquist/NFW 解析表达式比较（相对容差 1e-10），并检查圆周速度、动作量探针与真实小样本轨道计算。未使用或安装 Gala 来重构、替换本地势。

## 太阳参数来源

当前页面独立选择以下参数，注册表为 `sdw/solar.py`。所有数值与来源保存在运行 `solar.references`；文献误差未加入 MC，各值作为固定条件。文献 R0 数值直接作为本项目银盘平面半径使用；不因选择太阳位置/速度缩放势。旧 `potentials.SOLAR` 保留给历史运行与科学接口，不再作为新页面的组合菜单。

| 参数 | 可选参考值 | 来源 |
|---|---|---|
| R0 [kpc] | 8.21 / 8.20 | [McMillan 2017](https://arxiv.org/abs/1608.00971)，分别为表 3 最佳拟合与表 2/6 后验均值；不是两个同义标签 |
| R0 [kpc] | 8.00 | [Bovy 2015](https://arxiv.org/abs/1412.3451)，MWPotential2014 参考尺度，非新的独立测距 |
| R0 [kpc] | 8.178 | [GRAVITY Collaboration 2019](https://arxiv.org/abs/1904.05721)，S2 轨道测距 |
| R0 [kpc] | 8.15 | [Reid et al. 2019](https://arxiv.org/abs/1910.03357)，脉泽测距 |
| z0 [kpc] | 0.0208 | [Bennett & Bovy 2019](https://arxiv.org/abs/1809.03507)，20.8 pc，项目默认 |
| z0 [kpc] | 0.025 | [Jurić et al. 2008](https://arxiv.org/abs/astro-ph/0510520)，约 25 pc |
| z0 [kpc] | 0.014 | [McMillan 2017](https://arxiv.org/abs/1608.00971)，附录采用值，非独立高度测量 |
| VLSR [km/s] | 233.1 / 232.8 | McMillan 2017 表 3 最佳拟合 / 后验均值 |
| VLSR [km/s] | 220 | [Kerr & Lynden-Bell 1986](https://doi.org/10.1093/mnras/221.4.1023)，IAU 1985 标准 |
| VLSR [km/s] | 236 / 229 | Reid et al. 2019 / [Eilers et al. 2019](https://arxiv.org/abs/1810.09466) |

太阳速度按文献列示，U 朝银心、V 朝银河旋转方向、W 朝北银极：

| 文献 | (U,V,W) [km/s] | 物理含义 |
|---|---|---|
| [Schönrich et al. 2010](https://arxiv.org/abs/0912.3693)，默认 | (11.1,12.24,7.25) | 太阳本动 |
| [Law & Majewski 2010](https://arxiv.org/abs/1003.1132) | (9,12,7) | 太阳本动 |
| [Hogg et al. 2005](https://arxiv.org/abs/astro-ph/0505057) | (10.1,4,6.7) | 太阳本动 |
| [Dehnen & Binney 1998](https://doi.org/10.1046/j.1365-8711.1998.01600.x) | (10,5.25,7.17) | 太阳本动 |
| [Wang et al. 2021](https://arxiv.org/abs/2103.10232) | (11.69,10.16,7.67) | 太阳本动 |
| [Bovy et al. 2012](https://arxiv.org/abs/1209.0759) 与 Schönrich et al. 2010 | (11.1,241.92,7.2) | 银心总速度：V=30.24×8，采用参考 R0=8 kpc；U=11.1、W≈7.2，分别引用所用文献 |

R0、z0、VLSR 与 UVW 均可自定义。UVW 区分本动输入和银心总速度输入，本动只加一次 VLSR。总速度模式禁用该控件。默认采用 R0=8.20 kpc 和 VLSR=232.8 km/s，位置为 (−8.20,0,0.0208) kpc，总速度为 (11.1,245.04,7.25) km/s。

## 扩展接口

RV 新来源写成独立查询函数，返回 `{status,records,query,reason}`，每条由 `rv.record` 构造；完成单位、时间参考、匹配、重复关系和真实查询验证后用 `register_provider(name,query)` 注册。`all` 自动包含注册来源，不改变最终 RV 的明确采用规则。

距离适配器应返回 `quantile_distance` 的结构，或扩展实际后验样本分布实现；增加分支不能复用某个其他目录的名称。势可在 `MODELS` 注册实际存在、单位明确且通过检查的 Agama INI；必须给文献和适用范围。不可仅注册名称或占位实现。
