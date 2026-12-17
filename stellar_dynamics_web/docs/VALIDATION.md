# 发布版验证

## 安装和网页

2026 年 12 月 17 日在 macOS arm64 新建 Python 3.10 虚拟环境，按 `requirements.txt` 安装依赖，使用 GCC 15 和 GSL 2.8 构建 Agama 1.0.161。`pip check` 通过。Agama 能加载随包的势配置并计算轨道和作用量。[Agama 固定提交及安装说明](https://github.com/GalacticDynamics-Oxford/Agama/blob/f302756b8af2b763db58e278e30478517dc8eea3/INSTALL)

从项目目录外执行 `start.sh`，使用暂用端口访问首页和健康检查，两者均返回 HTTP 200。程序依照项目位置读取配置和数据。Linux 和 WSL 2 的依赖配置见 [安装指南](../../README.md)，本次实际测试平台为 macOS arm64。

## 测试结果

| 检查 | 结果 |
|---|---|
| `python -B -m unittest discover -s tests -p 'test_*.py'` | 320 项，316 通过，4 项因依赖历史运行而跳过。 |
| `python -B tests/validate_workflow.py` | 用合成观测和距离目录分位数执行真实 Agama 计算。Gaia、Bailer-Jones、StarHorse 分支各 10,000 行有效结果，逐行输入校验一致，固定种子复抽一致。 |
| 绘图和保存 | 真实计算的直方图和散点图成功导出 PNG、HTML。运行 ZIP 导入后的 Parquet 样本逐列一致。 |
| 网页交互 | Streamlit AppTest 覆盖目标和候选确认、距离与 RV 控件、任务启动、绘图、保存选项、结果重载及关联模块。模拟响应保留成功、缺项与失败场景。 |
| Gaia 在线 | 使用 ESA TAP 实查一颗公开目标。DR3 source ID 查到唯一记录并验证 ID 按字符串保留。DR3 和 DR4 坐标查询各返回一条候选。 |
| 原始接口 | 随包 11 份原脚本和物理函数与原件 SHA-256 相同。原项目保护清单中的代码、配置和科研数据通过校验。 |

运行测试前进入 `stellar_dynamics_web/`，从根目录创建的虚拟环境调用 `../.venv/bin/python`。离线测试和端到端用例可在本地重跑。Bailer-Jones、StarHorse 以及各光谱巡天的实时服务状态随提供方变化，本次发布验证的实时请求覆盖 Gaia DR3／DR4。

首次并行执行全套测试和端到端验证时，PNG 导出遇到原生 `SIGBUS`。串行重跑完成两套验证，随后使用空字体缓存复测单进程和两个并发 PNG 导出，均通过。首次异常的原因尚未确定。

## 随包数据核对

| 模块 | 确认的范围 |
|---|---|
| DTG | 1,444 个文献分组标签、114,953 条身份关系、1,133 条模型记录，其中 666 个参考框启用。 |
| 星流 | 217 条轨迹、147 个登记名称、193 个文献分组、350,432 条成员或其他分类关系。 |
| 球状星团与矮星系 | 166 个球状星团、71 个银河系矮星系、2,101 条剖面分箱。 |

Zhang et al. (2024) 的 HR 成员索引与 Zenodo 逐项核对，收录 227 条关系及 131 个标签。`Zhang2024 (priv. comm.)` 补充 3,886 条 LR 关系和 286 个参考框。发布版逐条核对了 LR 的 Gaia ID 和 `group`，并用逐星物理量验证了 286 个框的中值和样本标准差。 [随包数据表](../reference_data/associations/sources/Zhang2024/README.md)

补录后运行了 63 项关联及目录测试，62 项通过，1 项因依赖历史运行而跳过。页面测试核对了同一颗星的 HR／LR 来源显示和仅有 LR 的 `g` 标签。兼容度验证使用已有的 10,000 行观测样本，286 个 LR 参考框均完成计算。

星流运行表的 Parquet 压缩调整通过逐列数据等值检查。统一文献索引、导出清单与文件校验值由 [整理脚本](../scripts/organize_membership_catalogues.py) 核对。逐源成员状态和参考框来源见 [文献关联](LITERATURE_ASSOCIATION.md)，轨迹与宽度限制见 [星流方法](STELLAR_STREAMS.md)。
