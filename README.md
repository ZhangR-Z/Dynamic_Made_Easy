# Dynamic_Made_Easy

An easy-use tool to calculate dynamical and orbital parameters for given star, and evaluate its Galactic origin.

单颗恒星的运动学与动力学分析工具。通过中文网页查询 Gaia、选用距离和视向速度，再用 Agama 计算轨道与作用量。程序默认执行 10,000 次联合 Monte Carlo，可用同一批观测样本查看银河系子结构、DTG、星流、球状星团和矮星系关联。

## 1. 准备环境

推荐使用 **Python 3.10**，在 macOS 或 Linux 上运行。Windows 用户可使用 WSL 2 的 Linux 环境。发布验证使用 macOS arm64 和新的 Python 3.10 虚拟环境。

如果所选环境已经可以导入 Agama 并正常计算，可沿用该环境中的 Agama 安装。若需要从源码构建，先准备 C/C++ 编译器、`make`、`curl` 和 **GSL** 开发文件。GitHub 下载的目录包含网页、程序数据和银河系势参数。银河系星流轨迹以预处理数据随包提供，正常运行无需另外安装 galstreams、Gala 或 galpy。

**macOS** 使用 [Homebrew](https://brew.sh/) 可安装依赖。首次使用开发命令行工具时可运行 `xcode-select --install`。

```bash
brew install gcc gsl
```

**Ubuntu 或 Debian** 可安装以下系统依赖。如果发行版没有 Python 3.10，可先用 Conda、pyenv 或其他方式提供该版本的 Python。

```bash
sudo apt-get install build-essential libgsl-dev curl
```

## 2. 安装 Python 依赖及 Agama

下载或克隆本项目后进入包含本 README 的目录。下面的安装命令在项目内创建虚拟环境。

```bash
python3.10 -m venv .venv
.venv/bin/python -m pip install setuptools wheel
.venv/bin/python -m pip install -r requirements.txt
```

`requirements.txt` 固定了用于验证的 Streamlit、Plotly、NumPy、SciPy、pandas、Astropy、PyArrow、Matplotlib 和 requests 版本，也安装 Gaia DR3 视差零点所需的 `gaiadr3-zeropoint`。 [Gaia DR3 零点校正包](https://pypi.org/project/gaiadr3-zeropoint/0.0.5/)

**Linux / WSL 2**

```bash
sh install_agama.sh
```

**macOS**

优先用 GCC 配合其 OpenMP 运行库。在 Apple Silicon 验证中使用了 Homebrew GCC 15。如果 Homebrew 安装了不同版本，先用下面的 `ls` 查看对应的 `g++` 可执行文件，并替换示例中的 `g++-15`。

```bash
ls "$(brew --prefix gcc)"/bin/g++-*
CXX="$(brew --prefix gcc)/bin/g++-15" sh install_agama.sh
```

构建脚本下载 Agama 的固定上游提交并验证 SHA-256。脚本使用 `gsl-config` 定位 GSL，也可用 `DME_GSL_PREFIX=/path/to/gsl` 指定安装目录。编译询问是否安装 Eigen、CVXOPT、UNSIO 等可选组件时，基础网页功能可回答 `n`。若询问是否接受无 OpenMP 的构建，回答 `y` 后可使用串行 Agama。编译过程通常需要几分钟。 [Agama 官方安装说明](https://github.com/GalacticDynamics-Oxford/Agama/blob/f302756b8af2b763db58e278e30478517dc8eea3/INSTALL)

安装完可运行：

```bash
.venv/bin/python -c "import agama, streamlit, astropy, pyarrow; from zero_point import zpt; zpt.load_tables(); print('Agama', agama.__version__)"
.venv/bin/python -m pip check
```

## 3. 启动网页

```bash
./start.sh
```

打开 [http://127.0.0.1:8501](http://127.0.0.1:8501)。终端按 Ctrl+C 停止服务。若端口被占用，可改用 `./start.sh --server.port=8510`。使用已有的兼容 Conda 或虚拟环境时，激活环境后直接执行：

```bash
python -B stellar_dynamics_web/launch.py
```

在线 Gaia、距离目录与 RV 查询需要网络。星流轨迹、球状星团与矮星系比较以及已有 MC 样本的绘图使用本地数据。查询缓存、日志和可选保存的运行结果分别写入 `stellar_dynamics_web/` 下的 `runtime/`、`runs/` 和 `gc_dwarf_runs/`。

## 4. 操作流程

1. 在页面顶部选择 Gaia DR3 或 DR4，输入 ICRS 坐标或 Gaia source ID，查询后确认目标。坐标可用十进制度或时分秒／度分秒。
2. 采用一项星表距离，或输入自定义距离、误差或距离模数。可用星表结果包括 Gaia 校正视差、Bailer-Jones 的两种距离和 StarHorse。
3. 查询并确认采用的 RV。可选单次、测量平均、自定义 RV，以及缺 RV 时的分布先验。时间序列使用可转换记录的 BJD（TDB）。
4. 确认引力势、太阳参数和 MC 种子，选择是否保存后运行。自定义势可参照 [Agama INI 示例](stellar_dynamics_web/examples/custom_potential.ini)。
5. 查看逐量分位数和有效样本数，绘制直方图、散点图、Toomre Diagram 或 Action Diamond，并按需下载 CSV、Parquet、图形或整次运行 ZIP。可在结果下方运行关联模块，也可以重新载入保存的运行。

详见 [中文用户手册](stellar_dynamics_web/docs/USAGE.md)、[科学方法与字段](stellar_dynamics_web/docs/SCIENCE.md) 和 [文档索引](stellar_dynamics_web/docs/README.md)。

## 5. 数据范围与引用

发布目录包含运行需要的已整理数据，包括 **217 条星流轨迹**、DTG 和星流文献成员索引、**166 个球状星团**和 **71 个矮星系**。目录记录保留文献引用、可用维度和缺项标志；候选关联分数应结合原始文献解释。

Zhang et al. (2024) 的高分辨率成员来自 Zenodo。低分辨率逐星表、群汇总表及 286 个 DTG 参考框引用为 `Zhang2024 (priv. comm.)`，可用于成员交叉匹配和相容度比较。 [随包数据表](stellar_dynamics_web/reference_data/associations/sources/Zhang2024/README.md) · [Zhang2024 公开数据](https://doi.org/10.5281/zenodo.10780897)

请按所用目录及模型引用原文。第三方来源、发布范围和原始数据获取地址见 [数据与引用](THIRD_PARTY.md)。

## 6. 目录结构

| 路径 | 内容 |
|---|---|
| `start.sh`、`install_agama.sh`、`requirements.txt` | 启动入口、Agama 构建和 Python 依赖 |
| `stellar_dynamics_web/app.py`、`stellar_dynamics_web/sdw/` | 网页、星表查询、MC、绘图与关联模块 |
| `stellar_dynamics_web/config/`、`stellar_dynamics_web/reference_data/` | 引力势配置、测站参数、星流轨迹和文献目录 |
| `stellar_dynamics_web/examples/`、`stellar_dynamics_web/docs/` | 示例、操作指南和科学方法 |
| `stellar_dynamics_web/tests/` | 页面、数据、科学函数和保存回归测试 |
| `codeparts/`、目录顶层的原计算脚本 | 网页复用的物理函数与原计算接口溯源 |

## 7. 检查安装和运行测试

```bash
cd stellar_dynamics_web
../.venv/bin/python -B -m unittest discover -s tests -p 'test_*.py'
```

进一步运行 `../.venv/bin/python -B tests/validate_workflow.py` 可以用明确标注的合成观测执行三组各 10,000 次真实 Agama 计算，并验证逐行配对、图形和运行 ZIP 往返。验证记录见 [发布版验证](stellar_dynamics_web/docs/VALIDATION.md)。

## 许可证

本项目自有代码和文档采用 [MIT 许可证](LICENSE)。随包的第三方代码、引力势配置、星表和通讯资料分别适用其来源条款，详见 [第三方数据与引用](THIRD_PARTY.md)。
