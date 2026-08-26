# AdaptiveMD 完整项目：自适应 MD + 马尔可夫态模型（OpenMM 引擎）

基于 [AdaptiveMD](https://github.com/markovmodel/adaptivemd) 框架（FU Berlin，
J.-H. Prinz, F. Noe 等）搭建的完整可运行项目。框架会自动完成：

```
跑 MD 轨迹 ──> PyEMMA 分析（特征 -> tICA -> k-means -> MSM）
      ▲                                │
      └──── 由当前 MSM 挑选"最缺采样"的构象，
             从这些帧分叉继续模拟（主动采样）──┘
```

**注意**：上游仓库已于 2025-08-01 归档（read-only）。本项目 `framework/`
目录内是 master 分支代码 + 针对当前依赖（Python 3.10–3.12、OpenMM ≥ 8、
PyEMMA 2.x、pymongo 4）的兼容性修补，见文末"框架补丁说明"。

> ✅ 本项目已端到端验证（Debian 13 / Python 3.12 / OpenMM 8.6 /
> PyEMMA 2.5.12 / MongoDB 8.0 / 2 核 CPU）：探索阶段 MD → PyEMMA MSM 入库
> → 逆平衡分布挑帧 → `mdconvert` 从源轨迹分叉新轨迹 → 重建 MSM →
> 收敛判据生效，全部环节跑通。

---

## 目录结构

```
adaptive_md_demo/
├── framework/                # 打补丁的 AdaptiveMD 框架（pip install -e 安装）
│   └── adaptivemd/
│       ├── engine/openmm/    # OpenMMEngine + openmmrun.py（OpenMM 8 版）
│       └── analysis/pyemma/  # PyEMMAAnalysis + remote_analysis（PyEMMA 2.x 版）
├── system/alanine/           # 体系文件：丙氨酸二肽 Ac-ALA-NMe（TIP3P 水盒）
│   ├── alanine.pdb           #   仓库原始 PDB（有缺陷，仅存档）
│   ├── alanine_clean.pdb     #   清洗后的 PDB：ACE/ALA/NME 标准残基 + 修正盒子
│   ├── system.xml            #   OpenMM 力场系统（amber99sb + tip3p, PME）
│   ├── integrator.xml        #   Langevin 积分器（300 K, dt=2 fs）
│   └── make_system.py        #   清洗 PDB + 用当前 OpenMM 重新生成两个 XML
├── 1_setup_project.py        # 建项目：文件、引擎、MSM 分析器
├── 2_strategy.py             # 自适应策略（generator 函数 + 收敛判据）
├── worker_main.py            # 本地 native worker（独立进程）
├── 3_run.py                  # 主程序：worker + 策略事件循环
├── 4_analyze.py              # 最终 MSM 汇总 / CSV 导出
├── configuration.cfg         # 资源配置（本地 + HPC 示例）
├── hpc/submit_slurm.sh       # SLURM 提交模板（RADICAL-Pilot 路径）
├── requirements.txt
└── setup.sh                  # 一键环境安装（venv + MongoDB）
```

## 快速开始

```bash
bash setup.sh                 # 建 venv、装依赖、启动本地 MongoDB
source .venv/bin/activate

python system/alanine/make_system.py  # 首次：清洗 PDB + 生成 OpenMM XML
python 1_setup_project.py             # 创建项目 alanine-demo（幂等，可重复执行）
python 3_run.py                       # 跑自适应采样（前台，Ctrl-C 可中断）
python 4_analyze.py --export-dir out/ # 查看/导出最终 MSM
```

`3_run.py` 主要参数：

```bash
python 3_run.py \
  --initial-trajs 4  --initial-length 200 \   # 探索阶段：4 条 x 200 步
  --n-loops 3        --loop-trajs 4  --loop-length 200 \
  --msm-states 5 --msm-lag 2 --tica-lag 2 --tica-dim 2 \
  --min-total-counts 200        # 收敛判据：MSM 计数矩阵总计数
  # --require-ergodic           # 收敛判据：计数矩阵完全连通
  --timeout 7200                # 最长运行时间（秒，0 = 不限）
```

每一步的日志在 `worker.log`（worker 子进程的 stdout/stderr，
含 OpenMM 与 PyEMMA 的完整输出）。

## 工作流程详解

### Step 1 —— `1_setup_project.py`

> 首次使用前先运行 `python system/alanine/make_system.py`。仓库原始
> `alanine.pdb`（2018 年 MDTraj 导出）有两个缺陷：同一残基内两个原子
> 同名 `H`（新版 OpenMM 会直接丢掉一个原子），以及 CRYST1 盒子（2 nm）
> 装不下坐标（~2.1 nm）。脚本会把封端分子拆成标准 `ACE/ALA/NME` 三个
> 残基、重命名原子，并自动把盒子修正为容纳全部坐标，再用当前 OpenMM
> 生成 `system.xml` / `integrator.xml`。

- 创建 `Project('alanine-demo')`，所有对象（文件、引擎、轨迹、任务、
  模型、worker）都存入 **MongoDB**（框架用 DB 作为进程间通信层）；
- 加载体系文件：`alanine_clean.pdb`、`system.xml`、`integrator.xml`
  （`File('file://...').load()` 会把文件内容存进 DB 的 FileStore）；
- 创建 `OpenMMEngine` 并注册两类输出：
  - `master.dcd`：全原子、每步存一帧 —— **主动采样时作为取帧来源**
    （必须有 selection=None 的输出，否则 `find_ml_next_frame` 无法分叉）；
  - `protein.dcd`：仅肽原子 —— PyEMMA 实际分析的对象；
- 创建 `PyEMMAAnalysis`（featurizer：`add_backbone_torsions`，
  即肽主链二面角），名为 `pyemma`。

### Step 2 —— `2_strategy.py`（核心）

策略是一个 Python **generator 函数**：每次 `yield` 交回一个"条件"
（callable，任务完成前返回 True）。框架的 `ExecutionPlan` 在
`project.trigger()` 时推进 generator，所有条件都满足后才执行下一段。

```python
trajs = project.new_ml_trajectory(engine, length, number)  # 从 MSM 挑帧
tasks = [engine.run(t) for t in trajs]
project.queue(tasks)
yield [t.is_done for t in tasks]        # 等这批轨迹全部跑完
task = modeller.execute(list(project.trajectories))
project.queue(task)
yield task.is_done                      # 等 MSM 重建完成
```

- **挑帧原理**：`project.find_ml_next_frame(n_pick)` 读取最新模型的
  计数矩阵 C，按**逆平衡分布** `q_i = 1/Σ_j C_ij` 给每个状态赋概率
  ——采样越少的状态越可能被选中；然后在被选中状态的离散轨迹里随机取
  一帧，`new_ml_trajectory` 从这些帧分叉新轨迹（用 `mdconvert` 从
  源轨迹提取初始坐标）。
- **收敛判据** `msm_converged()`：目前是最简实现（总计数达到阈值；
  可选要求计数矩阵完全连通）。真实研究请替换为 Chapman–Kolmogorov
  检验、implied timescales 平台、Perron–Frobenius gap 等（模型里已
  存 P、C、MSM 特征值/左右特征向量，见 `4_analyze.py`）。

### Step 3 —— `3_run.py`

以子进程启动 native worker（`worker_main.py`），把策略挂到项目上，
循环 `project.trigger()` 直到 `project.events_done()`，最后通过 DB
发送 `shutdown` 命令让 worker 退出。

### Step 4 —— `4_analyze.py`

打印最新模型的输入统计、P 矩阵、每个状态的计数、是否遍历
（ergodic）、implied timescales `τ_i = −lag/ln|λ_i|`，并导出 CSV。

## 换成自己的体系

1. 准备 `protein.pdb`（**已溶化、带周期性边界、盒子装得下所有原子**
   的坐标；用当前版本的 OpenMM/MDTraj 检查一遍 PDB 解析是否丢原子）；
2. 参考 `system/alanine/make_system.py` 写你的构建脚本，用 OpenMM
   生成 `system.xml` / `integrator.xml`（换你的力场即可，注意
   OpenMM 8 力场文件名：`amber99sb.xml`、`amber99sbildn.xml`、
   `charmm36.xml`、`tip3p.xml` ...）；
3. 在 `1_setup_project.py` 里改 `File(...)` 路径、
   `engine.args`（平台：`-p CPU / CUDA / OpenCL`）、
   输出类型与 `PyEMMAAnalysis(features=...)`；
4. 按体系大小调 `--loop-length`（步数）、`msm-lag`、`tica-lag`
   （一般 lag 应明显大于最快运动的时间尺度）。**轨迹不要太短**：
   几十步的轨迹里特征几乎是常数，tICA 会报 `ZeroRankError`
   （demo 默认 200 步/条起步）。

## 上 HPC（RADICAL-Pilot）

框架原生支持通过 RADICAL-Pilot 把任务分发到集群：

1. 计算节点安装同样的环境（`setup.sh`，含 `radical.pilot`、`saga`）；
2. 在 `configuration.cfg` 里添加资源块（见文件内注释）；
3. 计算节点上运行 worker（或提交 `hpc/submit_slurm.sh`）：

```bash
adaptivemdworker alanine-demo -d <db-host> -p 27017 -v
```

`3_run.py` 的事件循环脚本可以放在登录节点，通过
`--dblocation <db-host>:27017` 连同一个 DB —— 调度与分析在登录节点，
MD 在计算节点。

## 框架补丁说明（相对归档的 master）

| 文件 | 修补内容 |
|---|---|
| `setup.py` / `setup.yaml` / `pyproject.toml` | `yaml.safe_load`；`install_requires` 去掉不存在的 `python`；新增 `pyproject.toml` 提供构建依赖 |
| `__init__.py` | `import imp`（Python 3.12 已移除）-> `importlib.util.find_spec` |
| `util.py` | `pkg_resources`（setuptools ≥ 84 已移除）-> `importlib.metadata` 回退 |
| `mongodb/object.py` | `Collection.remove` -> `delete_one`；`find_and_modify` -> `find_one_and_update`（pymongo 4）；`if collection:` 真值测试（pymongo 4 禁止）-> `is not None` |
| `mongodb/syncvar.py` | `find_and_modify(query=)` -> `find_one_and_update(filter=)`（pymongo 4） |
| `mongodb/base.py` | `hex_t` 在 py3 下会拼出 `'0x..L'` 后缀（移植 bug）-> 纯 `hex()`，否则 GridFS 文件永远查不到 |
| `worker.py` | `Worker(heartbeat=None)` 默认值导致 `'>' not supported between float and NoneType` -> 默认 10（与官方脚本一致） |
| `engine/openmm/openmmrun.py` | `simtk.*` -> `openmm.*`；`DCDReporter` 原子子集关键字双兼容（OpenMM 8.0 `atomIndices` / ≥8.1 `atomSubset`）；修正平台属性名（`CPU_Threads` -> `Threads` 等）；消除裸 `except`；修复 selection 分支误用 `md.reporters.DCDReporter` 的 bug |
| `analysis/pyemma/_remote.py` | 适配 PyEMMA 2.x（`tica(data, lag=, weights=, stride=)` 函数接口，旧版 `lagtime=` 自动回退）；返回值全部转成 JSON 安全类型（ujson 写 `output.json` 存 DB） |
| `analysis/pyemma/emma.py` | `PythonTask(self, resource_name, ...)` 位置参数错位 -> 关键字参数 |

其余核心模块（project/worker/task/scheduler/mongodb 等）master 分支
已是 Python 3，未改动；`adaptivemd/rp/`（RADICAL-Pilot 客户端层）
仍为 Python 2 遗留代码，仅在使用 RADICAL-Pilot 时才被导入——本地
native worker 不需要它，HPC 部署时请注意这一点。

## 常见问题

- **`import adaptivemd` 报 openmm/pyemma 相关 ImportError**
  → 确认 `pip install -e ./framework` 用的是本项目的 framework
  （上游 master 直接 pip 安装时同样可以，但建议用本目录版本）。
- **OpenMM 反序列化 system.xml 失败**
  → `python system/alanine/make_system.py` 用当前 OpenMM 重新生成。
- **任务一直 created 不 running**
  → worker 是否存活？看 `worker.log`；MongoDB 是否可连
  （`1_setup_project.py` 能跑通即说明 DB 正常）。
- **MSM 不收敛 / 状态数不对**
  → 正常：小 demo 数据量有限。加 `--n-loops`、`--loop-length`、
  或调小 `--msm-states`；研究用途请实现自己的收敛判据。
- **`find_ml_next_frame` 返回空**
  → 引擎必须有 `selection=None` 的输出类型（`master`），且模型
    计数矩阵至少每行非零。

## 参考资料

- 框架仓库（已归档）: https://github.com/markovmodel/adaptivemd
- 文档: https://adaptivemd-dev.readthedocs.io/
- AdaptiveMD 方案图: 仓库根目录 `AdaptiveMDScheme_small.png`
- PyEMMA: https://pyem.ma | MDTraj: https://mdtraj.org | OpenMM: https://openmm.org
