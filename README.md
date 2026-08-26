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
├── prepare_pdb_md.py         # PDB ID/本地 PDB：清洗、溶剂化、加盐、生成 OpenMM 输入
├── 1_setup_project.py        # 建项目：文件、引擎、MSM 分析器（支持 prepared/）
├── 2_strategy.py             # 自适应策略（generator 函数 + 收敛判据）
├── worker_main.py            # 本地 native worker（独立进程）
├── 3_run.py                  # 主程序：worker + 策略事件循环
├── 4_analyze.py              # 最终 MSM 汇总 / CSV 导出
├── configuration.cfg         # 资源配置（本地 + HPC 示例）
├── hpc/submit_slurm.sh       # SLURM 提交模板（RADICAL-Pilot 路径）
├── requirements.txt
└── setup.sh                  # 一键环境安装（venv + MongoDB）
```

## 快速开始：先做准备，再计算

仓库原来的 alanine 是一个很小的 smoke test。对典型的 RCSB PDB ID，
不要把原始 PDB 直接交给 MD；先执行下面两步。第二步只向 MongoDB
注册输入文件，**不会创建轨迹，也不会启动计算**。

```bash
bash setup.sh                 # 建 venv、装依赖、启动本地 MongoDB
source .venv/bin/activate

# 例：ubiquitin 的 RCSB PDB ID；可换成任意四字符 PDB ID
python prepare_pdb_md.py --pdb-id 1UBQ
python 1_setup_project.py \
    --project 1ubq-md --prepared-dir prepared/1ubq

# 计算资源就绪后才执行；这一步才会产生轨迹
python 3_run.py --project 1ubq-md \
    --initial-trajs 4 --initial-length 100000 \
    --n-loops 3 --loop-trajs 4 --loop-length 50000
python 4_analyze.py --project 1ubq-md \
    --prepared-dir prepared/1ubq --export-dir out/1ubq
```

`prepare_pdb_md.py` 的输出是一个小而完整的部署包：

```
prepared/1ubq/
├── source.pdb       # RCSB 原始文件（用于溯源）
├── topology.pdb     # 单模型、加氢、溶剂化、0.15 M 离子后的拓扑/坐标
├── system.xml       # PME + Amber14 + TIP3P 的 OpenMM System
├── integrator.xml   # Langevin，300 K，0.002 ps = 2 fs
└── manifest.json    # SHA256、清洗统计、参数、原子/粒子数和存储策略
```

其中 `source.pdb` 只保留一份，清洗中间文件在临时目录中自动删除。
若当前环境还没装 OpenMM，可以先运行
`python prepare_pdb_md.py --pdb-id 1UBQ --plan-only` 完成下载和源文件
检查；安装依赖后用 `--force` 重跑即可。缺失重原子或缺失环区的体系建议
额外安装 PDBFixer（conda-forge），例如
`conda install -c conda-forge pdbfixer`，并在确认建模合理后使用
`--add-missing-residues`。

### 存储受限时的默认策略

- `1_setup_project.py` 对 prepared 系统默认每 **100 个积分步**保存一帧，
  即 200 fs/帧；仍保留低频的全原子 `master.dcd`，因此自适应挑帧功能不
  会失效，同时保存 `protein.dcd` 供 PyEMMA 分析。
- 每条轨迹开始前默认做能量最小化和 1000 步不写盘的热化；可用
  `--no-minimize` 或 `--equilibration-steps 0` 明确关闭。
- `prepare_pdb_md.py` 和 `1_setup_project.py` 都不运行 MD；轨迹只会在
  明确执行 `3_run.py` 后写入项目的 `shared_path`。不要把 shared path
  放在仓库内。
- 粗略磁盘估算为
  `12 × 原子数 × (积分步数 / output_stride)` 字节/条全原子 DCD，
  再加上分析子集和少量头信息。若仍不足，增大 `--output-stride`，但
  必须相应增大 MSM/tICA lag，并确保每条轨迹至少有几十帧。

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

### Step 0 —— `prepare_pdb_md.py`：PDB ID 的计算前准备

这是典型 PDB ID 部署新增的步骤。脚本从 RCSB 下载（或读取
`--input` 本地文件），进行以下**不耗 MD 轨迹存储**的准备：

1. 检查原子数、链数、模型数、alternate location 和 CRYST1；
2. 只保留第一个模型和首选 alternate location；默认去掉晶体水、离子
   和未参数化配体（这些 HETATM 会记录在 `manifest.json`）；
3. 有 PDBFixer 时补齐缺失重原子/氢，并可显式用
   `--add-missing-residues` 建模缺失环区；
4. 用 OpenMM `Modeller` 按 1.0 nm padding 溶剂化，去离子后中和并加入
   0.15 M 盐；
5. 生成与坐标严格匹配的 `topology.pdb`、`system.xml` 和
   `integrator.xml`，最后检查原子数等于 System 粒子数且存在周期盒。

默认采用 `amber14-all.xml` + `amber14/tip3p.xml`、PME、1 nm cutoff、
NPT（1 bar，300 K）。任意配体/金属的正式模拟需要单独的参数化流程；
不能因为 PDB 能下载就假设力场已经覆盖它。该脚本从不调用
`Simulation.step()`，所以运行准备命令不会偷偷消耗计算配额或生成 DCD。

### Step 1 —— `1_setup_project.py`

对 `--prepared-dir prepared/1ubq`，脚本把三份输入加载到 AdaptiveMD 的
MongoDB FileStore，并注册：

- 创建 `Project('1ubq-md')`，所有对象（文件、引擎、轨迹、任务、模型、
  worker）都存入 **MongoDB**（框架用 DB 作为进程间通信层）；
- 加载 `topology.pdb`、`system.xml`、`integrator.xml`（`File.load()` 会
  把输入内容存进 DB 的 FileStore）；
- 创建 `OpenMMEngine` 并注册两类输出：
  - `master.dcd`：低频全原子帧 —— **主动采样时作为取帧来源**（必须有
    `selection=None` 的输出，否则 `find_ml_next_frame` 无法分叉）；
  - `protein.dcd`：仅分析选择集 —— PyEMMA 实际分析的对象；
- 创建 `PyEMMAAnalysis`（默认 featurizer：`add_backbone_torsions`，
  即蛋白主链二面角），名为 `pyemma`。

两类 DCD 使用相同的 `output_stride`。每条 trajectory 还会在写盘前
默认最小化并做 1000 步不写盘的热化；这些步骤不计入生产轨迹长度。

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

### PDB ID（推荐入口）

```bash
python prepare_pdb_md.py --pdb-id 4INS --output-dir /scratch/$USER/prepared/4ins
python 1_setup_project.py --project 4ins-md \
    --prepared-dir /scratch/$USER/prepared/4ins \
    --shared-path /scratch/$USER/admd/4ins-md --platform CUDA
```

若用本地 PDB，把 `--pdb-id` 换成 `--input protein.pdb`。脚本默认针对
“蛋白 + 水 + 盐”的典型体系；PDB 里的配体、金属和特殊残基若要保留，
请先单独做 GAFF/GAFF2、CGenFF 或其它适用参数化，并把相应力场文件
传给准备脚本，不能直接套 Amber 蛋白力场。

### 已有系统输入

若已经有**已溶化、带周期性边界且盒子容纳全部原子**的 PDB，也可以参考
`system/alanine/make_system.py` 用当前 OpenMM 生成同目录的
`topology.pdb`、`system.xml` 和 `integrator.xml`，再通过
`1_setup_project.py --prepared-dir <目录>` 注册。无论哪种入口，都要用
当前版本的 OpenMM/MDTraj 检查 PDB 解析是否丢原子，并确认
`system.getNumParticles() == topology.getNumAtoms()`。

最后按体系大小调 `--loop-length`（步数）、`--output-stride`、`msm-lag`
和 `tica-lag`（一般 lag 应明显大于最快运动的时间尺度）。**轨迹不要太短**：
几十步的轨迹里特征几乎是常数，tICA 会报 `ZeroRankError`；分析 stride 为
100 时，建议每条生产轨迹至少 10000 个 native steps（得到约 100 帧）。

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
| `engine/openmm/openmmrun.py` | `simtk.*` -> `openmm.*`；`DCDReporter` 原子子集关键字双兼容（OpenMM 8.0 `atomIndices` / ≥8.1 `atomSubset`）；修正平台属性名（`CPU_Threads` -> `Threads` 等）；消除裸 `except`；修复 selection 分支误用 `md.reporters.DCDReporter` 的 bug；新增每条轨迹的最小化和不写盘热化选项 |
| `analysis/pyemma/_remote.py` | 适配 PyEMMA 2.x（`tica(data, lag=, weights=, stride=)` 函数接口，旧版 `lagtime=` 自动回退）；返回值全部转成 JSON 安全类型（ujson 写 `output.json` 存 DB） |
| `analysis/pyemma/emma.py` | `PythonTask(self, resource_name, ...)` 位置参数错位 -> 关键字参数 |
| `system/alanine/make_system.py` | 修正积分步长单位：`0.002 ps = 2 fs`，并同步修正仓库内 `integrator.xml` |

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
