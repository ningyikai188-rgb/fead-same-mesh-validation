# 轴全量交接包 shaft_v1.1（实验设计 v2.5 第 2.3 节、第八节 7d）

> 2026-12-02 云端准备。只在笔记本（WSL2 Ubuntu 24.04）上跑，不和云端混。
> 依据：项目文档「实验设计v2_11-20」2.3 节（含 12-02"试点记录和两项决定"）、7.4 节；「轴试点结果_12-02」。
> 环境沿用支架：`~/bracket_venv`、`ccx_pardiso`（支架 v26 已装好），**不用重装**。

## 文件
| 文件 | 作用 |
|---|---|
| `shaft.py` | 单个任务：几何 → Gmsh 网格 → CalculiX 两个单位工况（弯矩、扭矩）→ 按该点的 k 合成，取圆角面最大 von Mises。**参考网格半模型切面 y = 0，两个工况都用反对称边界**（12-02 深查决定） |
| `fecore.py` | 支架冻结包里的同一个文件（sha256 `48afc6b9…2010`），未改 |
| `shaft_config.json` | 网格和运行配置。改了它配置哈希就变，旧结果会被拒绝 |
| `run_shaft.py` | 运行器：每个任务一个新进程、绑一个核、预热、`PYTHONHASHSEED=0`、`setarch -R`，可断点续跑，配置哈希不符就拒绝运行（照支架 `run_full.py`） |
| `run_all_shaft.sh` | 一键：平台核对 → 同机重复核对 → S1 → S2 → S3 → S4，每个阶段后把结果复制到 Windows |
| `check_platform_shaft.py` | 和云端参考结果比较（`reference/cloud_stage_P.jsonl`） |
| `check_repro_shaft.py` | 同机跑两遍 + 中途杀掉再续跑 |
| `status_shaft.py` | 完成表 |
| `gen_shaft_points.py` | 生成设计点（**已在云端跑过一次，不要重跑**）；`points/*.csv` 只读 |
| `reference/` | 云端用本包代码算的 6 个试点点 × 3 套网格、配置记录 |
| `cloud_checks/` | 云端做过的 y = 0 镜像等价检验（脚本和结果），笔记本不用跑 |

## 阶段（`python3 run_shaft.py --list`）
| 阶段 | 内容 | 任务数 |
|---|---|---|
| P | 平台核对：6 个试点点 × ORD-1、ORD-½、REF | 18 |
| S1 | 测试集 200 点（种子 4027）× 3 套网格 | 600 |
| S2 | 候选池 400 点（种子 4028）× 3 套网格 | 1200 |
| S3 | 参考网格误差预算：12 点 × {基准、只加密圆角、只加密轴肩区全局}；小圆角层（r 档 0）重划 2 次 | 48 |
| S4 | 半/全模型参考网格：r 最小的 3 个池点 × {半模型、全模型} × 重划 3 次 | 18 |

- 重划网格的办法：大段长度加 δ（固定端挪动，|δ| ≤ 0.001 mm，按点号生成；第 0 次 δ = 0），和支架"孔位扰动"同一类
- 普通网格 ORD-1（全局 3 / 圆角 1 mm）、ORD-½（3 / 0.5 mm）全模型；REF 半模型（y ≥ 0），圆角 min(πr/32, 0.25)，轴肩前后 20 mm 内 1.5 mm，其余 ≤ 3 mm；增长率 1.85；高阶修正"只做质量优化"
- 误差预算加密：圆角方向 r < 2.55 时 πr/64，其余 ÷ √2；全局方向只把轴肩区的 1.5 mm ÷ √2

## 怎么跑（笔记本，Ubuntu 24.04）
```
mkdir -p ~/shaft && tar xzf /mnt/c/Users/ning/bracket_runs/opensource/shaft/package/package_shaft_v1.1.tgz -C ~/shaft
cd ~/shaft && sha256sum -c MANIFEST.sha256
source ~/bracket_venv/bin/activate
export LD_LIBRARY_PATH=$HOME/bracket_venv/lib:${LD_LIBRARY_PATH:-}
export MKL_THREADING_LAYER=GNU MKL_INTERFACE_LAYER=LP64 MKL_CBWR=COMPATIBLE
nohup bash run_all_shaft.sh 10 17 > run_all_shaft.out 2>&1 &
tail -f run_all_shaft.log
```
- `10 17` = 10 个并行任务、内存预算 17 GB（WSL 给了 20 GB）。参考网格每个约 2–3 GB，加密的约 4–5 GB，全模型约 6–7 GB，运行器按内存预算排队
- 平台核对或重复核对不通过，脚本写 `STOP` 并退出：**不要开跑全量**，把 `run_all_shaft.log` 交回轴的对话
- 预计：平台核对 + 重复核对约 15 分钟；S1 + S2 约 3 小时；S3 + S4 约 1 小时（以实测为准）
- 结果在 `~/shaft/results/`，每个阶段结束复制到 `C:\Users\ning\bracket_runs\opensource\shaft\full\`
- 中途断了：重新运行同一条命令即可，已完成的任务跳过

## 平台核对的判据（同支架）
1. 每个任务节点数、单元数完全相同
2. 被高阶修正改过的任务集合相同（试点里 0 个）
3. 未修正任务：圆角应力（三种取法、各档 k、纯扭）、端部转角、纯弯最大主应力相对差 < 1e-6
4. 修正过的任务 < 1e-4

## 分析
分析脚本（读数据程序、迁移检验 7.4 节、7e 的 H1/H2/误差预算/Holm）**另外一个包**给出，必须在第一次分析全量数据之前冻结（记 sha256 和时间）。有限元跑的时候不用等它。

## v1.1（12-02 23:10）
v1 的 `run_all_shaft.sh` 第 0 步检查环境时写了 `import mkl`，但 pip 的 mkl 包没有 Python 模块，正确的环境也会报 "Python environment missing"。v1.1 只改这一行（改成检查 gmsh、numpy、scipy、pandas）。`shaft.py`、`fecore.py`、`shaft_config.json`、`run_shaft.py`、设计点、云端参考结果都和 v1 相同，配置哈希不变。
