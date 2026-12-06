# 全量运行交接包 v26（实验设计 v2.4 + 补充一至三，支架）——冻结版本

> 云端 2026-11-21 准备。全量**只在笔记本（WSL2 + Ubuntu 24.04）上跑**，不和云端混。
> 方案依据：项目文档「实验设计v2_11-20」（v2.4 及"v2.4 补充"一至三）、「开跑前检查结果」、「交接包v24说明」、「交接包v25说明」、「交接包v26说明」。
> **v26 是冻结版本**（「实验设计」v2.4 补充三）。和 v25 相比**只改了 `analysis/analyze.py`**（纯 bug 修复）和 README / HANDOFF 的命令：
> - H6：要抽的点数大于可抽点数，或某一层的点数少于该层要抽的点数时，跳过这个 k，日志和报告里写"点数不够，跳过"（v25 在 20 点彩排里因此崩溃）
> - 所有 H：数据不够时输出"数据不足"这一行（原来有几条会悄悄省略）；H2 在候选池点数少于主动学习需要的点数时跳过
> - 每个分析步骤加保护：真出错时不崩溃，记"出错（未判定）"，完整报错写进输出目录的 `errors.log`，报告照常写出，**退出码 2**（要停下看）。数据不足不算出错
> - README 第二节：对照 A 挪到分析之前；彩排分析和最终分析的命令加上 `--control-a`（原来没带这个参数，H3a 永远"数据不足"）
> - 有限元部分、`plan.json`、配置哈希都没变；**冻结哈希只有 `analyze.py` 一行变了**（见第二节）
>
> v25 的改动（相对 v24，仍然有效）：
> - `run_full.py`：**每个求解任务用 `taskset` 绑到一个 CPU 核**（每个 worker 从核号池里拿一个固定、互不相同的核；`--workers` 超过可用核数时自动减到核数；日志每行末尾记 `core=<核号>`）；**开跑前预热**（在同样的最小环境里导入一次 numpy、gmsh、fecore、meshrules，让 `.pyc` 缓存总是已经存在）；每个求解进程固定 **`PYTHONHASHSEED=0`**
> - `check_repro.py`：**分档判据**（见第二节）；分开打印两类任务的最大差；不通过时退出码非零
> - `check_platform.py`：新增 `--same-machine`（每次新会话核对用，同机分档判据）；不加这个开关时，跨机器平台核对的判据和 v24 完全相同
> - `setup_env.sh`：编译 CalculiX 时加 `-I$VENV/include`，并先检查 `mkl_service.h` 是否存在（v24 在笔记本上缺这个，编译失败）
>
> **为什么分档**：被 Gmsh 高阶修正过的少数粗网格（试点 30 个任务里 6 个），修正优化跑满 100 步都不收敛，会把内存布局带来的 1e-7 级舍入差放大。绑核、预热、固定哈希种子后，同一台机器上仍有 ≤ 约 1e-4 的抖动，做不到逐位一致。没被修正的任务始终逐位一致。
>
> `analysis/` 一个字节都没改，冻结哈希和 v24 相同；`config.json`、`bracket2.py`、`fecore.py`、`meshrules.py`、`points/`、`reference/`、`ccx/` 也没改，配置哈希仍是 `edb24c100ed1eeda`（云端版本号；笔记本上因为 CalculiX 二进制不同，哈希是另一个值，这是正常的）。
> **用 v24 跑出的平台核对和 check_repro 结果作废**，从平台核对重新开始，见第零节。

## 文件
| 文件 | 作用 |
|---|---|
| `setup_env.sh` `requirements.txt` | 一次性重建环境：系统包、Python 3.13 虚拟环境（固定版本）、编译 CalculiX 2.21 + oneMKL PARDISO |
| `ccx/ccx_2.21_src_patched.tar.bz2` | 云端编译用的**同一份** CalculiX 源码（Debian 2.21-1 源码包 + `ccx_pardiso_patch.diff`） |
| `config.json` | 冻结的网格和运行配置（v2.2）。改了它，配置哈希就变，旧结果会被拒绝 |
| `bracket2.py` `fecore.py` `meshrules.py` | 单点求解（每个网格一个独立进程） |
| `run_full.py` | 全量运行器：`--list` 看各阶段任务数；`--stage X` 运行；可断点续跑 |
| `control_a.py` | 对照 A（固定网格，三个单位力叠加） |
| `test_superposition.py` | 叠加法验证（云端已通过：差 4e-7）；若要重跑，命令前加 `taskset -c 0` |
| `status.py` | 完成表 |
| `check_platform.py` | 笔记本 vs 云端参考结果对比（v2.2 判据）；加 `--same-machine` 时用同机分档判据（每次新会话核对） |
| `check_repro.py` | 同一台机器跑两次、中途杀掉再续跑，结果是否一致（分档判据，见第二节） |
| `points/*.csv` | 全部设计点（只读，不重新生成） |
| `reference/` | 云端用参考配置（= v2.2 配置）算的 6 个试点点 × 5 套网格；当时的配置和版本记录 |
| `analysis/` | 预定分析（`plan.json` 设置；`analyze.py` 主程序） |
| `pre_run_tests/` | 开跑前测试的原始结果和彩排报告（只作记录） |

各阶段任务数（`python3 run_full.py --list`）：P 30、R 180、A1 96、A2 12、A3 1000、A4 3、B1 1000、B2 3000、C1 800、C2 600、C4 100；另有对照 A（`control_a.py`，6 次求解）。

## 零、这台笔记本从 v25 换到 v26（只做一次；阶段 A 可以继续跑，不用停）
有限元部分和 v25 完全相同，**已有结果全部留用**（平台核对、check_repro、stage R、对照 A、阶段 A），不删任何东西，不重装环境。只换分析脚本和文档：
```
mkdir -p ~/v26_tmp && tar xzf /mnt/c/Users/ning/bracket_runs/opensource/full/package_v26.tgz -C ~/v26_tmp
cd ~/v26_tmp && sha256sum -c MANIFEST.sha256
diff -rq ~/v26_tmp ~/bracket | grep -v "^Only in $HOME/bracket"   # 应只列出 analysis/analyze.py、README_full.md、HANDOFF_PROMPT.md、MANIFEST.sha256
cp ~/v26_tmp/analysis/analyze.py ~/bracket/analysis/analyze.py
cp ~/v26_tmp/README_full.md ~/v26_tmp/HANDOFF_PROMPT.md ~/v26_tmp/MANIFEST.sha256 ~/bracket/
cd ~/bracket && sha256sum -c MANIFEST.sha256 2>/dev/null | grep -v ": OK$"   # 不应输出任何行（结果目录不在清单里）
```
然后在 `~/bracket` 里：重跑 20 点彩排分析（第二节，带 `--control-a`，用已有的 stage R 和对照 A 结果，退出码应为 0）→ 生成 `FROZEN_SHA256.txt` 并核对 → 阶段 A 跑完后再跑闸门分析。
（新机器从头装：跳过本节，按第一节、第二节做。）

## 一、环境（第一次）
用户已经做好：WSL2 装了 **Ubuntu-24.04**（并设为默认；另有一个 26.04 不要用），`C:\Users\ning\.wslconfig` 为 `memory=20GB, processors=24, swap=8GB`（笔记本 32 个逻辑处理器、31.2 GB 内存）。Windows 已设为插电不睡眠。
1. 打开 Ubuntu 24.04（PowerShell 里 `wsl -d Ubuntu-24.04`），确认 `cat /etc/os-release` 是 24.04
2. 解压到 Linux 自己的目录（**不要在 /mnt/c 下运行**，慢而且容易出文件锁问题）：
   ```
   mkdir -p ~/bracket && tar xzf /mnt/c/Users/ning/bracket_runs/opensource/full/package_v25.tgz -C ~/bracket
   cd ~/bracket && sha256sum -c MANIFEST.sha256 && bash setup_env.sh
   ```
3. 把 setup_env.sh 最后打印的三行加进 `~/.bashrc`，重开终端

## 二、开跑前（实验设计第八节第 3 步）——全部通过才开始全量
```
cd ~/bracket
python3 run_full.py --list
python3 run_full.py --stage P --root results_platform --config reference/config_at_reference.json --workers 6 --mem-gb 14
python3 check_platform.py --root results_platform --ref reference/cloud_stage_P.jsonl
python3 check_repro.py                                          # 同机可重复 + 杀掉续跑（分档判据）
python3 run_full.py --stage R --root results_rehearsal --workers 8 --mem-gb 16   # 20 个测试点，全部网格
taskset -c 0 python3 control_a.py results_rehearsal/controlA    # 对照 A（6 次求解；在分析之前跑；它在自己进程里求解，所以整条命令绑到 1 个核）
python3 analysis/analyze.py --source full --root results_rehearsal --rehearsal20 --out rehearsal_report --quick --jobs 8 --control-a results_rehearsal/controlA/control_A.csv
sha256sum analysis/*.py analysis/plan.json config.json bracket2.py fecore.py meshrules.py run_full.py > FROZEN_SHA256.txt
```
**平台核对的判据（v2.2，6.1）**，全部满足才通过：
1. 每个任务的节点数、单元数完全相同
2. 被 Gmsh "质量优化"改过网格的任务名单完全相同（脚本会打印两边的名单）
3. 没被改过的任务：圆角应力（平均、不平均）、孔边应力、最大变形相对差 < 1e-6
4. 被改过的任务（只在 t = 3 一带的粗网格）：圆角应力、变形 < 1e-4，孔边应力 < 2e-3
不通过就停下，把 `check_platform.py` 的输出原样发给用户。**特别是：如果只在"被修正网格的孔边应力"上超过 2e-3，也停下，交回 claude.ai 的深查对话，不要自行放宽。**

**`check_repro.py` 的判据（同一台机器，v2.4 补充二）**，全部满足才通过（退出码 0）：
1. 所有任务：节点数、单元数、`ho_moved_nodes` 完全相同
2. 没被修正的任务（`ho_moved_nodes = 0`）：相对差 < 1e-6
3. 被修正的任务（`ho_moved_nodes > 0`）：圆角应力（平均、不平均）和最大变形 < 1e-4，孔边应力 < 5e-4
输出里分开列出两类任务的最大差。**被修正的任务超出容差，就停下，交回 claude.ai 的深查对话**；判据不放宽。云端参考：v25 的重复运行差 2.7e-5，杀掉再续跑差 5.5e-5。

**20 点彩排分析的预期**：只有 20 个点（14 个当候选池），所以 H6、H2 会显示"数据不足"，报告末尾列出"点数不够，跳过"；H4、H7 没有加密和重划数据，也是"数据不足"。这些都正常，**退出码应为 0**。退出码 2 表示有步骤出错，把 `errors.log` 发给用户。

`FROZEN_SHA256.txt` 和时间发给用户写进「实验设计」——这一步之后不再改任何代码和配置。分析脚本在 v26 里的 sha256 应为（和 v24/v25 比只有 `analyze.py` 变了）：
```
0f031e4db2d3b38edc6f19f880490ea9d18804f0357f62e2f3781793b629f7f4  analysis/analyze.py
1d871861aea5b8e6494f479a85e79a293b32784ac435535cd8ef85d4f4aac221  analysis/plan.json
8a9fe93a6c93d37729243e24c49e841c979d7b02cd9e3062df251b1c6df369ac  analysis/models.py
aeb5d2fc634a13796ee70820cd39faba0f0dd95c033a35157d56190a16382fb9  analysis/stats.py
a7ce8902242bbb62a288b9538da31aae460d7b837d64a31e336ddca37a8438da  analysis/data.py
b9c9b7e49f9610d2e6cb69131a12b1ecf59e17398ba8cb4af397b65eb985e981  analysis/rehearsal_data.py
```
`FROZEN_SHA256.txt` 里这几行必须和上面一致；不一致说明分析脚本被改过，停下告诉用户。

## 三、全量（阶段和闸门）
所有正式结果放在 `~/bracket/results`（同一个配置哈希）。命令：
`python3 run_full.py --stage <X> --root results --workers 8 --mem-gb 16`
（并行数和内存预算只在命令行给，不进配置哈希。每个 worker 占一个核，`--workers` 不要超过 WSL 的核数（24）。REF2 约 3 GB/个，A1 加密变体最多约 6 GB/个，A4 全模型 REF2 约 10 GB/个；运行器按 `--mem-gb` 自动限制同时跑的大任务数。用户打游戏时可改成 `--workers 4 --mem-gb 10`。）
| 阶段 | 命令 | 内容 |
|---|---|---|
| A | `--stage A1`、`A2`、`A3`、`A4` | REF2 误差子集（两个方向）、名义点/最坏角点、噪声 40 点 × 5 次 × 5 套网格、全模型 REF2 3 点。**A1、A4 最吃内存，开跑前提醒用户别开大游戏** |
| 闸门 | `python3 analysis/analyze.py --source full --root results --out gateA --jobs 8` | 看 H4（REF2 误差预算，外推修正后）和 H7（噪声）。只有阶段 A 数据时，能判定的是 H4a、H7b（和 H0a）；H4b、H7a 要候选池上的 B_eff，会显示"数据不足"，到阶段 B 之后才能判。退出码 2 = 有步骤出错，停下。**不达标就停下，交给用户**（备用方案：小圆角改 πr/48，只重跑 A1 小圆角层——要用户在深查对话里决定） |
| B | `--stage B1`，然后 `--stage B2` | 测试集 200 → 候选池 600（ORD-1、ORD-½、ORD-auto、ORD-¼、REF2）。先测试集 |
| C | `--stage C1`、`C2`、`C4`；`taskset -c 0 python3 control_a.py results/controlA` | 测试集变体、两条扫描、对照 B、对照 A |
| 分析 | `python3 analysis/analyze.py --source full --root results --out final_report --jobs 16 --control-a results/controlA/control_A.csv` | 预定表格（先跑完对照 A） |

可以随时 Ctrl-C，再运行同一条命令就续跑。每批结束：`python3 status.py --root results`，再复制到 Windows：
`rsync -a ~/bracket/results/ /mnt/c/Users/ning/bracket_runs/opensource/full/results/`
论文里报告的"每点耗时"要在电脑空闲时另测 20 个点（全量跑完后做），全量过程中的耗时只作参考。

## 四、每次新会话
1. `python3 run_full.py --stage P --root results_session_$(date +%m%d) --config reference/config_at_reference.json --limit 5`
2. `python3 check_platform.py --root results_session_$(date +%m%d) --ref results_platform --same-machine`（和本机第一次平台核对的结果比，用同机分档判据：节点数、单元数、`ho_moved_nodes` 相同；未修正的 < 1e-6；被修正的圆角/变形 < 1e-4、孔边 < 5e-4）。**一定要加 `--same-machine`**：不加时它要求任务集合和 30 个任务完全相同，只跑 5 个点必然不通过。不通过就停下，交给用户

## 五、已经定下的运行细节（见「实验设计」v2.4 和「开跑前检查结果」；有限元部分自 v2.2 起未变）
- REF2：半模型、圆角 min(πr/32, 0.25)、不加加密带；ORD-¼ 进全量
- 高阶网格：所有网格统一做 Gmsh 的"质量优化"（`ho = "opt"`），只修坏单元；每行记录 `minjac_before_ho` 和 `ho_moved_nodes`（被移动的节点数，> 0 即"被修正"）
- CalculiX 单线程（逐位可重复）；并行靠同时跑多个任务
- 每个求解进程在固定路径 `/tmp/bracket_scratch/<16位>` 里、用固定环境变量、关掉地址随机化（`setarch -R`）运行——Gmsh 的修正按内存地址排序，不这样做同一台机器上两次结果会差 1e-5
- **每个求解进程用 `taskset` 绑到一个核**（v25）：被修正的网格在多核上会因线程调度差 1e-5 到 1e-4；只限制 OpenBLAS/MKL/TBB 线程数不够
- **开跑前预热导入、固定 `PYTHONHASHSEED=0`**（v25）：保证每个求解进程启动时 `.pyc` 缓存状态相同、哈希种子相同。安装目录的路径长度也会影响被修正网格的结果，所以**不要移动或改名 `~/bracket`**；换了目录要重新做平台核对

## 六、出问题
- `REFUSING TO RUN ... different config hash`：配置或代码变了。**不要删旧结果**；停下问用户
- 某个任务 `CCX_FAIL` / `CRASH`：先 `status.py` 看是哪些；`--retry-failed` 重试一次；仍失败就记录，不剔除别的点
- WSL 被杀或内存不够：减少 `--workers` 或 `--mem-gb`
- 分析脚本退出码 2：有分析步骤出错（报告照常写出，出错的那条写"出错（未判定）"），完整报错在输出目录的 `errors.log`。停下，把 `errors.log` 发给用户，由他带回 claude.ai 的开源仿真对话修（纯 bug 修复不用经深查对话）
