# 轴分析包 shaft_analysis_v1（实验设计 v2.5：7.4 迁移检验 + 7e）——已冻结

> 2026-12-02 云端准备并**冻结**（`FROZEN_SHAFT_SHA256.txt`，冻结时间写在第一行；那时轴的全量数据还不存在）。
> 有限元全量（`package_shaft_v1`）跑完后在笔记本上运行。冻结后只允许修"崩溃、报错"这类 bug（支架 v2.4 补充三的规矩），改设置、判据都要带回深查对话。

## 文件
| 文件 | 作用 |
|---|---|
| `shaft_data.py` | 读数据：把轴的结果整理成支架冻结分析代码能读的长表；轴的参考网格在表里叫 REF2；转角放在 deform 列；按 y = 0 镜像规则从保存的张量重算圆角最大值，和有限元脚本写的值互相核对 |
| `analyze_shaft.py` | 预定分析：确认性 1、2，探索性 3（7.4）；7e 的 H1、H2、8 个比较的 Holm、Bonferroni 98.75% 区间、H4（误差预算 + 半/全差） |
| `plan_shaft.json` | 在内存里叠加到支架冻结 `plan.json` 上的设置（只限定输出、网格、分档，判据一个不改）和迁移检验的参数 |
| `FROZEN_SHAFT_SHA256.txt` | 上面三个文件的 sha256 |
| `run_analysis.sh` | 一键：核对 → 迁移检验（先出 `report_transfer.md`）→ 完整分析（`report.md`） |

## 冻结代码怎么用
- 支架冻结的 `~/bracket/analysis/`（`analyze.py`、`data.py`、`models.py`、`stats.py`、`plan.json`）**一个字节不改**。导入前按 `~/bracket/FROZEN_SHA256.txt` 核对 sha256，不一致就退出（退出码 3）
- 只在内存里做两件事：告诉读数据模块轴的三个参数叫 D、r、k 和它们的范围（r 必须是第 2 列，冻结的 H6 代码从这一列取 r 算 h_f/r）；按 7.4、7.3 节把输出、网格限定到轴有的那些
- 确认性 2 直接调用冻结的 `run_h1`（训练代理模型）和 `run_h6`（抽查）

## 怎么跑（笔记本，有限元全部跑完后）
```
mkdir -p ~/shaft/analysis && tar xzf /mnt/c/Users/ning/bracket_runs/opensource/shaft/package/package_shaft_analysis_v1.tgz -C ~/shaft/analysis
cd ~/shaft/analysis && sha256sum -c MANIFEST.sha256
nohup bash run_analysis.sh 12 > run_analysis.out 2>&1 &
```
- 迁移检验约 20–40 分钟，结果 `~/shaft/analysis_out/report_transfer.md`；完整分析再约 1 小时，结果 `report.md`
- 每一步结束复制到 `C:\Users\ning\bracket_runs\opensource\shaft\full\analysis_out\`
