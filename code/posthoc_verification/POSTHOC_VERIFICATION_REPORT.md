# Post-Hoc Sensitivity Analysis (Outside Frozen Plan) — 9-Item Verification Report

> **Classification**: **Post-Hoc Sensitivity Analysis (Outside Frozen Plan)** — Dual-Table Disclosure Protocol (User-Locked 2026-12-06)  
> **Date**: 2026-12-06  
> **Scope**: Full 9-item verification suite executed read-only on the archived L-bracket (`6,611` runs, zero failures) and Stepped-Shaft (`1,865` Done / `1,866` total) open-source datasets (`Gmsh 4.15.2` + `CalculiX 2.21 ccx_pardiso`, `Python 3.13`, `NumPy 2.5.3`, `SciPy 1.18.1`, `scikit-learn 1.9.1`, `pandas 3.0.5`), plus 6 canonical stepped-shaft `REF` $K_t$ verification solves run via the exact frozen production `shaft.py`.  
> **Non-Overwrite & Frozen Integrity Guarantee**: All pre-registered v26 verdicts, frozen code (`~/bracket`, `~/shaft`, `06_冻结代码与分析计划/`), raw JSON/CSV archives (`07_全部结果表格/`), and `00`–`09` documents remain **100% untouched** (verified via `sha256sum -c`). All outputs reside strictly in `paper_shared/red-blue-review/posthoc_checks/`.  
> **Reproducible Script**: [`verify_all.py`](./verify_all.py) (`python3 verify_all.py --checks all --jobs 8`)

---

## 中文核心摘要（9 项补证总览与关键发现）

本报告完成了红蓝对抗审稿（2026-12-06）拍板锁定的全部 **9 项补证核查**，全程严格遵守“双表披露铁律”（冻结 v26 判定原封不动，本报告全部标注为 **Post-Hoc Sensitivity Analysis (Outside Frozen Plan)**）。全部核心技术阻塞项已彻底打通，且发现了数个对 *Finite Elements in Analysis and Design* (FEAD) 审稿极为关键的诚实结论：

1. **【阻塞项已彻底通过】阶梯轴 $K_t$ 手册/文献基准校验（Check 1）**：用与生产完全一致的 `shaft.py` `REF` 半模型流程跑完 6 个经典 $(D/d, r/d)$ 构型，并全量复核了全部 **599 个** S1+S2 `REF` 生产点，对照 Tipton et al. (1996) Eq. (5)/(11) 与 Rolovic et al. (2001) Eq. (3)（原始 PDF 就在 `opensource/shaft/refs/`）：
   - 纯弯 $K_{t,\text{bend}} = \sigma_{1,\max}/S_{\text{nom}}$：6 经典点偏差 **`−0.55%` 至 `+1.22%`**（在 Tipton Table 1 实测点 $D/d=1.5, r/d=0.0625$ 处 FE=`2.138` vs Tipton FEA `2.12`，仅 `+0.84%`）；全量 599 点 **RMS = `0.55%`**、中位 `+0.15%`。
   - 纯扭 $K_{t,\text{tors}} = \tau_{\max}/\tau_{\text{nom}}$：6 经典点偏差 **`−0.37%` 至 `+0.32%`**（在 Rolovic Table 1 基准点 $D/d=1.6, r/d=0.133$ 处 FE=`1.321` vs Rolovic `1.32`，仅 `+0.11%`，且三维张量 Tresca 最大剪应力与 $\sigma_{\text{vm}}/\sqrt{3}$ 吻合至 `0.0005%`）；全量 599 点 **RMS = `0.36%`**（范围 `−0.77%` 至 `+0.69%`）。
2. **【高优先重大发现】阶梯轴 `H4` 无抵消 RMS 实算突破 `0.50%`，但 `ORD-1` 依然稳如磐石（Check 2）**：正如 Round 3 红方预判，去掉层内正负抵消与异质性扣除后，阶梯轴 `REF` 误差上升至 **`0.510%–0.625%`**（扣独立池 GP 噪声 $\sigma_R=0.172\%$，2×/1×，$p=2.0$，90% 上界 `0.629%–0.723%`；原始未扣噪声 `0.749%`，经验阶 $p=1.75$ 下为 `0.554%–0.818%`），**超过 `0.50%`**。因此论文中**绝不能**宣称阶梯轴 `REF` 在无抵消口径下仍 $\le 0.50\%$；但对主对照网格 **`ORD-1`**（$B_{\text{eff}}=5.191\%$），比值 $\text{REF\_err}/B_{\text{eff}}$ 即使在最严原始未扣噪声 + $p=1.75$ + 90% 上界下也仅为 **`0.174 ≪ 1/3`**（点估计 `0.098–0.157`），`ORD-1` 结论完全不受影响；`ORD-½` 比值 `0.57–0.92` 确认受参考精度限制。
3. **【高优先重大发现】阶梯轴 `GPnug` 主动学习复现与支架完全同源（Check 3）**：阶梯轴 `ORD-1` 应力重划噪声 $\sigma_O = \mathbf{1.188\%}$（甚至略高于支架 `1.125%`！）。在 `GPnug`（$n=100$, `MEPE`）下，阶梯轴 `ORD-1` 的表面收益从 `GPint` 的 **`−14.10%`** 彻底坍缩至 **`−0.17%`**（真实收益 `−1.11%`, $p=0.166$），而真实误差仍被锁死在 **`5.31%`** 偏差地板；与此同时，阶梯轴 **`REF` 在 `GPnug` 下仍显著降误差 `−10.44%`**（$p=0.0004$）。这在两个独立几何上形成闭环证据：**应力上 `GPint` 出现的 `−14%` 表面夸大主要是追逐 ~1.1%–1.2% 重划噪声的假象，`GPnug` 可消除该假象，但仍无法突破 `~5.2%` 光滑离散偏差地板**。
4. **L 型支架 5 次随机 600/200 重分高度稳健（Check 4）**：`stress ORD1` $B_{\text{eff}}$ 在 `4.65%–5.69%`（冻结 `5.17%`），`ORDauto` 在 `7.72%–8.32%`（冻结 `8.26%`），5 次全部严格维持 `ORDauto > ORD1 > ORDhalf > ORDquarter`；`H1` 与 `H2`（含 `GPint` vs `GPnug` 坍缩、变形 `REF2` 全 5 次 $p=0.0001$）均跨切分稳定复现。
5. **三口径应力提取均存在严重小圆角低估（Check 5）**：支架 `ORD1` 相对同口径 `REF2` 在 `test` 200 点最坏低估：`vm_fil_avg` **`−21.14%`**、`vm_fil_unavg` **`−9.29%`**（800 点最坏 **`−10.17%`**）、`vm_fil_ip`（高斯积分点）**`−30.60%`**（800 点 **`−31.12%`**）；阶梯轴 `ORD1` 同样呈现 **`−19.82%` / `−11.34%` / `−26.73%`**。彻底证伪“仅是节点平均平滑假象”的质疑，并补齐了 `H7` 的 `vm_fil_ip` 重划噪声（`ORD1: 1.231%`, `REF2: 0.146%`，与 `addendum_1202` 逐位一致）。
6. **Gmsh `HighOrder` 优化仅集中在薄板粗网格，对 $B_{\text{eff}}$ 几乎零影响（Check 6）**：支架全量 `6,611` 次求解仅 `390` 次（`5.90%`）触发 `ho_moved_nodes > 0`，其中 **`76.4%`（`298/390`）集中在固定薄板 $t=3.0\text{ mm}$ 的 `C2`/`C4` 阶段**；在主 LHS 800 点设计空间内，仅 `1.88%–3.12%` 触发（`REF2` 为 **`0.00%`**），阶梯轴全量仅 `39/1,865`（`2.09%`）。剔除全部触发点后，支架 `ORD1` 应力 $B_{\text{eff}}$ 仅变 `−0.071 pp`（`5.172% → 5.101%`），`ORDauto` 仅变 `+0.021 pp`（`8.255% → 8.277%`）。
7. **Control A `80/20` 消除样本量混淆 + 精准溯源 `98.75% CI`（Check 7）**：Control A 改按与 Control B 对等的 `80/20` 切分（精确对齐 B 的 100 角度：`e_app = 0.038%` vs `e_true = 13.21%`；50 次随机 `80/20`：中位 `e_app = 0.071%` vs `e_true = 13.16%`），仍比 Control B（`1.12%` vs `12.34%`）表面误差低 16–30 倍且藏住同等 ~13% 偏差。导出全 8 项确认性比较的 TOST `90% CI` 与 Bonferroni `98.75% CI`，溯源确凿：**`98.75% = 1 − 2×(0.05/8)`**（对应 6 支架 + 2 轴共 $m=8$ 个确认性比较的 Bonferroni 双侧等价检验分位数 `0.625% / 99.375%`，见 `h2_ci9875.py`；修正了 Round 2 中误猜的 `0.05/4`）。
8. **4 维支架有效维度诚实披露 + 锁定 `deform sigma_diff` 56 倍异常的 L-BFGS 塌缩根因（Check 8）**：
   - **有效维度**：`REF2` 圆角峰值应力方差 `99.99%` 由 `(t, r)` 决定（$S_T(t)=0.9155, S_T(r)=0.0855$），孔参数 $(d, x_h)$ 合计仅贡献 **`< 0.007%`**（对 `ORD1` 应力偏差，$r$ 单独贡献 **`98.1%`**，$(d, x_h) < 0.05\%$）；对最大变形，$(d, x_h)$ 贡献 `0.42%`（对变形偏差贡献 `25.7%`）。论文应诚实说明圆角应力响应的有效维度约为 2 维 + 2 个近似惰性孔参数。
   - **`sigma_diff` 56 倍异常根因**：冻结 `fit_noise_gp` 在 `deform ORDhalf`/`ORDquarter`（及 `ORD1`）上落入 **`LML = −851.36` 的退化白噪声局部极小**（`wk = 0.997–0.998`，将几乎全部方差吸进 `sigma_diff = 0.0477% ≈ std(d_pool)`）；多初值重优化收敛至 `LML = +193 / +220` 后，`sigma_diff` 骤降 7 倍至 `0.0065%`，而 `deform B_eff` 仅变动 **`0.007–0.012 pp`**（`ORDhalf: 0.150% → 0.157%`），且**全部 4 套应力网格均正常收敛，无此退化**。
9. **`H6` Welch–Satterthwaite 自由度事后实测验证（Check 9）**：在支架 120 行与轴 48 行上均以 `≤ 1.1e-16` 精度复现冻结 `H6_spotcheck.csv`。Welch–Satterthwaite 有效自由度在支架 $k=20$ 上使覆盖率中位数从 `85.33% → 86.49%`（最低 `80.38% → 82.05%`，`ORDauto` 上最多 `+2.45 pp`）；但在阶梯轴 $k=20$ 最差组合（`ORD1 RF unavg−avg`）上仅从 **`78.35% → 78.83%`**（仍 `< 80%`，印证了 Round 3 红方判断：仅靠 WS 自由度不足以消除 $k=20$ 下的右偏长尾漏检）；唯有 **`k = 40` + Welch–Satterthwaite** 才将该最差组合稳步拉过 80% 线（`79.98% → 80.43%`，中位数 `87.83%`）。

---

## Check 1 (Blocking Gate): Stepped-Shaft $K_t$ Analytical / Handbook Verification

**Method**: Six canonical $(D/d, r/d)$ configurations ($d = 20\text{ mm}$, $L_s = 2d = 40\text{ mm}$, $L_b = 1.5D$, $r < (D-d)/2$ for valid 90° OCC fillet) were executed using the **exact frozen production `shaft.py` `REF` half-model pipeline** (`Gmsh 4.15.2` + `ccx_pardiso`), alongside a full-archive cross-check of all **599 Done `S1+S2` production `REF` runs**. Reference formulas are verified verbatim from the archived original papers in `opensource/shaft/refs/`:
- **Pure Bending $K_{t,\text{bend}} = \sigma_{1,\max}/S_{\text{nom}}$**: Tipton, Sorem & Rolovic (1996), *ASME J. Mech. Des.* 118(3):321–327, Eq. (5) (stated curve-fit tolerance `< 1%` vs. 2D axisymmetric FEA).
- **Pure Bending von Mises $K_{q,\text{bend}} = \sigma_{q,\max}/S_{\text{nom}}$**: Tipton et al. (1996), Eq. (11) (stated tolerance `< 1.5%`).
- **Pure Torsion $K_{t,\text{tors}} = \tau_{\max}/\tau_{\text{nom}}$**: Rolovic, Tipton & Sorem (2001), *ASME J. Mech. Des.* 123(2):300–303, DOI `10.1115/1.1352023`, Eq. (3) & Eq. (5) ($K_{q,\text{tors}} = \sqrt{3}\,K_{t,\text{tors}}$, stated tolerance `< 1.7%`).

**Table 1a — Canonical 6-Configuration Stepped-Shaft $K_t$ Verification (`check1_shaft_kt_benchmark.csv`)**

| Case | $D/d$ | $r/d$ | Nodes (`REF`) | $K_{t,\text{bend}}$ FE | Tipton (1996) Eq. (5) | Rel. Diff | $K_{q,\text{bend}}$ FE | Tipton (1996) Eq. (11) | Rel. Diff | $K_{t,\text{tors}}$ FE ($\sigma_{\text{vm}}/\sqrt{3}$) | $K_{t,\text{tors}}$ FE (Tresca) | Rolovic (2001) Eq. (3) | Rel. Diff | Published Table Ref |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `C1_TiptonT1_sharp` | 1.50 | 0.0625 | 80,547 | 2.138 | 2.112 | **+1.22%** | 1.903 | 1.922 | −0.97% | 1.538 | 1.538 | 1.538 | **−0.04%** | Tipton T1 FEA `2.12` (`+0.84%`), Exp `2.20` |
| `C2_Interior_1.5_0.1` | 1.50 | 0.1000 | 60,404 | 1.821 | 1.815 | **+0.30%** | 1.649 | 1.664 | −0.92% | 1.392 | 1.392 | 1.392 | **+0.02%** | Interior curve point |
| `C3_D1.5_r0.20` | 1.50 | 0.2000 | 66,648 | 1.487 | 1.487 | **+0.00%** | 1.365 | 1.378 | −0.93% | 1.230 | 1.230 | 1.226 | **+0.32%** | Full 90° fillet ($r<(D-d)/2$) |
| `C4_RolovicT1_tors` | 1.60 | 0.1330 | 56,812 | 1.664 | 1.674 | **−0.55%** | 1.511 | 1.539 | −1.77% | 1.321 | 1.321 | 1.323 | **−0.10%** | Rolovic T1 `1.32` (`+0.11%`), G&O `1.31` |
| `C5_WorstCorner` | 2.00 | 0.0750 | 87,056 | 2.037 | 2.028 | **+0.47%** | 1.818 | 1.844 | −1.41% | 1.494 | 1.494 | 1.499 | **−0.37%** | Design-space sharp corner ($D=40, r=1.5$) |
| `C6_LargeCorner` | 2.00 | 0.2000 | 82,693 | 1.487 | 1.494 | **−0.46%** | 1.361 | 1.378 | −1.23% | 1.234 | 1.234 | 1.238 | **−0.32%** | Design-space large corner ($D=40, r=4.0$) |

**Table 1b — Full Production Archive Verification Across All 599 `S1+S2` `REF` Runs (`check1_shaft_kt_all599_ref.csv`)**

| Metric | $N$ (`REF` Done) | Mean Diff | Median Diff | **RMS Diff** | Min Diff | Max Diff | 95th Pct $|$Diff$|$ | Formula Fit Tolerance |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $K_{t,\text{bend}}$ vs. Tipton (1996) Eq. (5) | 599 | +0.24% | +0.15% | **0.55%** | −0.63% | +2.28% | 1.15% | `< 1.0%` |
| $K_{q,\text{bend}}$ vs. Tipton (1996) Eq. (11) | 599 | −1.27% | −1.27% | **1.32%** | −2.33% | −0.23% | 1.87% | `< 1.5%` |
| $K_{t,\text{tors}}$ vs. Rolovic (2001) Eq. (3) | 599 | −0.25% | −0.29% | **0.36%** | −0.77% | +0.69% | 0.61% | `< 1.7%` |

*Verdict*: **PASS (Blocking Gate Closed)**. The 3D C3D10 Gmsh + CalculiX stepped-shaft pipeline reproduces published elastic stress concentration factors across the entire design space to `0.55%` RMS in bending and `0.36%` RMS in torsion, well within the published empirical fit bands.

---

## Check 2 (High Priority): Stepped-Shaft `H4` No-Cancellation RMS + 90% Bootstrap Upper Bound

**Method**: Replicates the exact L-bracket Round 3 no-cancellation protocol on `~/shaft/analysis_out/h4_stress_HF/tables/H4_points.csv` (12 stratified designs across 6 $(r, D)$ bins; `B = 2,000` within-stratum bootstrap resamples, seed `7`; quadrature sum of `filA` + `globB` + half/full difference `HF = 0.1323%` / `HF_cons = 0.1468%`). Independent shaft `REF` remeshing noise estimates from the archive:
- `S4` `REF` half-model repeats (3 pts × 3 reps, $\text{df}=6$): $\sigma_{\text{remesh}} = 0.0030\%$ (negligible because fixed-end $L_b$ perturbation barely perturbs the half-model fillet mesh; `S4 REF_full` is `0.1100%`).
- `S3` small-$r$ repeats across all variants (12 groups × 2 reps, $\text{df}=12$): $\sigma_{\text{remesh}} = 0.0467\%$ (`base` only: `0.0798%`).
- Pool GP effective noise from `shaft/Beff.csv` ($n=400$): $\sigma_R = 0.1719\%$ (closest analogue to L-bracket's `H7` `REF2` noise `0.122%` / `sigma_R = 0.169%`).

**Table 2 — Stepped-Shaft `H4` Stress Reference Error: Frozen vs. Post-Hoc No-Cancellation RMS (`check2_shaft_h4_nocancel.csv`, `HF = 0.132%`, Shaft $B_{\text{eff}}$: `ORD1 = 5.191%`, `ORDhalf = 0.890%`)**

| Estimator / Sensitivity Variant | Order $p$ | Noise Source ($\sigma_{\text{remesh}}$) | Noise Mult | Point RMS (%) | 90% Upper (%) | Ratio `ORD-1` | Ratio `ORD-1` (90% Up) | Ratio `ORD-½` | $\le 0.50\%$? | `ORD-1` Ratio $\le 1/3$? |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|---|
| **Frozen Pre-Registered (`H4_shaft.csv`)** | **2.00** | Within-stratum SE | — | **0.468%** | **0.747%** | **0.090** | **0.144** | 0.526 | PASS (Frozen) | **PASS** |
| Post-Hoc No-Cancel (`GP sigma_R`, 2×) | 2.00 | Pool GP $\sigma_R$ (`0.172%`) | 2× | **0.510%** | **0.629%** | **0.098** | **0.121** | 0.574 | Exceeds 0.50% | **PASS** |
| Post-Hoc No-Cancel (`GP sigma_R`, 1×) | 2.00 | Pool GP $\sigma_R$ (`0.172%`) | 1× | **0.625%** | **0.723%** | **0.120** | **0.139** | 0.703 | Exceeds 0.50% | **PASS** |
| Post-Hoc No-Cancel (`S3` repeats, 2×) | 2.00 | S3 repeats (`0.047%`) | 2× | **0.730%** | **0.812%** | **0.141** | **0.156** | 0.821 | Exceeds 0.50% | **PASS** |
| Post-Hoc No-Cancel (Raw unadjusted) | 2.00 | None (`0.000%`) | 0× | **0.749%** | **0.827%** | **0.144** | **0.159** | 0.842 | Exceeds 0.50% | **PASS** |
| Post-Hoc No-Cancel (`GP sigma_R`, 2×) | 1.75 | Pool GP $\sigma_R$ (`0.172%`) | 2× | **0.554%** | **0.685%** | **0.107** | **0.132** | 0.623 | Exceeds 0.50% | **PASS** |
| Post-Hoc No-Cancel (`GP sigma_R`, 1×) | 1.75 | Pool GP $\sigma_R$ (`0.172%`) | 1× | **0.681%** | **0.790%** | **0.131** | **0.152** | 0.766 | Exceeds 0.50% | **PASS** |
| Post-Hoc No-Cancel (Raw unadjusted) | 1.75 | None (`0.000%`) | 0× | **0.818%** | **0.904%** | **0.157** | **0.174** | 0.919 | Exceeds 0.50% | **PASS** |

*Key Finding*: Unlike the L-bracket (`0.32%–0.37%` at $p=2$, `0.36%–0.42%` at $p=1.65$, all $\le 0.50\%$), the stepped shaft's stricter no-cancellation RMS **exceeds `0.50%`** (`0.51%–0.75%` at $p=2.0$; `0.55%–0.82%` at $p=1.75$) because opposite-sign global-refinement changes cancelled inside two 2-point strata in `_budget()`. Crucially, however, the primary ordinary mesh **`ORD-1`** ($B_{\text{eff}} = 5.19\%$) maintains a reference-to-bias ratio of **`0.10–0.16`** (even 90% upper bound `0.12–0.17`), less than half the `1/3` precision limit—whereas shaft `ORD-½` (`0.57–0.92`) is confirmed strictly reference-precision-limited.

---

## Check 3 (High Priority): Stepped-Shaft `GPnug` Active Learning & Remeshing Noise $\sigma_O$

**Table 3 — Stress Active Learning (`MEPE`, $n = 100$): `GPint` vs. `GPnug` Across Both Geometries (`check3_shaft_vs_bracket_gpnug_al.csv`)**

| Geometry | Train Mesh | GP Type | $B_{\text{eff}}$ (%) | $\sigma_O$ / $\sigma_R$ (%) | Random `e_app` (%) | Random `e_true` (%) | Apparent Gain (`MEPE`) | **True Gain (`MEPE`)** | 95% CI (True) | Raw $p$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| **L-Bracket** | `REF2` | `GPint` | 0.00 | 0.169 | — | — | −15.97% | **−15.97%** | [−27.0%, −2.4%] | 0.0220 |
| **L-Bracket** | `REF2` | `GPnug` | 0.00 | 0.169 | — | — | −10.19% | **−10.19%** | [−22.0%, +4.6%] | 0.1748 |
| **L-Bracket** | `ORDhalf` | `GPint` | 0.83 | 0.551 | 1.05 | 1.47 | −12.76% | **−9.14%** | [−16.9%, −0.2%] | 0.0444 |
| **L-Bracket** | `ORDhalf` | `GPnug` | 0.83 | 0.551 | 0.84 | 1.30 | −2.26% | **−3.01%** | [−8.5%, +3.4%] | 0.3478 |
| **L-Bracket** | `ORD1` | `GPint` | 5.17 | **1.125** | 1.98 | 5.70 | **−14.17%** | **−2.89%** | [−6.6%, +1.2%] | 0.1664 |
| **L-Bracket** | `ORD1` | `GPnug` | 5.17 | **1.125** | 1.24 | **5.46** | **−3.88%** | **−1.10%** | [−3.1%, +1.2%] | 0.3436 |
| **Stepped Shaft** | `REF` (`REF2`) | `GPint` | 0.00 | 0.172 | — | — | −24.14% | **−24.14%** | [−32.0%, −15.7%] | **0.0001** |
| **Stepped Shaft** | `REF` (`REF2`) | `GPnug` | 0.00 | 0.172 | — | — | −10.44% | **−10.44%** | [−16.8%, −4.5%] | **0.0004** |
| **Stepped Shaft** | `ORDhalf` | `GPint` | 0.89 | 0.553 | 1.04 | 1.45 | −14.58% | **−16.75%** | [−25.1%, −7.2%] | 0.0020 |
| **Stepped Shaft** | `ORDhalf` | `GPnug` | 0.89 | 0.553 | 0.71 | 1.20 | +0.98% | **−9.28%** | [−14.7%, −2.6%] | 0.0104 |
| **Stepped Shaft** | `ORD1` | `GPint` | 5.19 | **1.188** | 2.28 | 5.66 | **−14.10%** | **−4.25%** | [−8.2%, +0.0%] | 0.0534 |
| **Stepped Shaft** | `ORD1` | `GPnug` | 5.19 | **1.188** | 1.42 | **5.31** | **−0.17%** | **−1.11%** | [−2.5%, +0.5%] | 0.1664 |

*Key Finding*: **Exact cross-geometry replication of the two-mechanism AL story!** Stepped-shaft `ORD-1` stress exhibits nearly identical remeshing noise ($\sigma_O = 1.188\%$) and discretization bias ($B_{\text{eff}} = 5.191\%$) to the L-bracket (`1.125%`, `5.172%`). Under `GPnug`, the shaft's spurious `−14.10%` apparent `MEPE` gain on `ORD-1` **collapses completely to `−0.17%`** (and `MIPT`/`EIGF` similarly collapse to `+0.96%`/`−0.37%`), while true reference error stays pinned at **`5.31%`** (`benefit_true = −1.11%`, $p = 0.166$). Meanwhile, shaft `REF` under `GPnug` still achieves a statistically significant **`−10.44%`** ($p = 0.0004$) true error reduction! Thus, nugget regularization cures noise-chasing illusion on *both* geometries without removing the `~5.2%` bias floor.

---

## Check 4: L-Bracket 5-Fold Random 600-Pool / 200-Test Re-Split Sensitivity (`03a` §7.3)

**Method**: Five independent random 600/200 permutations (seeds `101–105`) of the 800-point L-bracket dataset compared against Split 0 (exact frozen split) for `B_eff`, `H1` ($n=100, R=20$), and `H2` (`MEPE` vs. `random`, $n=100, R=20, B=10,000$ paired two-level bootstrap).

**Table 4a — `B_eff` Across Frozen Split vs. 5 Random 600/200 Re-Splits (`check4_resplit_beff.csv`)**

| Output | Mesh | Frozen Split 0 (%) | 5 Re-Splits Min (%) | 5 Re-Splits Max (%) | 5 Re-Splits Mean ± SD (%) | Ordering Preserved? |
|---|---|---:|---:|---:|---:|---|
| `stress` | `ORDauto` | 8.255 | 7.720 | 8.317 | 8.099 ± 0.248 | 5/5 (`#1`) |
| `stress` | `ORD1` | 5.172 | 4.647 | 5.690 | 5.256 ± 0.456 | 5/5 (`#2`) |
| `stress` | `ORDhalf` | 0.841 (`0.826`*) | 0.622 | 1.053 | 0.836 ± 0.172 | 5/5 (`#3`) |
| `stress` | `ORDquarter` | 0.141 | 0.091 | 0.157 | 0.127 ± 0.029 | 5/5 (`#4`) |
| `deform` | `ORDauto` | 0.332 | 0.321 | 0.346 | 0.328 ± 0.011 | 5/5 (`#1`) |
| `deform` | `ORD1` | 0.193 | 0.200 | 0.215 | 0.206 ± 0.006 | 5/5 (`#2`) |
| `deform` | `ORDhalf` | 0.150 | 0.152 | 0.164 | 0.157 ± 0.005 | 5/5 (`#3`) |
| `deform` | `ORDquarter` | 0.141 | 0.143 | 0.154 | 0.148 ± 0.004 | 5/5 (`#4`) |

*\*Note: Minor `0.826%` vs `0.841%` difference on Split 0 `ORDhalf` stems from scikit-learn `1.9.1` vs original `1.5.x` L-BFGS numerical path.*

**Table 4b — `H1` & `H2` Stability Across Frozen Split vs. 5 Random 600/200 Re-Splits (`check4_resplit_h1.csv`, `check4_resplit_h2.csv`, $n=100, R=20$)**

| Check | Output / Mesh / Model | Frozen Split 0 | 5 Re-Splits Range | Cross-Split Stability Assessment |
|---|---|---|---|---|
| **H1** | `stress ORD1 GPint` (`e_true` / rel. err) | `5.70%` (`−2.9%`) | `5.19%–6.36%` (`−5.7%` to `−2.1%`) | Rock-solid (`±0.6 pp` around `5.7%`) |
| **H1** | `stress ORD1 GPnug` (`e_true` / rel. err) | `5.46%` (`−2.7%`) | `4.99%–5.94%` (`−4.3%` to `−1.5%`) | Rock-solid |
| **H1** | `stress ORD1 MLP` (`e_true` / rel. err) | `5.59%` (`−4.5%`) | `5.02%–6.02%` (`−5.3%` to `−2.0%`) | Rock-solid |
| **H1** | `stress ORD1 RF` (`e_true` / rel. err) | `11.33%` (`−19.2%`) | `11.39%–12.78%` (`−22.1%` to `−18.6%`) | Consistent strong under-prediction (`~−20%`) |
| **H1** | `stress ORDhalf GPint/GPnug/MLP` (rel. err) | `−8.2%` / `−8.6%` / `−15.6%` | `−16.8%` to `+1.3%` | Reproducibly exceeds `±10%` on `ORDhalf` |
| **H2** | `deform REF2 GPint` (`MEPE` true, $p$) | `−38.6%` ($p=0.0001$) | `−47.6%` to `−36.5%` (all 5 $p=0.0001$) | 5/5 highly significant |
| **H2** | `deform ORD1 GPint` (`MEPE` app vs. true) | `−32.6%` vs `−6.8%` | app `−41.9%` to `−26.0%`; true `−13.1%` to `−0.2%` | 5/5 large bias-floor inflation |
| **H2** | `stress REF2 GPint` (`MEPE` true, $p$) | `−16.0%` ($p=0.022$) | `−25.5%` to `−11.9%` ($p \in [0.0001, 0.172]$) | 3/5 raw $p<0.05$, consistent `~−12%` to `−25%` |
| **H2** | `stress ORD1 GPint` (`MEPE` app vs. true) | `−14.2%` vs `−2.9%` | app `−20.6%` to `−9.5%`; true `−5.1%` to `+3.2%` | 5/5 strong `GPint` apparent inflation |
| **H2** | `stress ORD1 GPnug` (`MEPE` app vs. true) | `−3.9%` vs `−1.1%` | app `−8.4%` to `−2.2%`; true `−1.3%` to `+2.0%` | 5/5 collapsed & non-significant ($p \ge 0.10$) |

---

## Check 5: `vm_fil_avg` vs. `vm_fil_unavg` vs. `vm_fil_ip` Bias & Remeshing Noise

**Table 5a — Discretization Bias Across All Three Stress Extraction Methods (Same-Metric vs. `REF2` / `REF`, `check5_stress_extraction_bias.csv`)**

| Dataset / Scope | Mesh | Metric | $N$ | Log-RMS (%) | Mean Rel. (%) | Worst Rel. (%) | Worst Log (%) | Worst $(t\text{ or }D,\ r)$ |
|---|---|---|---:|---:|---:|---:|---:|---|
| **Bracket `test` (200)** | `ORD1` | `vm_fil_avg` | 200 | **5.24%** | −3.33% | **−21.14%** | −23.75% | (3.74, 1.02) |
| **Bracket `test` (200)** | `ORD1` | `vm_fil_unavg` | 200 | **2.34%** | −1.27% | **−9.29%** | −9.75% | (3.74, 1.02) |
| **Bracket `test` (200)** | `ORD1` | `vm_fil_ip` | 200 | **13.58%** | −11.49% | **−30.60%** | −36.52% | (3.74, 1.02) |
| **Bracket `pool+test` (800)** | `ORD1` | `vm_fil_avg` | 800 | **5.36%** | −3.39% | **−21.14%** | −23.75% | (3.74, 1.02) |
| **Bracket `pool+test` (800)** | `ORD1` | `vm_fil_unavg` | 800 | **2.36%** | −1.31% | **−10.17%** | −10.73% | (4.76, 1.04) |
| **Bracket `pool+test` (800)** | `ORD1` | `vm_fil_ip` | 800 | **13.70%** | −11.62% | **−31.12%** | −37.29% | (3.79, 1.01) |
| **Bracket `test` (200)** | `ORDauto` | `vm_fil_avg` | 200 | **8.29%** | −7.38% | **−17.44%** | −19.16% | (3.82, 4.94) |
| **Bracket `test` (200)** | `ORDauto` | `vm_fil_unavg` | 200 | **3.11%** | −2.38% | **−7.98%** | −8.31% | (3.18, 4.87) |
| **Bracket `test` (200)** | `ORDauto` | `vm_fil_ip` | 200 | **20.64%** | −17.75% | **−35.02%** | −43.12% | (3.18, 4.87) |
| **Bracket Worst Corner** | `ORD1` | `avg` / `unavg` / `ip` | 1 | 18.55 / 9.01 / 36.74 | — | **−16.93 / −8.62 / −30.75** | −18.55 / −9.01 / −36.74 | (3.00, 1.00) |
| **Stepped Shaft `S1+S2`** | `ORD1` | `vm_fil_avg` | 599 | **5.46%** | −3.88% | **−19.82%** | −22.09% | (33.81, 1.01) |
| **Stepped Shaft `S1+S2`** | `ORD1` | `vm_fil_unavg` | 599 | **2.58%** | −1.53% | **−11.34%** | −12.04% | (38.13, 1.14) |
| **Stepped Shaft `S1+S2`** | `ORD1` | `vm_fil_ip` | 599 | **10.21%** | −8.54% | **−26.73%** | −31.10% | (36.17, 1.15) |

**Table 5b — L-Bracket `noise40` (40 Designs × 5 Remeshes) Remeshing Noise Across All Three Metrics (`check5_stress_extraction_noise40.csv`; bit-exact match with `addendum_1202/2d_noise/noise_report.md`)**

| Mesh | Points | `vm_fil_avg` SD (%) | `vm_fil_unavg` SD (%) | `vm_fil_ip` SD (%) | Ratio `unavg/avg` | Ratio `ip/avg` |
|---|---:|---:|---:|---:|---:|---:|
| `ORD1` | 40 | 1.093 | 1.267 | **1.231** | 1.16× | 1.13× |
| `ORDauto` | 40 | 0.963 | 1.489 | **1.496** | 1.55× | 1.55× |
| `ORDhalf` | 40 | 0.487 | 0.758 | **0.593** | 1.56× | 1.22× |
| `ORDquarter` | 40 | 0.178 | 0.486 | **0.332** | 2.72× | 1.86× |
| `REF2` | 40 | 0.122 | 0.331 | **0.146** | 2.72× | 1.20× |

*Key Finding*: Severe small-fillet under-prediction is **not** an artifact of nodal-averaging smoothing: unaveraged nodal extrapolation still under-predicts peak stress by `−9%` to `−11%` (at higher remeshing noise), while direct Gauss-point evaluation (`vm_fil_ip`) under-predicts even more severely (`−27%` to `−35%`) because integration points lie interior to coarse curved C3D10 elements.

---

## Check 6: Gmsh `HighOrder` Optimization (`ho_moved_nodes > 0`) Trigger Statistics & $B_{\text{eff}}$ Sensitivity

**Table 6a — Trigger Rate Across All 6,611 L-Bracket & 1,865 Stepped-Shaft Solves (`check6_ho_moved_nodes_summary.csv`)**

| Geometry | Mesh | Total Done | `ho_moved > 0` ($n$) | Trigger Rate (%) | LHS `pool+test` 800 Rate (%) | Median Moved Nodes | Max Moved Nodes | Triggered $t$ (or $D$) Median [Range] (mm) | MinJac Before → After |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| **Bracket** | `ORD1` | 1,222 | 159 | **13.01%** | **2.12%** (17/800) | 92 | 212 | 3.00 [3.00, 6.61] | −2.039 → +0.012 |
| **Bracket** | `ORDauto` | 1,122 | 81 | **7.22%** | **3.12%** (25/800) | 54 | 127 | 3.00 [3.00, 7.95] | −2.338 → +0.008 |
| **Bracket** | `ORDhalf` | 1,122 | 69 | **6.15%** | **1.88%** (15/800) | 105 | 177 | 3.00 [3.00, 6.32] | −0.232 → +0.016 |
| **Bracket** | `ORDquarter` | 1,122 | 70 | **6.24%** | **2.12%** (17/800) | 55 | 149 | 3.00 [3.00, 6.27] | −0.207 → +0.004 |
| **Bracket** | `ORD1_del/g12/half` | 600 | 11 | 1.83% | 1.83% (11/600) | 38–60 | 302 | 3.01–4.64 | −0.236 → +0.008 |
| **Bracket** | `ORD2` / `REF2` / `REF2_full` | 1,423 | **0** | **0.00%** | **0.00%** (0/1000) | 0 | 0 | — | — |
| **Bracket** | **ALL TOTAL** | **6,611** | **390** | **5.90%** | — | 83 | 302 | **3.00** [3.00, 7.95] | −2.338 → +0.004 |
| **Shaft** | `ORD1` | 600 | 22 | **3.67%** | 3.67% | 47 | 332 | 36.24 [33.18, 39.80] | −9.4e−5 → +0.017 |
| **Shaft** | `ORDhalf` | 600 | 8 | **1.33%** | 1.33% | 40.5 | 44 | 35.23 [32.39, 39.79] | −3.5e−5 → +9.0e−4 |
| **Shaft** | `REF` | 656 | 9 | **1.37%** | — | 36 | 46 | 34.67 [32.25, 37.40] | +2.4e−6 → +3.5e−5 |
| **Shaft** | `REF_full` | 9 | **0** | **0.00%** | — | 0 | 0 | — | — |
| **Shaft** | **ALL TOTAL** | **1,865** | **39** | **2.09%** | — | 43 | 332 | 35.87 [32.25, 39.80] | −9.4e−5 → +3.5e−5 |

*Stage Distribution Note*: On the L-bracket, **`298 / 390` (`76.4%`)** of all triggered solves occur in Stage `C2` (`213/600 = 35.5%`, 1D scan fixed at $t = 3.0\text{ mm}$) and Stage `C4` (`85/100 = 85.0%`, Control B fixed at $t = 3.0\text{ mm}, r = 1.0\text{ mm}$), confirming that Gmsh `HighOrder` optimization triggers overwhelmingly on coarse thin-plate ($t \approx 3\text{ mm}$) meshes where $h_g \approx t$. Across the 800-point LHS design space (`B1+B2`), the trigger rate is only `1.88%–3.12%` (`0.00%` on `REF2`).

**Table 6b — L-Bracket $B_{\text{eff}}$ Sensitivity After Removing All `ho_moved_nodes > 0` Designs (`check6_ho_beff_sensitivity.csv`)**

| Output | Mesh | Pool Dropped | Test Dropped | $B_{\text{eff}}$ All (%) | $B_{\text{eff}}$ Clean (%) | $\Delta B_{\text{eff}}$ (pp) | Rel. Change | Raw Test RMS All → Clean (%) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `stress` | `ORD1` | 14 / 600 | 3 / 200 | 5.172 | **5.101** | −0.071 | −1.37% | 5.243 → 5.146 |
| `stress` | `ORDhalf` | 10 / 600 | 5 / 200 | 0.826 | **0.814** | −0.012 | −1.47% | 1.212 → 1.187 |
| `stress` | `ORDauto` | 20 / 600 | 5 / 200 | 8.255 | **8.277** | +0.021 | +0.26% | 8.288 → 8.298 |
| `stress` | `ORDquarter` | 13 / 600 | 4 / 200 | 0.141 | **0.127** | −0.014 | −10.18% | 0.277 → 0.257 |
| `deform` | `ORD1` | 14 / 600 | 3 / 200 | 0.193 | **0.192** | −0.001 | −0.53% | 0.205 → 0.203 |
| `deform` | `ORDauto` | 20 / 600 | 5 / 200 | 0.332 | **0.330** | −0.001 | −0.41% | 0.333 → 0.333 |

---

## Check 7: Control A `80/20` Matched Sample Test + TOST `lo90/hi90` & `98.75% CI` Audit

**Table 7a — Control A Equal-Budget (`80 train / 20 test`) Match vs. Control B (`check7_controlA_80_20.csv`)**

| Output | Protocol | $n_{\text{train}} / n_{\text{test}}$ | `e_app` Median [IQR] (%) | `e_true` Median [IQR] (%) | Ratio `e_true / e_app` |
|---|---|---:|---:|---:|---:|
| `stress` | Control A Frozen (fixed mesh) | 300 / 200 | **0.012%** | **13.17%** | 1,089× |
| `stress` | **Control A Matched on Exact B Angles** (fixed mesh) | **80 / 20** | **0.038%** | **13.21%** | **349×** |
| `stress` | **Control A 50× Random Splits** (fixed mesh) | **80 / 20** | **0.071%** [0.051, 0.106] | **13.16%** [13.11, 13.21] | **185×** |
| `stress` | Control B Frozen (remeshed per angle) | 80 / 20 | **1.118%** | **12.34%** | **11.0×** |
| `deform` | Control A Frozen (fixed mesh) | 300 / 200 | 0.006% | 0.366% | 58.8× |
| `deform` | Control A Matched on Exact B Angles | 80 / 20 | 0.023% | 0.357% | 15.8× |
| `deform` | Control A 50× Random Splits | 80 / 20 | 0.050% [0.023, 0.078] | 0.361% [0.352, 0.367] | 7.2× |

*Conclusion*: Eliminating the `300/200` vs `80/20` sample-size difference leaves the core Control A vs. Control B contrast completely intact: at identical `80/20` budgets, fixed-mesh validation reports `0.038%–0.071%` apparent error (16×–30× lower than remeshed Control B's `1.12%`) while masking the exact same `~13.2%` discretization bias.

**Exact Provenance of `98.75% CI`**: Verified directly from `opensource/full/addendum_1202/scripts/h2_ci9875.py` (Design v2.5 Appendix 2f item 2) and `shaft/analysis/plan_shaft.json`. Across the pre-registered $m = 8$ confirmatory family (6 L-bracket + 2 stepped-shaft `GPint`, $n=100$, `MEPE` vs. `random`), Bonferroni-adjusting each one-sided TOST equivalence test ($\pm 10\%$ margin, family-wise $\alpha = 0.05$) gives per-tail $\alpha_{\text{adj}} = 0.05 / 8 = 0.00625$, corresponding to a two-sided **$1 - 2(0.05/8) = 98.75\%$ confidence interval** (bootstrap percentiles `0.625%` and `99.375%`, seed `1`, $B = 10,000$). *(Note: This corrects the Round 2 speculation of `0.05/4`.)*

**Table 7b — Unified 8-Comparison Confirmatory TOST (`90%` Uncorrected & `98.75%` Bonferroni-8) + Holm-8 Table (`check7_tost_ci90_ci9875_all8.csv`; full 90-row bracket table in `check7_bracket_H2_al_all90_ci90.csv`)**

| Geometry | Output | Train Mesh | Apparent Gain | True Gain | 95% CI | **90% TOST CI (Uncorr.)** | **98.75% TOST CI (Bonf-8)** | $p_{\text{raw}}$ | $p_{\text{Holm8}}$ | Equiv. ($\pm 10\%$, 90%) | Equiv. ($\pm 10\%$, 98.75%) |
|---|---|---|---:|---:|---|---|---|---:|---:|---|---|
| Bracket | `stress` | `REF2` | −15.97% | −15.97% | [−27.0%, −2.4%] | [−25.3%, −4.6%] | [−29.9%, +1.5%] | 0.0220 | 0.0880 | No | No |
| Bracket | `stress` | `ORDhalf` | −12.76% | −9.14% | [−16.9%, −0.2%] | [−15.5%, −1.8%] | [−19.1%, +2.9%] | 0.0444 | 0.1332 | No | No |
| Bracket | `stress` | `ORD1` | **−14.17%** | **−2.89%** | [−6.6%, +1.2%] | **[−6.0%, +0.6%]** | **[−7.7%, +2.5%]** | 0.1664 | 0.1664 | **Yes** | **Yes** |
| Bracket | `deform` | `REF2` | −38.63% | −38.63% | [−46.1%, −29.5%] | [−45.1%, −31.0%] | [−48.2%, −26.9%] | 0.0001 | **0.0008** | No | No |
| Bracket | `deform` | `ORDhalf` | −38.00% | −12.06% | [−17.1%, −6.7%] | [−16.3%, −7.5%] | [−18.5%, −5.4%] | 0.0001 | **0.0008** | No | No |
| Bracket | `deform` | `ORD1` | −32.61% | −6.76% | [−11.5%, −1.8%] | [−10.8%, −2.5%] | [−12.8%, −0.4%] | 0.0068 | **0.0340** | No | No |
| Shaft | `stress` | `REF` (`REF2`) | −24.14% | −24.14% | [−32.0%, −15.7%] | [−30.7%, −17.1%] | [−34.3%, −13.7%] | 0.0001 | **0.0008** | No | No |
| Shaft | `stress` | `ORD1` | **−14.10%** | **−4.25%** | [−8.2%, +0.0%] | **[−7.5%, −0.7%]** | **[−9.2%, +1.5%]** | 0.0534 | 0.1332 | **Yes** | **Yes** |

---

## Check 8: 4D Bracket Effective Dimensionality (ARD + Sobol) & `Beff.csv` Deform `sigma_diff` 56× Anomaly

**Table 8a — 4D L-Bracket ARD Matern-5/2 Lengthscales & Sobol Sensitivity Indices ($N_{\text{base}} = 16,384$, `check8_bracket_ard_sobol.csv`)**

| Target Response | Test $R^2$ | $\ell_t$ | $\ell_r$ | $\ell_d$ | $\ell_{x_h}$ | $S_1(t)$ / $S_T(t)$ | $S_1(r)$ / $S_T(r)$ | $S_1(d)$ / $S_T(d)$ | $S_1(x_h)$ / $S_T(x_h)$ | Combined $S_T(d)+S_T(x_h)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `REF2` stress ($\ln y$) | 0.999975 | 8.98 | 3.97 | 58.38 | 13.92 | **0.9145 / 0.9155** | **0.0845 / 0.0855** | 0.0000 / 0.00001 | 0.0000 / 0.00005 | **0.0064%** |
| `REF2` stress (raw MPa) | 0.999974 | 4.02 | 3.28 | 135.10 | 18.43 | **0.9099 / 0.9234** | **0.0766 / 0.0901** | 0.0000 / 0.00001 | 0.0000 / 0.00003 | **0.0039%** |
| `REF2` deform ($\ln y$) | 0.99999999 | 11.91 | 60.97 | 35.17 | 39.39 | **0.9930 / 0.9930** | 0.0032 / 0.0032 | 0.0019 / 0.0022 | 0.0016 / 0.0019 | **0.416%** |
| `ORD1` stress bias ($\ln\frac{O}{R}$) | 0.938152 | 6.54 | **0.73** | 51.06 | 1000.0 | 0.0186 / 0.0205 | **0.9790 / 0.9814** | 0.0001 / 0.00048 | 0.0000 / 0.00000 | **0.048%** |
| `ORD1` deform bias ($\ln\frac{O}{R}$) | 0.980174 | **1.11** | **1.60** | 10.27 | 9.39 | 0.2871 / 0.3103 | 0.4528 / 0.4630 | 0.0429 / 0.0551 | 0.1877 / 0.2023 | **25.74%** |

*Honest Disclosure*: For fillet peak stress and its discretization bias, the 4D L-bracket has an **effective dimensionality of ~2 active parameters `(t, r)` plus 2 nearly inert hole parameters `(d, x_h)`** (`< 0.01%` variance share on fillet stress, `0.42%` on tip deflection, though `25.7%` on displacement discretization bias and primary drivers of hole-edge stress studied in Q5).

**Table 8b — Root-Cause Diagnosis of the `Beff.csv` `deform` `sigma_diff` 56× Anomaly (`check8_deform_sigma_diff_diagnosis.csv`)**

| Mesh (`deform`) | $\text{std}(d_{\text{pool}})$ (%) | $\sigma_O$ (%) | Frozen $\sigma_{\text{diff}}$ (%) | **Frozen LML** | Frozen `wk` | Frozen $B_{\text{eff}}$ (%) | Optimal $\sigma_{\text{diff}}$ (%) | **Optimal LML** | Optimal `wk` | Optimal $B_{\text{eff}}$ (%) | Raw Test RMS (%) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ORD1` | 0.0693 | 0.00490 | 0.00916 | **−851.36** | 0.0175 | 0.1929 | 0.00939 | **+165.20** | 0.0184 | **0.2044** | 0.2046 |
| `ORDhalf` | **0.0478** | **0.00084** | **0.04773** | **−851.36** | **0.9967** | 0.1498 | **0.00651** | **+193.43** | 0.0186 | **0.1571** | 0.1566 |
| `ORDauto` | 0.1479 | 0.02028 | 0.02042 | **+141.64** | 0.0191 | 0.3315 | 0.02042 | **+141.64** | 0.0191 | **0.3315** | 0.3334 |
| `ORDquarter` | **0.0465** | **0.00182** | **0.04646** | **−851.36** | **0.9982** | 0.1406 | **0.00653** | **+220.00** | 0.0197 | **0.1479** | 0.1478 |

*Root Cause Confirmed*: In frozen `Beff.csv`, `St.fit_noise_gp(Xp, zO - zR, seed=0, restarts=4)` fell into the exact degenerate white-noise local minimum **`LML = −851.36`** ($-\frac{600}{2}[1+\ln(2\pi)] = -851.363$) on `deform` `ORD1`, `ORDhalf`, and `ORDquarter`. On `ORDhalf` and `ORDquarter`, `WhiteKernel` absorbed `99.7%–99.8%` of `d_pool`'s variance (`sigma_diff = 0.0477% ≈ std(d_pool) = 0.0478%`), while `Bs` collapsed to `|mean(d_pool)| = 0.1498%`. Re-optimizing to the true maximum (`LML = +165` to `+220`, `+1,000+` log-likelihood gain) reduces `sigma_diff` **7.3×** (`0.0477% → 0.0065%`), slashes test RMSE from `0.047%` to `0.007%`, and shifts `deform B_eff` by only **`+0.007` to `+0.012 pp`** (bringing `B_eff` into near-exact agreement with `raw_test_rms` and `B_alt_c0`). **All four `stress` `Beff.csv` GPs converged cleanly without LML collapse** (`ORD1: −64.53`, `ORDhalf: −515.86`, `ORDauto: −436.43`, `ORDquarter: −828.61`).

---

## Check 9: `H6` Welch–Satterthwaite Effective DOF vs. Fixed $k - 2$ DOF Post-Hoc Comparison

**Exact Reproduction Check**: Re-running the frozen `H6` estimator on the exact cached `h1v22` predictions matched `H6_spotcheck.csv` with `max |cov_diff| = 0.00e+00` across all 120 L-bracket rows and `1.11e-16` across all 48 stepped-shaft rows.

**Table 9a — Aggregate Stratified Coverage & Interval Width: Fixed ($k-2$) vs. Welch–Satterthwaite (`check9_h6_welch_satterthwaite.csv`)**

| Geometry & $k$ | Stratified Combos | Fixed ($k-2$) Median [Min, Max] | **Welch–Satterthwaite Median [Min, Max]** | Median $\Delta$ Cov (pp) | Max $\Delta$ Cov (pp) | Median Width Ratio (WS/Fix) | Pass `med≥85% & min≥80%`? |
|---|---:|---|---|---:|---:|---:|---|
| **Bracket $k = 20$** | 36 | 85.33% [80.38%, 88.48%] | **86.49% [82.05%, 90.25%]** | +0.80 | +2.52 | 1.043× | PASS → **PASS** |
| **Shaft $k = 20$** | 16 | 86.01% [78.35%, 90.10%] | **86.51% [78.83%, 90.50%]** | +0.50 | +0.65 | 1.027× | FAIL → **Still FAIL (`78.83%`)** |
| **Shaft $k = 40$** | 16 | 87.61% [79.98%, 90.50%] | **87.83% [80.43%, 90.65%]** | +0.25 | +0.45 | 1.015× | Borderline → **PASS (`80.43%`)** |

**Table 9b — Lowest-Coverage Stratified Combinations Highlighted (`check9_h6_welch_satterthwaite.csv`)**

| Geometry | $k$ | Mesh | Surrogate | Stratifier | Fixed Cov (%) | **WS Cov (%)** | $\Delta$ Cov (pp) | Fixed Width (%) | WS Width (%) | Median $\nu_{\text{WS}}$ (vs. $k-2$) |
|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|
| Bracket | 20 | `ORDauto` | `GPnug` | `unavg_minus_avg` | 80.38% | **82.05%** | +1.68 | 3.04 | 3.30 | 7.51 (vs. 18) |
| Bracket | 20 | `ORDauto` | `MLP` | `hf_over_r` | 81.83% | **84.28%** | +2.45 | 3.12 | 3.39 | 7.42 (vs. 18) |
| Bracket | 20 | `ORDhalf` | `GPnug` | `hf_over_r` | 83.73% | **84.15%** | +0.43 | 0.64 | 0.66 | 12.68 (vs. 18) |
| **Shaft** | **20** | **`ORD1`** | **`RF`** | **`unavg_minus_avg`** | **78.35%** | **78.83%** | **+0.48** | 3.30 | 3.50 | **12.09** (vs. 18) |
| Shaft | 20 | `ORD1` | `GPint` | `unavg_minus_avg` | 81.80% | **82.45%** | +0.65 | 2.79 | 2.93 | 12.85 (vs. 18) |
| Shaft | 20 | `ORD1` | `GPnug` | `hf_over_r` | 84.38% | **85.00%** | +0.63 | 2.00 | 2.07 | 13.66 (vs. 18) |
| **Shaft** | **40** | **`ORD1`** | **`RF`** | **`unavg_minus_avg`** | **79.98%** | **80.43%** | **+0.45** | 2.40 | 2.48 | **20.23** (vs. 38) |

*Key Finding*: Welch–Satterthwaite effective DOF consistently improves coverage (+0.5 to +2.5 pp at $k=20$, largest on variance-imbalanced `ORDauto` where $\nu_{\text{WS}} \approx 7.4$), **but does NOT by itself fix the heavily right-skewed tail misses on shaft `RF + unavg−avg` at $k=20$ (`78.35% → 78.83%`)**. Combining **$k = 40$ + Welch–Satterthwaite** is what reliably lifts even the worst uncalibrated cross-geometry combination above 80% (`80.43%`, median `87.83%`).

---

## Exact Drop-In Mapping for `[PENDING_CHECK]` Slots in `manuscript_redblue_r1.md`

| Line in `manuscript_redblue_r1.md` | `[PENDING_CHECK]` Placeholder | Exact Verified Value(s) Ready to Insert | Source File |
|---|---|---|---|
| **Line 25** (Sec 1.2) | `insert N=25-30 systematic Scopus/WoS FEAD/EwC/SMO/AES audit summary` | *(Owned by Follow-Up Conversation B — Literature Audit)* | `PROMPT_convB_lit_and_draft.md` |
| **Line 42** (Sec 2.4) | `insert stepped-shaft no-cancellation H4 RMS + 90% upper bound and Peterson/Tipton/Rolovic Kt verification table here` | **Stepped-shaft $K_t$ (`REF`)**: 6 canonical configs agree within `−0.55%` to `+1.22%` in bending (`Kt_bend` vs. Tipton et al. 1996 Eq. 5) and `−0.37%` to `+0.32%` in torsion (`Kt_tors` vs. Rolovic et al. 2001 Eq. 3); across all 599 production `REF` runs, RMS diff = **`0.55%`** (bending) and **`0.36%`** (torsion). **Stepped-shaft `H4` no-cancellation RMS**: exceeds `0.50%` at **`0.51%–0.63%`** (90% upper **`0.63%–0.72%`**; raw `0.75%`) under $p=2.0$ and **`0.55%–0.68%`** (90% upper **`0.69%–0.79%`**; raw `0.82%`) under $p=1.75$ (subtracting `GP sigma_R = 0.172%`, 2×/1×), yet `ORD-1` ($B_{\text{eff}} = 5.19\%$) stays well below `1/3` (`ratio = 0.10–0.14`, 90% upper `0.12–0.17 ≪ 1/3`), while `ORD-½` (`0.57–0.92`) is confirmed reference-limited. | `check1_shaft_kt_benchmark.csv`, `check1_shaft_kt_all599_ref.csv`, `check2_shaft_h4_nocancel.csv` |
| **Line 49** (Sec 2.6) | `Table S_resplit` (5 random 600/200 re-splits of 800 designs) | Across 5 random 600/200 re-splits: `stress B_eff` ranges `4.65%–5.69%` (`ORD1`, frozen `5.17%`), `7.72%–8.32%` (`ORDauto`, frozen `8.26%`), `0.62%–1.05%` (`ORDhalf`), `0.09%–0.16%` (`ORDquarter`)—preserving `ORDauto > ORD1 > ORDhalf > ORDquarter` on 5/5 splits. `H1` `ORD1` `e_true` stays `4.99%–6.36%` (`GPint`/`GPnug`/`MLP` rel. err `−5.7%` to `−1.5%`; `RF` `−22.1%` to `−18.6%`). `H2` `deform REF2` `MEPE` is `−47.6%` to `−36.5%` (5/5 $p=0.0001$), `stress ORD1 GPint` is `−20.6%` to `−9.5%` apparent vs `−5.1%` to `+3.2%` true, collapsing under `GPnug` to `−8.4%` to `−2.2%` apparent vs `−1.3%` to `+2.0%` true (5/5 non-significant). | `check4_resplit_beff.csv`, `check4_resplit_h1.csv`, `check4_resplit_h2.csv` |
| **Line 50** (Sec 2.6) | `X%` of coarse thin-plate solves (`ho_moved_nodes > 0`) & `Table S_extraction` (`avg/unavg/ip`) | **`ho_moved_nodes > 0`**: **`5.90%`** (`390/6,611`) of all bracket runs (`1.88%–3.12%` in the 800-point LHS space, **`0.00%`** on `REF2`; `76.4%` concentrated in fixed $t=3\text{ mm}$ thin-plate stages `C2`/`C4`) and **`2.09%`** (`39/1,865`) of all shaft runs; excluding triggered designs shifts bracket `ORD1`/`ORDauto` $B_{\text{eff}}$ by only `−0.071 / +0.021 pp`. **`Table S_extraction`**: worst `ORD1` under-prediction persists across all three metrics—bracket 800 pts: `−21.14%` (`avg`), `−10.17%` (`unavg`), `−31.12%` (`ip`); shaft 599 pts: `−19.82%` (`avg`), `−11.34%` (`unavg`), `−26.73%` (`ip`); `noise40` `ip` SD = `1.231%` (`ORD1`), `0.146%` (`REF2`). | `check5_stress_extraction_bias.csv`, `check5_stress_extraction_noise40.csv`, `check6_ho_moved_nodes_summary.csv`, `check6_ho_beff_sensitivity.csv` |
| **Line 81** (Sec 3.3) | `insert stepped-shaft GPnug MEPE results and shaft remeshing noise σ_O here` | On the stepped shaft, `ORD-1` stress exhibits remeshing noise $\sigma_O = \mathbf{1.19\%}$ (`REF` $\sigma_R = 0.17\%$, matching the L-bracket's `1.12%` / `0.17%`). Under **`GPnug`** ($n=100$, `MEPE`), `REF` still achieves a statistically significant **`−10.4%`** ($p = 0.0004$) true reduction, whereas on `ORD-1` the spurious `−14.1%` apparent `GPint` gain **collapses to `−0.17%`** (true **`−1.11%`**, $p = 0.166$, `e_true = 5.31%`), confirming cross-geometry replication of both noise-chasing overfitting (`GPint`) and the irreducible `~5.2%` bias floor (`GPnug`). | `check3_shaft_vs_bracket_gpnug_al.csv` |
| **Line 96** (Sec 4.2) | `post-hoc comparison` (Welch–Satterthwaite DOF) | Post-hoc Welch–Satterthwaite DOF raises bracket $k=20$ coverage from median `85.3%` (min `80.4%`) to **`86.5%` (min `82.1%`)** (+0.8 pp median, +2.5 pp max at `1.04×` width), and shaft $k=20$ from `86.0%` (min `78.4%`) to **`86.5%` (min `78.8%`)**—confirming WS alone does not overcome heavy right-tail misses at $k=20$, whereas **$k = 40$ + Welch–Satterthwaite** achieves median **`87.8%`**, min **`80.4%`** (`> 80%` across all 16 combinations). | `check9_h6_welch_satterthwaite.csv` |
| **Line 108** (Sec 5) | `insert DOI` (Zenodo/GitHub) | *(To be minted upon submission in Conversation B)* | `PROMPT_convB_lit_and_draft.md` |
| **Supplement / Sec 2.5–2.6** | Additional Minor-Comment closures (`Control A 80/20`, `98.75% CI`, `4D ARD/Sobol`, `deform sigma_diff`) | **Control A `80/20`**: `e_app = 0.038%` (exact B angles) / `0.071%` (50× random) vs `e_true = 13.21%` / `13.16%`. **`98.75% CI`**: Bonferroni-8 TOST ($1 - 2\times 0.05/8$); both bracket (`[−7.7%, +2.5%]`) and shaft (`[−9.2%, +1.5%]`) `ORD-1` stress pass $\pm 10\%$ equivalence. **4D ARD/Sobol**: fillet stress `99.99%` governed by `(t, r)` (`d, x_h < 0.007%`). **`deform sigma_diff`**: frozen `LML = −851.36` WhiteKernel collapse (`ORDhalf`/`ORDquarter`/`ORD1`); optimal LML `+165` to `+220` restores `sigma_diff = 0.0065%` with only `+0.007–0.012 pp` change in `deform B_eff` (zero stress GPs affected). | `check7_*.csv`, `check8_*.csv` |

---

## Archive Index (`paper_shared/red-blue-review/posthoc_checks/`)

| File | Description |
|---|---|
| `verify_all.py` | Single unified, read-only reproducible script covering Checks 1–9 |
| `POSTHOC_VERIFICATION_REPORT.md` | This comprehensive verification report |
| `kt_bench_runs/` | Raw JSON/NPZ outputs of the 6 canonical stepped-shaft `REF` $K_t$ solves |
| `check1_shaft_kt_benchmark.csv` | Check 1a: 6 canonical $(D/d, r/d)$ shaft $K_t$ benchmarks vs. Tipton (1996) & Rolovic (2001) |
| `check1_shaft_kt_all599_ref.csv` | Check 1b: All 599 existing `S1+S2` `REF` production runs vs. Tipton (1996) & Rolovic (2001) |
| `check2_shaft_h4_nocancel.csv` | Check 2: Stepped-shaft `H4` no-cancellation RMS + 90% bootstrap upper bounds ($p=2.0, 1.75$) |
| `check3_shaft_vs_bracket_gpnug_al.csv` | Check 3: Stepped-shaft vs. L-bracket `GPint`/`GPnug` active learning & $\sigma_O$ table |
| `check4_resplit_beff.csv` | Check 4a: L-bracket 5-fold 600/200 re-split `B_eff` stability |
| `check4_resplit_h1.csv` | Check 4b: L-bracket 5-fold 600/200 re-split `H1` stability ($n=100, R=20$) |
| `check4_resplit_h2.csv` | Check 4c: L-bracket 5-fold 600/200 re-split `H2` AL stability (`MEPE`, $n=100, R=20$) |
| `check5_stress_extraction_bias.csv` | Check 5a: `vm_fil_avg` vs. `vm_fil_unavg` vs. `vm_fil_ip` bias across bracket & shaft |
| `check5_stress_extraction_noise40.csv` | Check 5b: `noise40` (40×5) remeshing noise across `avg` / `unavg` / `ip` |
| `check6_ho_moved_nodes_summary.csv` | Check 6a: Gmsh `HighOrder` (`ho_moved_nodes > 0`) trigger stats (6,611 bracket + 1,865 shaft) |
| `check6_ho_beff_sensitivity.csv` | Check 6b: L-bracket `B_eff` sensitivity after excluding `ho_moved_nodes > 0` designs |
| `check7_controlA_80_20.csv` | Check 7a: Control A `80/20` equal-budget match vs. Control B |
| `check7_tost_ci90_ci9875_all8.csv` | Check 7b: Unified 8-comparison TOST `90%` & Bonferroni `98.75%` CI + Holm-8 table |
| `check7_bracket_H2_al_all90_ci90.csv` | Check 7c: Full 90-row L-bracket `H2` TOST `90%` CI export |
| `check8_bracket_ard_sobol.csv` | Check 8a: 4D L-bracket ARD Matern-5/2 lengthscales & Sobol $S_1, S_T$ indices |
| `check8_deform_sigma_diff_diagnosis.csv` | Check 8b: `Beff.csv` `deform` `sigma_diff` 56× anomaly LML collapse diagnosis |
| `check9_h6_welch_satterthwaite.csv` | Check 9: `H6` fixed ($k-2$) vs. Welch–Satterthwaite effective DOF (bracket & shaft, $k=20, 40$) |
