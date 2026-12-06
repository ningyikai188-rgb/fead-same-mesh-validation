# 预定分析报告（full）

数据哈希 b799e62fa2c9；行数 6611；耗时 1320 秒

| 预期 | 用的数据 | 预期内容 | 实测 | 判定 |
|---|---|---|---|---|
| H1a | GP、MLP 中 x ≥ 0.5 的组合（66 个；x 更小的 30 个只报告） | |交叉项|/B_eff² < 0.2 | 最大 1.71；通过 40/66；x < 0.5 的组合 |交叉项|/真实误差² 最大 0.18 | 不成立 |
| H1b | x ∈ [0.5, 2] 的 GP/MLP 组合（35 个） | 公式预测真实误差在 ±10% 内 | 最大偏差 +16.4% | 不成立 |
| H1c | GP/MLP 全部组合，过原点回归 | 超出量 vs B_eff² 斜率 ∈ [0.9, 1.1] | 斜率 1.041 | 成立 |
| H1d | 随机森林全部组合的中位数 | 零交叉项公式低估 15–25% | 相对偏差中位数 -0.5%（范围 -19.2% 到 -0.1%） | 不成立 |
| H0a | 名义点和最坏角点 | 名义点两种加密都 < 1%；最坏角点 ORD-1→ORD-½ > 10% | 名义点 圆角 +0.31%、全局 -0.81%；最坏角点 +11.2% | 成立 |
| H0b | 候选池估计的应力 B_eff | ORD-auto ≈ ORD-1 > ORD-½ > ORD-¼ | ORDauto 8.26%, ORD1 5.17%, ORDhalf 0.83%, ORDquarter 0.14% | 成立 |
| H0c（探索） | 偏差 ∝ (h_f/r)^q，各网格共用 q | 试点粗估 q ≈ 1.5 | q = 1.65（ORD1,ORDhalf,ORDquarter） | 探索性，不判定 |
| H7a | 重划噪声（40 个点）vs GP 有效噪声 | 重划噪声 ≤ 有效噪声 | ORD1 1.09/1.12%, ORDauto 0.96/1.50%, ORDhalf 0.49/0.55%, ORDquarter 0.18/0.18%, REF2 0.12/0.17% | 成立 |
| H7b | 同一扰动下 ORD 与 REF2 偏离的相关 | |ρ| < 0.3 | ORD1 -0.12 (n=200), ORDauto 0.03 (n=200), ORDhalf 0.06 (n=200), ORDquarter -0.04 (n=200) | 成立 |
| H3a | 对照 A（固定网格） | 噪声项 < 0.05% | ORD1 0.0002%, REF2 0.0002% | 成立 |
| H3c-A | 对照 A 同网格验证 | 表面误差 < 真实误差（偏差被藏住） | 表面 0.01%，真实 13.17% | 成立 |
| H3c-B | 对照 B 同网格验证 | 表面误差 < 真实误差（偏差被藏住） | 表面 1.12%，真实 12.34% | 成立 |
| H3b | 对照 B（每点重划） | 噪声项 ≈ 实测重划噪声（1.88%） | 1.027% | 成立 |
| H4a | REF2 加密子集（24 个点，6 层；外推修正 ×4/3 或 ×2，扣噪声） | REF2 系统误差设计空间 RMS ≤ 0.5% | stress 0.22%（90% 上界 0.36%）, deform 0.03%（90% 上界 0.03%）, hole 1.03%（90% 上界 1.44%） | 成立 |
| H4b | REF2 误差 / 各普通网格 B_eff | ≤ 1/3（ORD1, ORDhalf, ORDauto；ORD-¼ 只报告） | stress-ORD1 0.04, stress-ORDhalf 0.26, stress-ORDauto 0.03, deform-ORD1 0.14, deform-ORDhalf 0.18, deform-ORDauto 0.08 | 成立 |
| Q5-孔边 | 孔边 REF2 误差 / 各网格孔边 B_eff | ≤ 1/3 的网格孔边应力进 H1、H6 | ORD1 0.73, ORDhalf 0.73, ORDauto 1.12, ORDquarter 0.76；进入：无 | 数据不足 |
| H6a | k = 20，分层设计，各组合（输出×网格×代理模型×分层量）；U 约 700 点；高层 15%、放 12/8 点；随机抽只报告 | 覆盖率中位数 ≥ 85% 且最低 ≥ 80% | 全部 36 个组合：中位 85%、最低 80%（deform 中位 87%、最低 85%（12 个）；stress 中位 85%、最低 80%（24 个））；估计/真值中位数 0.98–1.00；随机抽覆盖率 64–89% | 成立 |
| H6b-deform-hg_over_t | k = 20，deform，12 个组合（网格×代理模型） | 窄幅中位数 > 0 且 90% bootstrap 区间下界 > 0（报告大小） | 中位数 -2%（90% 区间 -3% 到 1%；各组合 -18% 到 21%） | 不成立 |
| H6b-stress-hf_over_r | k = 20，stress，12 个组合（网格×代理模型） | 窄幅中位数 > 0 且 90% bootstrap 区间下界 > 0（报告大小） | 中位数 41%（90% 区间 39% 到 43%；各组合 -29% 到 65%） | 成立 |
| H6b-stress-unavg_minus_avg | k = 20，stress，12 个组合（网格×代理模型） | 窄幅中位数 > 0 且 90% bootstrap 区间下界 > 0（报告大小） | 中位数 40%（90% 区间 38% 到 42%；各组合 -26% 到 51%） | 成立 |
| H2a | 插值 GP、n = 100、ORD 训练，全部策略 | 实测收益与公式预测相差 ≤ 3 个百分点 | 最大相差 5.5 个百分点（24 个比较） | 不成立 |
| H2b-stress | MEPE、插值 GP、n = 100 | 收益（越负越大）按 REF2 > ORDquarter > ORDhalf > ORD1 > ORDauto 递减 | REF2 -16.0%, ORDquarter -6.5%, ORDhalf -9.1%, ORD1 -2.9%, ORDauto -2.7% | 不成立 |
| H2b-deform | MEPE、插值 GP、n = 100 | 收益（越负越大）按 REF2 > ORDquarter > ORDhalf > ORD1 > ORDauto 递减 | REF2 -38.6%, ORDquarter -13.1%, ORDhalf -12.1%, ORD1 -6.8%, ORDauto -5.5% | 成立 |
| H5 | - | 第二个零件：H1、H2 成立；偏差对 h_f/r 与支架共线 | 轴的数据尚未产生 | 数据不足 |

表格：tables/*.csv

```
data rows: 6611 sets: ['checks2', 'control_B', 'noise40', 'pilot6', 'pool', 'refstudy24', 'sweep_t3', 'sweep_t6', 'test'] meshes: ['ORD1', 'ORD1_del', 'ORD1_g12', 'ORD1_half', 'ORD2', 'ORDauto', 'ORDhalf', 'ORDquarter', 'REF2', 'REF2_full'] quick: False
[H1a] 不成立 | |交叉项|/B_eff² < 0.2 | 最大 1.71；通过 40/66；x < 0.5 的组合 |交叉项|/真实误差² 最大 0.18
[H1b] 不成立 | 公式预测真实误差在 ±10% 内 | 最大偏差 +16.4%
[H1c] 成立 | 超出量 vs B_eff² 斜率 ∈ [0.9, 1.1] | 斜率 1.041
[H1d] 不成立 | 零交叉项公式低估 15–25% | 相对偏差中位数 -0.5%（范围 -19.2% 到 -0.1%）
H1 done 385s
[H0a] 成立 | 名义点两种加密都 < 1%；最坏角点 ORD-1→ORD-½ > 10% | 名义点 圆角 +0.31%、全局 -0.81%；最坏角点 +11.2%
[H0b] 成立 | ORD-auto ≈ ORD-1 > ORD-½ > ORD-¼ | ORDauto 8.26%, ORD1 5.17%, ORDhalf 0.83%, ORDquarter 0.14%
[H0c（探索）] 探索性，不判定 | 试点粗估 q ≈ 1.5 | q = 1.65（ORD1,ORDhalf,ORDquarter）
[H7a] 成立 | 重划噪声 ≤ 有效噪声 | ORD1 1.09/1.12%, ORDauto 0.96/1.50%, ORDhalf 0.49/0.55%, ORDquarter 0.18/0.18%, REF2 0.12/0.17%
[H7b] 成立 | |ρ| < 0.3 | ORD1 -0.12 (n=200), ORDauto 0.03 (n=200), ORDhalf 0.06 (n=200), ORDquarter -0.04 (n=200)
[H3a] 成立 | 噪声项 < 0.05% | ORD1 0.0002%, REF2 0.0002%
[H3c-A] 成立 | 表面误差 < 真实误差（偏差被藏住） | 表面 0.01%，真实 13.17%
[H3c-B] 成立 | 表面误差 < 真实误差（偏差被藏住） | 表面 1.12%，真实 12.34%
[H3b] 成立 | 噪声项 ≈ 实测重划噪声（1.88%） | 1.027%
H4 budget: {'stress': {'rms': 0.21616376728008133, 'upper90': 0.35936374979925506}, 'deform': {'rms': 0.027675937596059002, 'upper90': 0.029222430420959643}, 'hole': {'rms': 1.0337357451455333, 'upper90': 1.441462864110979}} strata: 6 (full design: 6)
[H4a] 成立 | REF2 系统误差设计空间 RMS ≤ 0.5% | stress 0.22%（90% 上界 0.36%）, deform 0.03%（90% 上界 0.03%）, hole 1.03%（90% 上界 1.44%）
[H4b] 成立 | ≤ 1/3（ORD1, ORDhalf, ORDauto；ORD-¼ 只报告） | stress-ORD1 0.04, stress-ORDhalf 0.26, stress-ORDauto 0.03, deform-ORD1 0.14, deform-ORDhalf 0.18, deform-ORDauto 0.08
[Q5-孔边] 数据不足 | ≤ 1/3 的网格孔边应力进 H1、H6 | ORD1 0.73, ORDhalf 0.73, ORDauto 1.12, ORDquarter 0.76；进入：无
[H6a] 成立 | 覆盖率中位数 ≥ 85% 且最低 ≥ 80% | 全部 36 个组合：中位 85%、最低 80%（deform 中位 87%、最低 85%（12 个）；stress 中位 85%、最低 80%（24 个））；估计/真值中位数 0.98–1.00；随机抽覆盖率 64–89%
[H6b-deform-hg_over_t] 不成立 | 窄幅中位数 > 0 且 90% bootstrap 区间下界 > 0（报告大小） | 中位数 -2%（90% 区间 -3% 到 1%；各组合 -18% 到 21%）
[H6b-stress-hf_over_r] 成立 | 窄幅中位数 > 0 且 90% bootstrap 区间下界 > 0（报告大小） | 中位数 41%（90% 区间 39% 到 43%；各组合 -29% 到 65%）
[H6b-stress-unavg_minus_avg] 成立 | 窄幅中位数 > 0 且 90% bootstrap 区间下界 > 0（报告大小） | 中位数 40%（90% 区间 38% 到 42%；各组合 -26% 到 51%）
H6 done 474s
      out train_mesh method  benefit_true   ci95_lo   ci95_hi       p  p_holm
0  stress       REF2   mepe     -0.159661 -0.270439 -0.024213  0.0220  0.0660
1  stress    ORDhalf   mepe     -0.091393 -0.169253 -0.001873  0.0444  0.0888
2  stress       ORD1   mepe     -0.028920 -0.066019  0.012129  0.1664  0.1664
3  deform       REF2   mepe     -0.386285 -0.461404 -0.294932  0.0001  0.0006
4  deform    ORDhalf   mepe     -0.120642 -0.171177 -0.067394  0.0001  0.0006
5  deform       ORD1   mepe     -0.067580 -0.115070 -0.017687  0.0068  0.0272
[H2a] 不成立 | 实测收益与公式预测相差 ≤ 3 个百分点 | 最大相差 5.5 个百分点（24 个比较）
[H2b-stress] 不成立 | 收益（越负越大）按 REF2 > ORDquarter > ORDhalf > ORD1 > ORDauto 递减 | REF2 -16.0%, ORDquarter -6.5%, ORDhalf -9.1%, ORD1 -2.9%, ORDauto -2.7%
[H2b-deform] 成立 | 收益（越负越大）按 REF2 > ORDquarter > ORDhalf > ORD1 > ORDauto 递减 | REF2 -38.6%, ORDquarter -13.1%, ORDhalf -12.1%, ORD1 -6.8%, ORDauto -5.5%
H2 done 1320s
[H5] 数据不足 | 第二个零件：H1、H2 成立；偏差对 h_f/r 与支架共线 | 轴的数据尚未产生
```
