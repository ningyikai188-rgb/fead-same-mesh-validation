"""analyze_shaft.py - pre-registered analysis of the shaft (design v2.5: 7.4 transfer test; 7e: H1, H2, reference
error budget, Holm over the 8 confirmatory comparisons). Frozen (sha256 recorded) before the first analysis of the
shaft's full data.

  python3 analyze_shaft.py --root ~/shaft/results --pkg ~/shaft --bracket ~/bracket --out ~/shaft/analysis_out \
      [--part transfer|all] [--jobs 8] [--quick]

Rules
* The bracket's FROZEN analysis code is called unchanged (analysis/analyze.py: run_h1, run_h6, run_h2, run_h4;
  stats.py; models.py). Before importing it, its sha256 is checked against <bracket>/FROZEN_SHA256.txt; any mismatch
  -> exit 3. This script's own files are checked against FROZEN_SHAFT_SHA256.txt (next to it) when that file exists;
  without it the script refuses to run unless --unfrozen-test is given (cloud tests on synthetic data only).
* In memory only: (1) data.XCOLS / LO / HI are set to the shaft's design variables (D, r, k) and ranges - r is column 1,
  where the frozen H6 code takes r for h_f/r; (2) plan_shaft.json "frozen_plan_overrides" restrict outputs/meshes as
  7.4 and 7.3 say (deep update of the frozen plan.json). Nothing else of the frozen plan is changed.
* Confirmatory 1 (7.4): risk score h_f/r; Spearman(score, |b|) and share of sum b^2 in the top 15 % by score; bootstrap
  over points (2000, seed 7401), 90 % percentile intervals; ORD-1 judged, ORD-1/2 reported with the same thresholds;
  bracket (test + pool, 800 points) reported for comparison.
* Confirmatory 2 (7.4): frozen run_h1 (random training, n = 100, 20 repetitions, 4 surrogates) + frozen run_h6 on the
  stress of ORD-1 and ORD-1/2 (H6a / H6b rules unchanged).
* Exploratory 3: shared-q fit |b| = a_m (h_f/r)^q exactly as the frozen H0c; comparison with the bracket's q and a_m;
  bracket-coefficient prediction / measured; regression of ln|b| on ln(h_f/r), ln(h_g/r), ln(D/d), k (|b| >= 0.5 %).
* 7e: H1 (stress and end rotation), H2 (two confirmatory stress comparisons + descriptive), Holm over 8 (bracket 6 +
  shaft 2) and Bonferroni 98.75 % intervals (design appendix 2f) for the shaft's 2, H4 (budget S3 + half/full S4 with the
  appendix 2a synthesis: HF = sqrt(max(mean(dbar^2) - mean(v), 0)), conservative HF_cons = sqrt(mean(dbar^2))).
Outputs: OUT/report_transfer.md, OUT/report.md (part all), OUT/tables/*.csv, OUT/cache, OUT/log.txt. Exit 0 = ok,
2 = an analysis step raised an error (see OUT/errors.log), 3 = frozen-file check failed.
"""
import os, sys, json, argparse, hashlib, math, time, copy, traceback
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import shaft_data as SD

LOGL = []


def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOGL.append(s)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def deep_update(d, u):
    for k, v in u.items():
        if isinstance(v, dict) and isinstance(d.get(k), dict):
            deep_update(d[k], v)
        else:
            d[k] = v
    return d


def check_frozen_bracket(bracket):
    fz = os.path.join(bracket, "FROZEN_SHA256.txt")
    rows = [l.split() for l in open(fz) if l.strip()]
    need = {"analysis/analyze.py", "analysis/data.py", "analysis/models.py", "analysis/stats.py", "analysis/plan.json"}
    bad = []
    for h, f in rows:
        if f in need:
            if sha(os.path.join(bracket, f)) != h:
                bad.append(f)
            need.discard(f)
    if need:
        bad += sorted("not in FROZEN_SHA256.txt: " + f for f in need)
    return bad


def check_frozen_self():
    fz = os.path.join(HERE, "FROZEN_SHAFT_SHA256.txt")
    if not os.path.exists(fz):
        return None
    bad = []
    for l in open(fz):
        if l.strip() and not l.startswith("#"):
            h, f = l.split()[:2]
            if sha(os.path.join(HERE, f)) != h:
                bad.append(f)
    return bad


# ------------------------------------------------------------------ confirmatory 1
def conf1_stats(score, b, frac):
    from scipy.stats import spearmanr
    n = len(b); nt = int(round(frac * n))
    rho = float(spearmanr(score, np.abs(b)).correlation)
    top = np.argsort(-score, kind="stable")[:nt]
    share = float(np.sum(b[top] ** 2) / np.sum(b ** 2))
    return rho, share


def conf1(pairs, C, label):
    """pairs: dict mesh -> (score, b). Returns rows with point estimates and bootstrap intervals."""
    rows = []
    for mesh, (score, b) in pairs.items():
        rho, share = conf1_stats(score, b, C["top_fraction"])
        rng = np.random.default_rng(C["seed"]); B = C["boot"]; rs, ss = np.empty(B), np.empty(B)
        for i in range(B):
            j = rng.integers(0, len(b), len(b))
            rs[i], ss[i] = conf1_stats(score[j], b[j], C["top_fraction"])
        a = (1 - C["ci"]) / 2 * 100
        rows.append(dict(part=label, mesh=mesh, n=len(b), spearman=rho, spearman_lo=float(np.percentile(rs, a)),
                         spearman_hi=float(np.percentile(rs, 100 - a)), share_top=share,
                         share_lo=float(np.percentile(ss, a)), share_hi=float(np.percentile(ss, 100 - a)),
                         rms_b=float(np.sqrt(np.mean(b ** 2))), mean_b=float(np.mean(b))))
    return pd.DataFrame(rows)


def judge1(r, C):
    return bool(r.spearman >= C["rho_point_min"] and r.spearman_lo >= C["rho_lower_min"]
                and r.share_top >= C["share_point_min"] and r.share_lo >= C["share_lower_min"])


# ------------------------------------------------------------------ exploratory 3 (frozen H0c method)
def fit_shared_q(groups, grid):
    """groups: dict mesh -> (h_over_r, d) with d = ln(ORD/REF) (signed). Same least squares as frozen run_h0 (H0c)."""
    best = None
    for qq in np.linspace(*grid[:2], int(grid[2])):
        sse = 0.0; am = {}
        for m, (x, d) in groups.items():
            xq = x ** qq; a = -float((d * xq).sum() / (xq ** 2).sum()); am[m] = a
            sse += float(((d + a * xq) ** 2).sum())
        if best is None or sse < best[1]:
            best = (float(qq), sse, am)
    return best[0], {m: 100 * a for m, a in best[2].items()}


def ols_boot(X, y, B, seed):
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    rng = np.random.default_rng(seed); bs = []
    for _ in range(B):
        j = rng.integers(0, len(y), len(y)); bs.append(np.linalg.lstsq(X[j], y[j], rcond=None)[0])
    bs = np.array(bs)
    return beta, np.percentile(bs, 5, axis=0), np.percentile(bs, 95, axis=0)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True); ap.add_argument("--pkg", required=True)
    ap.add_argument("--bracket", required=True); ap.add_argument("--bracket-results", default=None)
    ap.add_argument("--out", required=True); ap.add_argument("--part", choices=["transfer", "all"], default="all")
    ap.add_argument("--jobs", type=int, default=4); ap.add_argument("--quick", action="store_true")
    ap.add_argument("--unfrozen-test", action="store_true")
    a = ap.parse_args()
    os.makedirs(os.path.join(a.out, "tables"), exist_ok=True)
    t0 = time.time()
    T = lambda name, d: d.to_csv(os.path.join(a.out, "tables", name + ".csv"), index=False)
    errors = []

    def guard(name, fn, default=None):
        try:
            return fn()
        except Exception:
            tb = traceback.format_exc(); errors.append(name)
            open(os.path.join(a.out, "errors.log"), "a").write("=== %s\n%s\n" % (name, tb)); log("ERROR in", name, tb[-600:])
            return default

    # ---- frozen-file checks
    badb = check_frozen_bracket(a.bracket)
    if badb:
        log("FROZEN BRACKET FILES CHANGED:", badb); sys.exit(3)
    bads = check_frozen_self()
    if bads is None and not a.unfrozen_test:
        log("REFUSING TO RUN: FROZEN_SHAFT_SHA256.txt missing (freeze the shaft analysis first, see README)"); sys.exit(3)
    if bads:
        log("FROZEN SHAFT FILES CHANGED:", bads); sys.exit(3)
    log("frozen checks ok (bracket analysis files; shaft files: %s)" % ("ok" if bads == [] else "NOT FROZEN - test run"))
    sys.path.insert(0, os.path.join(a.bracket, "analysis"))
    import data as Dm, analyze as A, stats as St
    PS = json.load(open(os.path.join(HERE, "plan_shaft.json")))
    C1, C3 = PS["transfer"]["confirmatory1"], PS["transfer"]["exploratory3"]

    # ---- bracket data (comparison only), loaded with the frozen loader before any patching
    broot = a.bracket_results or os.path.join(a.bracket, "results")
    bdf = Dm.normalize(Dm.load_full(broot, stages=["B1", "B2"]))
    bdf = bdf[(bdf.variant == "base") & (bdf.rep == 0) & (bdf.status == "Done")]

    def bracket_pairs(meshes):
        out = {}
        for m in meshes:
            s = bdf[bdf.set.isin(["test", "pool"])]
            piv = s.pivot_table(index=["set", "dp"], columns="mesh", values="stress", aggfunc="first").dropna(subset=[m, "REF2"])
            hf = s[s.mesh == m].set_index(["set", "dp"]).loc[piv.index, "hf"].values.astype(float)
            r = s[s.mesh == m].set_index(["set", "dp"]).loc[piv.index, "r"].values.astype(float)
            out[m] = (hf / r, 100 * np.log(piv[m].values / piv["REF2"].values))
        return out

    # ---- shaft data
    df = SD.load(a.root)
    comp = SD.completeness(df, a.pkg)
    log("shaft results: %d rows; expected %d jobs, found %d, missing %d, not Done %d; config hash %s" % (
        len(df), comp["expected"], comp["found"], len(comp["missing"]), len(comp["not_done"]),
        sorted(df.config_hash.dropna().unique())))
    npzc = SD.check_npz(a.root, df)
    log("npz cross-check (y = 0 mirror rule, REF rows): %d checked, worst %.1e, failures %d" % (npzc["checked"], npzc["worst"], len(npzc["bad"])))
    json.dump(dict(completeness=dict(comp, missing=comp["missing"][:50]), npz=npzc),
              open(os.path.join(a.out, "data_checks.json"), "w"), indent=1, default=str)

    # ---- in-memory patch of the frozen loader's design variables, and the plan
    Dm.XCOLS, Dm.LO, Dm.HI = SD.XCOLS, SD.LO, SD.HI
    plan = json.load(open(os.path.join(a.bracket, "analysis", "plan.json")))
    if a.quick:
        deep_update(plan, plan["quick"])
    deep_update(plan, copy.deepcopy(PS["frozen_plan_overrides"]))
    json.dump(plan, open(os.path.join(a.out, "plan_effective.json"), "w"), indent=1)
    main_df = Dm.normalize(df[df.set.isin(["test", "pool"])].copy())
    ctx = A.Ctx(main_df, plan, a.out, a.jobs, {"half_full_rms": 0.0})
    V = []      # (section, H, data, expected, observed, verdict)

    # ================= confirmatory 1
    def do_c1():
        sp = {}
        for m in ["ORD1", "ORDhalf"]:
            s = main_df[(main_df.variant == "base") & (main_df.rep == 0) & (main_df.status == "Done")]
            piv = s.pivot_table(index=["set", "dp"], columns="mesh", values="stress", aggfunc="first").dropna(subset=[m, "REF2"])
            g = s[s.mesh == m].set_index(["set", "dp"]).loc[piv.index]
            sp[m] = (g.hf.values.astype(float) / g.r.values.astype(float), 100 * np.log(piv[m].values / piv["REF2"].values))
        t = pd.concat([conf1(sp, C1, "shaft"), conf1(bracket_pairs(["ORD1", "ORDhalf"]), C1, "bracket (comparison)")])
        T("T1_risk_ranking", t)
        for _, r in t[t.part == "shaft"].iterrows():
            ok = judge1(r, C1)
            V.append(("迁移", "确认性1-" + r.mesh + ("（判定）" if r.mesh == C1["judged_mesh"] else "（单独报告）"),
                      "轴 测试+池 %d 点" % r.n,
                      "秩相关 ≥ %.1f 且 90%% 下限 ≥ %.1f；最高 15%% 份额 ≥ %.0f%% 且下限 ≥ %.0f%%" % (
                          C1["rho_point_min"], C1["rho_lower_min"], 100 * C1["share_point_min"], 100 * C1["share_lower_min"]),
                      "秩相关 %.2f [%.2f, %.2f]；份额 %.0f%% [%.0f%%, %.0f%%]" % (r.spearman, r.spearman_lo, r.spearman_hi,
                                                                       100 * r.share_top, 100 * r.share_lo, 100 * r.share_hi),
                      "成立" if ok else "不成立"))
        for _, r in t[t.part != "shaft"].iterrows():
            V.append(("迁移", "确认性1-支架对照-" + r.mesh, "支架 测试+池 %d 点" % r.n, "只报告",
                      "秩相关 %.2f [%.2f, %.2f]；份额 %.0f%% [%.0f%%, %.0f%%]" % (r.spearman, r.spearman_lo, r.spearman_hi,
                                                                       100 * r.share_top, 100 * r.share_lo, 100 * r.share_hi), "不判定"))
        return sp
    sp = guard("confirmatory 1", do_c1, {})
    log("confirmatory 1 done %.0fs" % (time.time() - t0))

    # ================= confirmatory 2 (frozen run_h1 + run_h6, stress only)
    def do_c2():
        n0 = len(ctx.verdicts)
        beffs, preds = A.run_h1(ctx, outputs=["stress"])
        del ctx.verdicts[n0:]                     # stress-only H1 lines are superseded by the full H1 in 7e
        n1 = len(ctx.verdicts)
        A.run_h6(ctx, preds, outputs=["stress"], meshes=PS["transfer"]["confirmatory2"]["meshes"])
        for v in ctx.verdicts[n1:]:
            V.append(("迁移", "确认性2-" + v["H"], v["data"], v["expected"], v["observed"], v["verdict"]))
        return beffs
    beffs_s = guard("confirmatory 2", do_c2, {})
    log("confirmatory 2 done %.0fs" % (time.time() - t0))

    # ================= exploratory 3
    def do_e3():
        rows = []
        sh = {m: (x, b / 100) for m, (x, b) in sp.items()}
        q_s, a_s = fit_shared_q(sh, C3["q_grid"])
        bp3 = bracket_pairs(["ORD1", "ORDhalf", "ORDquarter"])
        q_b3, a_b3 = fit_shared_q({m: (x, b / 100) for m, (x, b) in bp3.items()}, C3["q_grid"])
        q_b2, a_b2 = fit_shared_q({m: (x, b / 100) for m, (x, b) in bp3.items() if m != "ORDquarter"}, C3["q_grid"])
        rows.append(dict(fit="shaft ORD1+ORDhalf", q=q_s, a_ORD1=a_s.get("ORD1"), a_ORDhalf=a_s.get("ORDhalf"),
                         ratio=a_s["ORD1"] / a_s["ORDhalf"]))
        rows.append(dict(fit="bracket ORD1+ORDhalf+ORDquarter (as frozen H0c)", q=q_b3, a_ORD1=a_b3.get("ORD1"),
                         a_ORDhalf=a_b3.get("ORDhalf"), ratio=a_b3["ORD1"] / a_b3["ORDhalf"]))
        rows.append(dict(fit="bracket ORD1+ORDhalf", q=q_b2, a_ORD1=a_b2.get("ORD1"), a_ORDhalf=a_b2.get("ORDhalf"),
                         ratio=a_b2["ORD1"] / a_b2["ORDhalf"]))
        T("T3_shape_fit", pd.DataFrame(rows))
        pr = []
        for m, (x, b) in sp.items():
            pred = C3["bracket_a"][m] * x ** C3["bracket_q"]
            for thr in (0.0, C3["regression_min_abs_b_pct"], 1.0):
                sel = np.abs(b) >= max(thr, 1e-9)
                rt = pred[sel] / np.abs(b[sel])
                pr.append(dict(mesh=m, min_abs_b=thr, n=int(sel.sum()), ratio_median=float(np.median(rt)),
                               ratio_q25=float(np.percentile(rt, 25)), ratio_q75=float(np.percentile(rt, 75))))
        T("T3_bracket_coef_prediction", pd.DataFrame(pr))
        # regression (descriptive)
        g = []
        s = main_df[(main_df.variant == "base") & (main_df.rep == 0) & (main_df.status == "Done")]
        piv = s.pivot_table(index=["set", "dp"], columns="mesh", values="stress", aggfunc="first")
        geo = s.drop_duplicates(["set", "dp"]).set_index(["set", "dp"])
        for m in ["ORD1", "ORDhalf"]:
            ok = piv[[m, "REF2"]].dropna().index
            hf = s[s.mesh == m].set_index(["set", "dp"]).loc[ok]
            b = 100 * np.log(piv.loc[ok, m] / piv.loc[ok, "REF2"])
            g.append(pd.DataFrame(dict(mesh=m, b=b.values, r=geo.loc[ok, "r"].values, D=geo.loc[ok, "D"].values,
                                       k=geo.loc[ok, "k"].values, hf=hf.hf.values, hg=hf.hg.values)))
        g = pd.concat(g, ignore_index=True)
        T("T3_points", g)
        sel = g[np.abs(g.b) >= C3["regression_min_abs_b_pct"]]
        names = ["const", "ln(hf/r)", "ln(hg/r)", "ln(D/d)", "k"]
        X = np.c_[np.ones(len(sel)), np.log(sel.hf / sel.r), np.log(sel.hg / sel.r), np.log(sel.D / 20.0), sel.k]
        beta, lo, hi = ols_boot(X, np.log(np.abs(sel.b.values)), C3["boot"], C3["seed"])
        reg = [dict(model="pooled", n=len(sel), term=n_, coef=b_, lo90=l_, hi90=h_) for n_, b_, l_, h_ in zip(names, beta, lo, hi)]
        for m in ["ORD1", "ORDhalf"]:
            sm = sel[sel.mesh == m]
            Xm = np.c_[np.ones(len(sm)), np.log(sm.hf / sm.r), np.log(sm.D / 20.0), sm.k]
            bm, lm, hm = ols_boot(Xm, np.log(np.abs(sm.b.values)), C3["boot"], C3["seed"])
            reg += [dict(model=m, n=len(sm), term=n_, coef=b_, lo90=l_, hi90=h_)
                    for n_, b_, l_, h_ in zip(["const", "ln(hf/r)", "ln(D/d)", "k"], bm, lm, hm)]
        T("T3_regression", pd.DataFrame(reg))
        V.append(("迁移", "探索性3-形状", "轴 ORD-1、ORD-½（共用 q，同 H0c 方法）", "和支架 q = 1.65、a_m 23.7 / 13.7 比较（不判定）",
                  "轴 q = %.2f，a_ORD1 = %.1f，a_ORD½ = %.1f（比值 %.2f）；支架同法重算 q = %.2f，a = %.1f / %.1f（比值 %.2f）" % (
                      q_s, a_s["ORD1"], a_s["ORDhalf"], a_s["ORD1"] / a_s["ORDhalf"], q_b3, a_b3["ORD1"], a_b3["ORDhalf"],
                      a_b3["ORD1"] / a_b3["ORDhalf"]), "探索性，不判定"))
        p5 = pd.DataFrame(pr); p5 = p5[p5.min_abs_b == C3["regression_min_abs_b_pct"]]
        V.append(("迁移", "探索性3-用支架系数预测/实测", "|b| ≥ %.1f%% 的点" % C3["regression_min_abs_b_pct"], "只报告",
                  "；".join("%s 中位 %.2f（四分位 %.2f–%.2f，n = %d）" % (r.mesh, r.ratio_median, r.ratio_q25, r.ratio_q75, r.n) for _, r in p5.iterrows()),
                  "探索性，不判定"))
        rr = pd.DataFrame(reg); rr = rr[rr.model == "pooled"]
        V.append(("迁移", "探索性3-回归 ln|b|", "合并两套网格，|b| ≥ %.1f%%，n = %d" % (C3["regression_min_abs_b_pct"], len(sel)), "只报告",
                  "；".join("%s %.2f [%.2f, %.2f]" % (r.term, r.coef, r.lo90, r.hi90) for _, r in rr.iterrows() if r.term != "const"),
                  "探索性，不判定"))
    guard("exploratory 3", do_e3)

    def write(name, title, sections):
        with open(os.path.join(a.out, name), "w") as f:
            f.write("# %s\n\n" % title)
            f.write("数据：%s；配置哈希 %s；任务 %d/%d 完成（缺 %d，未完成 %d）；npz 镜像复核 %d 行，最大差 %.1e\n\n" % (
                a.root, ",".join(sorted(df.config_hash.dropna().unique())), comp["found"] - len(comp["not_done"]),
                comp["expected"], len(comp["missing"]), len(comp["not_done"]), npzc["checked"], npzc["worst"]))
            if a.quick:
                f.write("**quick 设置（只用于测试，不是正式结果）**\n\n")
            f.write("| 部分 | 预期 | 用的数据 | 判据 | 实测 | 判定 |\n|---|---|---|---|---|---|\n")
            for v in V:
                if v[0] in sections:
                    f.write("| %s |\n" % " | ".join(str(x).replace("|", "/") for x in v))
            if errors:
                f.write("\n**出错的步骤：%s（见 errors.log）**\n" % ", ".join(errors))
            f.write("\n耗时 %.0f 秒。表格在 tables/。\n\n```\n%s\n```\n" % (time.time() - t0, "\n".join(LOGL[-40:])))
    write("report_transfer.md", "轴的迁移检验（实验设计 7.4）", ("迁移",))
    pd.DataFrame(V, columns=["part", "H", "data", "expected", "observed", "verdict"]).to_csv(os.path.join(a.out, "tables", "verdicts_transfer.csv"), index=False)
    log("transfer report written %.0fs" % (time.time() - t0))
    if a.part == "transfer":
        open(os.path.join(a.out, "log.txt"), "w").write("\n".join(LOGL)); sys.exit(2 if errors else 0)

    # ================= 7e: H1 (stress + rotation), H2, Holm 8, H4
    def do_h1():
        n0 = len(ctx.verdicts)
        b, p = A.run_h1(ctx)
        for v in ctx.verdicts[n0:]:
            V.append(("7e", v["H"], v["data"], v["expected"], v["observed"], v["verdict"]))
        return b
    beffs = guard("H1", do_h1, {})

    def do_h2():
        n0 = len(ctx.verdicts)
        A.run_h2(ctx, beffs)
        for v in ctx.verdicts[n0:]:
            V.append(("7e", v["H"], v["data"], v["expected"], v["observed"], v["verdict"]))
        sc = pd.read_csv(os.path.join(a.out, "tables", "H2_confirmatory.csv"))
        bc = pd.read_csv(os.path.join(a.bracket, PS["holm"]["bracket_table"]))
        fam = pd.concat([bc.assign(part="bracket"), sc.assign(part="shaft")], ignore_index=True)
        if len(fam) != PS["holm"]["m"]:
            log("NOTE: Holm family has %d comparisons, planned %d" % (len(fam), PS["holm"]["m"]))
        fam["p_holm8"] = St.holm(fam.p.values)
        # Bonferroni 98.75 % intervals for the shaft's comparisons (appendix 2f), same bootstrap code path
        P = ctx.plan; Aa = P["al"]
        lo_q = (1 - PS["holm"]["bonferroni_ci"]) / 2 * 100
        ci = []
        for _, r in sc.iterrows():
            res = ctx.cached("al_%s_%s" % (r.out, r.train_mesh), lambda: (_ for _ in ()).throw(RuntimeError("AL cache missing")))
            mesh = r.train_mesh
            b = A.pair(ctx, "test", "ORD1" if mesh == P["ref_mesh"] else mesh, r.out)
            zRt = b[2]
            E = lambda meth: np.array([(x["preds"][int(r.n)] - zRt) ** 2 for x in res if x["method"] == meth and x["gp"] == r.gp])
            Es, Er = E(r.method), E("random")
            rng = np.random.default_rng(1); Bn = P["bootstrap"]; R_, N_ = Es.shape
            def stat(ri, ti):
                return float(np.mean(np.log(np.sqrt(Es[np.ix_(ri, ti)].mean(1)) / np.sqrt(Er[np.ix_(ri, ti)].mean(1)))))
            bs = np.empty(Bn)
            for i in range(Bn):
                bs[i] = stat(rng.integers(0, R_, R_), rng.integers(0, N_, N_))
            lo95, hi95 = np.percentile(bs, [2.5, 97.5]); lo, hi = np.percentile(bs, [lo_q, 100 - lo_q])
            same = abs(math.exp(lo95) - 1 - r.ci95_lo) < 1e-12 and abs(math.exp(hi95) - 1 - r.ci95_hi) < 1e-12
            ci.append(dict(out=r.out, train_mesh=mesh, ci9875_lo=math.exp(lo) - 1, ci9875_hi=math.exp(hi) - 1,
                           ci95_reproduced=bool(same)))
        fam = fam.merge(pd.DataFrame(ci), on=["out", "train_mesh"], how="left") if ci else fam
        T("Holm8_confirmatory", fam)
        for _, r in fam[fam.part == "shaft"].iterrows():
            V.append(("7e", "H2-轴确认性-%s-%s" % (r.out, r.train_mesh), "插值 GP、n = 100、MEPE 对随机", "Holm（8 个比较）",
                      "收益 %+.1f%% [%+.1f, %+.1f]；p = %.4f，p_holm8 = %.4f；98.75%% 区间 [%+.1f, %+.1f]%%（95%% 区间复现：%s）" % (
                          100 * r.benefit_true, 100 * r.ci95_lo, 100 * r.ci95_hi, r.p, r.p_holm8,
                          100 * r.get("ci9875_lo", float("nan")), 100 * r.get("ci9875_hi", float("nan")), r.get("ci95_reproduced")),
                      "显著" if r.p_holm8 < P["alpha"] else "不显著"))
        V.append(("7e", "Holm-8-支架重算", "支架 6 个确认性比较", "按 8 个比较重新校正（7.3 补记）",
                  "；".join("%s-%s p_holm8 = %.4f" % (r.out, r.train_mesh, r.p_holm8) for _, r in fam[fam.part == "bracket"].iterrows()), "—"))
    guard("H2 + Holm", do_h2)

    def do_h4():
        s4 = df[(df.set == PS["half_full"]["set"]) & (df.status == "Done")]
        hf = {}
        rows = []
        for q in ["stress", "deform"]:
            dd, vv = [], []
            for dp, g in s4.groupby("dp"):
                h = np.log(g[g.mesh == "REF2"][q].astype(float).values); fu = np.log(g[g.mesh == "REF2_full"][q].astype(float).values)
                if len(h) < 2 or len(fu) < 2:
                    continue
                dbar = 100 * (h.mean() - fu.mean()); v = (100 * h).var(ddof=1) / len(h) + (100 * fu).var(ddof=1) / len(fu)
                dd.append(dbar); vv.append(v)
                rows.append(dict(quantity=q, dp=dp, n_half=len(h), n_full=len(fu), dbar_pct=dbar, v=v))
            dd, vv = np.array(dd), np.array(vv)
            hf[q] = dict(HF=float(np.sqrt(max(np.mean(dd ** 2) - np.mean(vv), 0.0))) if len(dd) else float("nan"),
                         HF_cons=float(np.sqrt(np.mean(dd ** 2))) if len(dd) else float("nan"), n_points=len(dd))
        T("H4_halffull_points", pd.DataFrame(rows))
        T("H4_halffull", pd.DataFrame([dict(quantity=q, **v) for q, v in hf.items()]))
        b4 = df[(df.set == "budget12")].copy(); b4["set"] = "refstudy24"; b4["t"] = b4["D"]
        b4 = Dm.normalize(b4)
        res = {}
        for q in ["stress", "deform"]:
            for ver in ["HF", "HF_cons"]:
                o = os.path.join(a.out, "h4_%s_%s" % (q, ver))
                c4 = A.Ctx(b4, plan, o, a.jobs, {"half_full_rms": hf[q][ver]})
                r4 = A.run_h4(c4, beffs)
                res[(q, ver)] = r4["budget"].get(q)
        rr = []
        for (q, ver), bud in res.items():
            if bud is None:
                continue
            for m in plan["H4"]["ratio_meshes"]:
                be = beffs.get((q, m), {}).get("B_eff", float("nan"))
                rr.append(dict(quantity=q, version=ver, mesh=m, ref_err=bud["rms"], ref_err_upper90=bud["upper90"],
                               B_eff=be, ratio=bud["rms"] / be if be else float("nan"),
                               ratio_upper90=bud["upper90"] / be if be else float("nan")))
        rr = pd.DataFrame(rr); T("H4_shaft", rr)
        H = plan["H4"]; m = rr[rr.version == "HF"]
        if len(m):
            okA = bool((m.drop_duplicates("quantity").ref_err <= H["rms_max_pct"]).all())
            V.append(("7e", "H4a-轴", "误差预算 12 点（S3）+ 半/全 3 点（S4），外推修正、扣噪声、并入半/全差",
                      "参考网格系统误差 RMS ≤ %.1f%%" % H["rms_max_pct"],
                      "；".join("%s %.2f%%（90%% 上界 %.2f%%；半/全 HF %.2f%%、保守 %.2f%%）" % (
                          r.quantity, r.ref_err, r.ref_err_upper90, hf[r.quantity]["HF"], hf[r.quantity]["HF_cons"])
                          for _, r in m.drop_duplicates("quantity").iterrows()), "成立" if okA else "不成立"))
            okB = bool((m.ratio <= H["ratio_max"]).all())
            lim = m[(m.quantity == "stress") & (m.ratio > H["ratio_max"])]
            for _, r in lim.iterrows():           # design 7.4: results reported, with the same qualification
                V.append(("迁移", "限定-" + r.mesh, "H4b 应力比值 %.2f > 1/3" % r.ratio, "7.4 节最后一条",
                          "%s 受参考网格精度限制：迁移检验结果照报，但加限定" % r.mesh, "限定"))
            V.append(("7e", "H4b-轴", "参考网格误差 / 各普通网格 B_eff", "≤ 1/3（> 1/3 的网格标\"受参考网格精度限制\"，迁移检验照报加限定）",
                      "；".join("%s-%s %.2f（上界 %.2f）" % (r.quantity, r.mesh, r.ratio, r.ratio_upper90) for _, r in m.iterrows()),
                      "成立" if okB else "不成立"))
    guard("H4", do_h4)
    pd.DataFrame(V, columns=["part", "H", "data", "expected", "observed", "verdict"]).to_csv(os.path.join(a.out, "tables", "verdicts_all.csv"), index=False)
    write("report.md", "轴的预定分析（迁移检验 7.4 + 7e）", ("迁移", "7e"))
    open(os.path.join(a.out, "log.txt"), "w").write("\n".join(LOGL))
    log("all done %.0fs" % (time.time() - t0))
    sys.exit(2 if errors else 0)


if __name__ == "__main__":
    main()
