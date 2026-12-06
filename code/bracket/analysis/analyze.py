"""analyze.py - the pre-registered analysis of design v2.1 (section 7), frozen as code before the full run.

  python3 analyze.py --source full --root ../results --out OUTDIR [--quick] [--jobs 4]
  python3 analyze.py --source rehearsal --out OUTDIR --quick     (old ANSYS data + cloud pilot/pre-run data)

Writes OUTDIR/tables/*.csv and OUTDIR/report.md (every hypothesis H0-H7 with: data used, expected, observed,
verdict). Heavy steps are cached in OUTDIR/cache (keyed by data + plan hash).
"""
import os, traceback, inspect, sys, json, argparse, hashlib, pickle, math, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
from joblib import Parallel, delayed
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import data as Dm, models as Mo, stats as St

LOG = []


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def deep_update(d, u):
    for k, v in u.items():
        if isinstance(v, dict) and isinstance(d.get(k), dict):
            deep_update(d[k], v)
        else:
            d[k] = v
    return d


class Ctx:
    def __init__(self, df, plan, out, jobs, extra):
        self.df, self.plan, self.out, self.jobs, self.extra = df, plan, out, jobs, extra
        os.makedirs(os.path.join(out, "tables"), exist_ok=True); os.makedirs(os.path.join(out, "cache"), exist_ok=True)
        self.dhash = hashlib.sha256(pd.util.hash_pandas_object(df.fillna(-1).astype(str), index=False).values.tobytes()
                                    + json.dumps(plan, sort_keys=True).encode()).hexdigest()[:12]
        self.verdicts = []
        self.notes = []          # v26: skipped analyses ("点数不够，跳过") and errors, listed in the report
        self.n_errors = 0

    def table(self, name, df):
        df.to_csv(os.path.join(self.out, "tables", name + ".csv"), index=False)

    def cached(self, name, fn):
        p = os.path.join(self.out, "cache", "%s_%s.pkl" % (name, self.dhash))
        if os.path.exists(p):
            return pickle.load(open(p, "rb"))
        r = fn(); pickle.dump(r, open(p, "wb")); return r

    def note(self, msg):
        self.notes.append(msg); say("NOTE: " + msg)

    def verdict(self, h, data, expected, observed, ok, status=None):
        if ok is not None:
            ok = bool(ok)
        v = status or ("成立" if ok is True else ("不成立" if ok is False else ("探索性，不判定" if "探索" in h else "数据不足")))
        self.verdicts.append(dict(H=h, data=data, expected=expected, observed=observed, verdict=v))
        say("[%s] %s | %s | %s" % (h, v, expected, observed))


def guarded(ctx, name, fn, default=None):
    """v26: run one analysis step; if it raises, record "分析出错（未判定）" for it (traceback in errors.log), continue
    with the next step, and make main() exit with code 2 after the report is written. Missing data is handled inside
    each step ("数据不足"); this only catches genuine errors so they are not silently relabelled."""
    try:
        return fn()
    except Exception as e:
        ctx.n_errors += 1
        tb = traceback.format_exc()
        with open(os.path.join(ctx.out, "errors.log"), "a") as f:
            f.write("=== %s\n%s\n" % (name, tb))
        ctx.verdict(name, "-", "-", "分析出错：%s: %s（见 errors.log）" % (type(e).__name__, str(e)[:200]), None,
                    status="出错（未判定）")
        return default


def pair(ctx, setname, mesh, out):
    """Points of `setname` with both `mesh` and REF2: X (scaled), zO, zR, dp."""
    Xr, Y, dps = Dm.wide(ctx.df, setname, [mesh, ctx.plan["ref_mesh"]], out)
    if mesh not in Y or ctx.plan["ref_mesh"] not in Y:
        return None
    return Dm.scale(Xr), np.log(Y[mesh]), np.log(Y[ctx.plan["ref_mesh"]]), dps, Xr


# ---------------------------------------------------------------- H1: formula with pool-estimated B_eff
def h1_job(kind, Xp, zp, Xt, zOt, zRt, n, rep, Xall, zOall, zRall, n_pool):
    """Random nested training set perm[:n] from the pool. Primary evaluation: the test set. Secondary: every point
    of pool + test that is not in the training set (design v2.2, 7.3 / Q8). Pool predictions are kept for H6."""
    idx = np.random.default_rng(rep).permutation(len(Xp))[:n]
    p_all = Mo.fit_predict(kind, Xp[idx], zp[idx], Xall, seed=rep)
    p = p_all[n_pool:]
    keep = np.ones(len(Xall), bool); keep[idx] = False
    return dict(kind=kind, n=n, rep=rep, e_app=St.rms(p - zOt), e_true=St.rms(p - zRt), pred=p,
                pred_pool=p_all[:n_pool], idx=idx,
                e_app_all=St.rms(p_all[keep] - zOall[keep]), e_true_all=St.rms(p_all[keep] - zRall[keep]))


def beff_for(ctx, out, mesh):
    a = pair(ctx, "pool", mesh, out); b = pair(ctx, "test", mesh, out)
    if a is None or b is None:
        return None
    Xp, zOp, zRp, _, _ = a; Xt, zOt, zRt, _, _ = b
    Xall = np.vstack([Xp, Xt])
    be = dict(ctx.cached("beff_%s_%s" % (out, mesh), lambda: St.beff(Xp, zOp, zRp, Xt)))
    be["B_eff_all"] = ctx.cached("beffall_%s_%s" % (out, mesh), lambda: St.beff(Xp, zOp, zRp, Xall))["B_eff"]
    be["B_alt_c0"] = St.beff_alt(100 * (zOp - zRp), be["sigma_O"])
    be["raw_test_rms"] = St.rms(zOt - zRt)
    return be


def run_h1(ctx, outputs=None, meshes=None, tag=""):
    """tag '' = main outputs (stress, deform); tag '-hole' = hole stress on the meshes admitted by Q5."""
    P = ctx.plan; rows, beffs, preds = [], {}, {}
    for out in (outputs or P["outputs"]):
        for mesh in (meshes or P["ord_meshes"]):
            a = pair(ctx, "pool", mesh, out); b = pair(ctx, "test", mesh, out)
            if a is None or b is None:
                continue
            Xp, zOp, zRp, _, _ = a; Xt, zOt, zRt, dpt, Xraw = b
            Xall, zOall, zRall = np.vstack([Xp, Xt]), np.r_[zOp, zOt], np.r_[zRp, zRt]
            be = beff_for(ctx, out, mesh)
            beffs[(out, mesh)] = be
            jobs = [(k, n, rep) for k in P["surrogates"] for n in P["n_random"] for rep in range(P["reps"])]
            res = ctx.cached("h1v22_%s_%s" % (out, mesh), lambda: Parallel(n_jobs=ctx.jobs)(
                delayed(h1_job)(k, Xp, zOp, Xt, zOt, zRt, n, rep, Xall, zOall, zRall, len(Xp)) for k, n, rep in jobs))
            for r in res:
                pred = math.sqrt(r["e_app"] ** 2 + be["B_eff"] ** 2)
                cross = r["e_true"] ** 2 - r["e_app"] ** 2 - be["B_eff"] ** 2
                rows.append(dict(out=out, mesh=mesh, kind=r["kind"], n=r["n"], rep=r["rep"], e_app=r["e_app"],
                                 e_true=r["e_true"], B_eff=be["B_eff"], pred=pred, rel_err=pred / r["e_true"] - 1,
                                 x=be["B_eff"] / r["e_app"],
                                 cross_over_B2=cross / max(be["B_eff2"], 1e-12),
                                 cross_over_true2=cross / max(r["e_true"] ** 2, 1e-12),
                                 excess=r["e_true"] ** 2 - r["e_app"] ** 2,
                                 e_app_all=r["e_app_all"], e_true_all=r["e_true_all"],
                                 rel_err_all=math.sqrt(r["e_app_all"] ** 2 + be["B_eff_all"] ** 2) / r["e_true_all"] - 1))
                preds[(out, mesh, r["kind"], r["n"], r["rep"])] = dict(test=r["pred"], pool=r["pred_pool"], idx=r["idx"])
    df = pd.DataFrame(rows)
    ctx.table("H1_runs" + tag, df)
    ctx.table("Beff" + tag, pd.DataFrame([dict(out=o, mesh=m, **v) for (o, m), v in beffs.items()]))
    if not len(df):
        ctx.verdict("H1" + tag, "-", "-", "no ORD/REF2 pairs", None); return beffs, preds
    g = df.groupby(["out", "mesh", "kind", "n"]).median(numeric_only=True).reset_index()
    ctx.table("H1_summary" + tag, g)
    H = ctx.plan["H1"]
    gm = g[g.kind.isin(["GPint", "GPnug", "MLP"])]
    ga = gm[gm.x >= H["cross_judge_min_x"]]
    ok_a = bool((ga.cross_over_B2.abs() < H["cross_max"]).all()) if len(ga) else None
    small = gm[gm.x < H["cross_judge_min_x"]]
    ctx.verdict("H1a" + tag, "GP、MLP 中 x ≥ %.1f 的组合（%d 个；x 更小的 %d 个只报告）" % (H["cross_judge_min_x"], len(ga), len(small)),
                "|交叉项|/B_eff² < %.1f" % H["cross_max"],
                ("最大 %.2f；通过 %d/%d" % (ga.cross_over_B2.abs().max(), (ga.cross_over_B2.abs() < H["cross_max"]).sum(), len(ga))
                 if len(ga) else "没有 x ≥ 0.5 的组合")
                + ("；x < %.1f 的组合 |交叉项|/真实误差² 最大 %.2f" % (H["cross_judge_min_x"], small.cross_over_true2.abs().max()) if len(small) else ""),
                ok_a)
    inx = g[(g.x >= H["x_range"][0]) & (g.x <= H["x_range"][1]) & g.kind.isin(["GPint", "GPnug", "MLP"])]
    ok_b = bool((inx.rel_err.abs() <= H["tol"]).all()) if len(inx) else None
    ctx.verdict("H1b" + tag, "x ∈ [0.5, 2] 的 GP/MLP 组合（%d 个）" % len(inx), "公式预测真实误差在 ±10% 内",
                ("最大偏差 %+.1f%%" % (100 * inx.rel_err.abs().max())) if len(inx) else "没有落在区间内的组合", ok_b)
    gg = g[g.kind.isin(["GPint", "GPnug", "MLP"])]
    B2 = gg.B_eff ** 2
    slope = float((gg.excess * B2).sum() / (B2 ** 2).sum()) if len(gg) else float("nan")
    ctx.verdict("H1c" + tag, "GP/MLP 全部组合，过原点回归", "超出量 vs B_eff² 斜率 ∈ [0.9, 1.1]", "斜率 %.3f" % slope,
                bool(H["slope"][0] <= slope <= H["slope"][1]))
    rf = g[g.kind == "RF"]
    if len(rf):
        med = float(rf.rel_err.median())
        ctx.verdict("H1d" + tag, "随机森林全部组合的中位数", "零交叉项公式低估 15–25%", "相对偏差中位数 %+.1f%%（范围 %+.1f%% 到 %+.1f%%）"
                    % (100 * med, 100 * rf.rel_err.min(), 100 * rf.rel_err.max()),
                    bool(-H["rf_under"][1] <= med <= -H["rf_under"][0]))
    else:  # v26: say so instead of omitting the line
        ctx.verdict("H1d" + tag, "-", "零交叉项公式低估 15–25%", "没有随机森林的结果", None)
    return beffs, preds


# ---------------------------------------------------------------- H2: active learning benefit vs formula
def al_job(method, gp, Xp, zp, Xt, rep, n0, cps):
    p, idx = Mo.al_run(method, Xp, zp, Xt, seed=rep, n0=n0, checkpoints=tuple(cps), noise=(gp == "GPnug"))
    return dict(method=method, gp=gp, rep=rep, preds=p)


def run_h2(ctx, beffs):
    P = ctx.plan; A = P["al"]; R = P["reps"]; rows, conf = [], []
    for out in P["outputs"]:
        for mesh in A["meshes"]:
            if mesh == P["ref_mesh"]:
                b = pair(ctx, "test", "ORD1", out); a = pair(ctx, "pool", "ORD1", out)
                if a is None or b is None:
                    continue
                Xp, zp, Xt, zOt, zRt = a[0], a[2], b[0], b[2], b[2]     # REF2-trained: apparent = true
                B = 0.0
            else:
                a = pair(ctx, "pool", mesh, out); b = pair(ctx, "test", mesh, out)
                if a is None or b is None:
                    continue
                Xp, zp, Xt, zOt, zRt = a[0], a[1], b[0], b[1], b[2]
                B = beffs.get((out, mesh), {}).get("B_eff", float("nan"))
            need = max(max(A["checkpoints"]), inspect.signature(Mo.al_run).parameters["n_max"].default)
            if len(Xp) < need:                          # v26: AL draws up to max(checkpoints) points from the pool
                ctx.note("H2：%s / %s：候选池只有 %d 点，少于主动学习需要的 %d 点，跳过" % (out, mesh, len(Xp), need))
                continue
            gps = A["gp_types"] if out == "stress" else ["GPint"]
            jl = [(m, g, r) for m in A["methods"] for g in gps for r in range(R)]
            res = ctx.cached("al_%s_%s" % (out, mesh), lambda: Parallel(n_jobs=ctx.jobs)(
                delayed(al_job)(m, g, Xp, zp, Xt, r, A["n0"], A["checkpoints"]) for m, g, r in jl))
            for g in gps:
                for n in A["checkpoints"]:
                    def E(method, target):
                        return np.array([(r["preds"][n] - target) ** 2 for r in res if r["method"] == method and r["gp"] == g])
                    Er_t, Er_a = E("random", zRt), E("random", zOt)
                    for method in A["methods"]:
                        if method == "random":
                            continue
                        Es_t, Es_a = E(method, zRt), E(method, zOt)
                        s, lo, hi, lo90, hi90, p = St.two_level_bootstrap(Es_t, Er_t, B=P["bootstrap"], seed=1)
                        app_s = np.sqrt(Es_a.mean(1)) * 100; app_r = np.sqrt(Er_a.mean(1)) * 100
                        pred_stat = float(np.mean(np.log(np.sqrt(app_s ** 2 + B ** 2) / np.sqrt(app_r ** 2 + B ** 2))))
                        app_stat = float(np.mean(np.log(app_s / app_r)))
                        row = dict(out=out, train_mesh=mesh, gp=g, n=n, method=method, B_eff=B,
                                   benefit_true=math.exp(s) - 1, ci95_lo=math.exp(lo) - 1, ci95_hi=math.exp(hi) - 1,
                                   benefit_apparent=math.exp(app_stat) - 1, benefit_pred=math.exp(pred_stat) - 1, p=p)
                        rows.append(row)
                        if g == "GPint" and n == A["primary_n"] and [out, mesh, method] in P["confirmatory"]:
                            conf.append(row)
    df = pd.DataFrame(rows); ctx.table("H2_al", df)
    if not len(df):
        ctx.verdict("H2", "-", "-", "no data", None); return
    if conf:
        c = pd.DataFrame(conf); c["p_holm"] = St.holm(c.p.values); ctx.table("H2_confirmatory", c)
        say(c[["out", "train_mesh", "method", "benefit_true", "ci95_lo", "ci95_hi", "p", "p_holm"]].to_string())
    prim = df[(df.gp == "GPint") & (df.n == P["al"]["primary_n"]) & (df.train_mesh != P["ref_mesh"])]
    if len(prim):
        d = 100 * (prim.benefit_true - prim.benefit_pred).abs()
        ctx.verdict("H2a", "插值 GP、n = %d、ORD 训练，全部策略" % P["al"]["primary_n"], "实测收益与公式预测相差 ≤ %.0f 个百分点" % P["H2"]["tol_pp"],
                    "最大相差 %.1f 个百分点（%d 个比较）" % (d.max(), len(d)), bool((d <= P["H2"]["tol_pp"]).all()))
    else:  # v26: say so instead of omitting the line
        ctx.verdict("H2a", "-", "实测收益与公式预测相差 ≤ %.0f 个百分点" % P["H2"]["tol_pp"], "没有 n = %d 的插值 GP 结果" % P["al"]["primary_n"], None)
    pm = df[(df.gp == "GPint") & (df.n == P["al"]["primary_n"]) & (df.method == "mepe")]
    for out in P["outputs"]:
        s = pm[pm.out == out].set_index("train_mesh").benefit_true
        order = [m for m in P["H2"]["order"] if m in s.index]
        if len(order) >= 2:
            vals = [s[m] for m in order]
            ok = all(vals[i] <= vals[i + 1] for i in range(len(vals) - 1))
            ctx.verdict("H2b-" + out, "MEPE、插值 GP、n = %d" % P["al"]["primary_n"], "收益（越负越大）按 %s 递减" % " > ".join(order),
                        ", ".join("%s %+.1f%%" % (m, 100 * v) for m, v in zip(order, vals)), ok)
        else:  # v26: say so instead of omitting the line
            ctx.verdict("H2b-" + out, "-", "收益按网格精度递减", "少于两套网格有 MEPE 结果", None)


# ---------------------------------------------------------------- H3: control case
def run_h3(ctx):
    ca = ctx.extra.get("control_A"); cb = ctx.df[ctx.df.set == "control_B"] if "set" in ctx.df else pd.DataFrame()
    rows = []
    if ca is not None:
        for mesh in ["ORD1", "REF2"]:
            s = ca[(ca.mesh == mesh) & (ca.set == "pool")]
            X = np.c_[(s.theta_deg + 60) / 120, (s.phi_deg + 30) / 60]
            g = St.fit_noise_gp(X, np.log(s.vm_fil_avg.values))
            rows.append(dict(case="A_fixed_mesh", mesh=mesh, n=len(s), noise_pct=100 * St.noise_sd(g)))
        tr = ca[(ca.mesh == "ORD1") & (ca.set == "pool")]; te_o = ca[(ca.mesh == "ORD1") & (ca.set == "test")]
        te_r = ca[(ca.mesh == "REF2") & (ca.set == "test")]
        X = lambda s: np.c_[(s.theta_deg + 60) / 120, (s.phi_deg + 30) / 60]
        gp = Mo.GP(2, noise=True).fit(X(tr), np.log(tr.vm_fil_avg.values))
        p = gp.predict(X(te_o))
        rows.append(dict(case="A_same_mesh_validation", mesh="ORD1", e_app=St.rms(p - np.log(te_o.vm_fil_avg.values)),
                         e_true=St.rms(p - np.log(te_r.vm_fil_avg.values))))
    if len(cb) and ctx.extra.get("control_B_ref") is not None:
        rb = ctx.extra["control_B_ref"].copy(); cb = cb.copy()
        for d_ in (rb, cb):
            d_["th"], d_["ph"] = d_.theta_deg.astype(float).round(2), d_.phi_deg.astype(float).round(2)
        s = cb.merge(rb[["th", "ph", "vm_fil_avg"]], on=["th", "ph"], suffixes=("", "_ref"))
        X = np.c_[(s.theta_deg + 60) / 120, (s.phi_deg + 30) / 60]
        g = St.fit_noise_gp(X, np.log(s.stress.values))
        rows.append(dict(case="B_remeshed", mesh="ORD1", n=len(s), noise_pct=100 * St.noise_sd(g)))
        k = int(0.8 * len(s)); gp = Mo.GP(2, noise=True).fit(X[:k], np.log(s.stress.values[:k])); p = gp.predict(X[k:])
        rows.append(dict(case="B_same_mesh_validation", mesh="ORD1", e_app=St.rms(p - np.log(s.stress.values[k:])),
                         e_true=St.rms(p - np.log(s.vm_fil_avg.values[k:]))))
    df = pd.DataFrame(rows); ctx.table("H3_control", df)
    if not len(df):
        ctx.verdict("H3", "-", "-", "no control data", None); return
    a = df[df.case == "A_fixed_mesh"]
    if len(a):
        ctx.verdict("H3a", "对照 A（固定网格）", "噪声项 < %.2f%%" % ctx.plan["H3"]["fixed_noise_max_pct"],
                    ", ".join("%s %.4f%%" % (m, v) for m, v in zip(a.mesh, a.noise_pct)),
                    bool((a.noise_pct < ctx.plan["H3"]["fixed_noise_max_pct"]).all()))
    else:  # v26: say so instead of omitting the line
        ctx.verdict("H3a", "-", "噪声项 < %.2f%%" % ctx.plan["H3"]["fixed_noise_max_pct"], "没有对照 A 数据", None)
    v = df[df.case.str.endswith("same_mesh_validation")]
    if not len(v):  # v26: say so instead of omitting the line
        ctx.verdict("H3c", "-", "表面误差 < 真实误差（偏差被藏住）", "没有对照的同网格验证数据", None)
    for _, r in v.iterrows():
        ctx.verdict("H3c-" + r.case[0], "对照 %s 同网格验证" % r.case[0], "表面误差 < 真实误差（偏差被藏住）",
                    "表面 %.2f%%，真实 %.2f%%" % (r.e_app, r.e_true), bool(r.e_app < r.e_true))
    b = df[df.case == "B_remeshed"]
    if len(b):
        rn = ctx.extra.get("remesh_noise_ref")
        ctx.verdict("H3b", "对照 B（每点重划）", "噪声项 ≈ 实测重划噪声（%s）" % ("%.2f%%" % rn if rn else "待第四节数据"),
                    "%.3f%%" % b.noise_pct.iloc[0], (bool(0.5 * rn <= b.noise_pct.iloc[0] <= 2 * rn) if rn else None))
    else:  # v26: say so instead of omitting the line
        ctx.verdict("H3b", "-", "噪声项 ≈ 实测重划噪声", "没有对照 B 数据", None)


# ---------------------------------------------------------------- H4: REF2 error budget (design v2.2, 3.3)
def _budget(st_pts, q, H, half_full, rng=None):
    """Design-space RMS of the REF2 systematic error for quantity q from per-point extrapolated changes.
    Per stratum and direction: sys^2 = max(mean^2 - SE^2, 0) (noise correction); directions added in quadrature
    (no cancellation); strata weighted by their share of the design space; half/full-model difference added."""
    tot, wsum, rows = 0.0, 0.0, []
    for (rb, tb), g in st_pts.groupby(["rb", "tb"]):
        if rng is not None:                          # bootstrap: resample points within the stratum
            g = g.iloc[rng.integers(0, len(g), len(g))]
        e2 = 0.0; row = dict(rb=rb, tb=tb, n=len(g), w=g.w.iloc[0])
        for v in ["filA", "globB"]:
            c = "e_%s_%s" % (v, q)
            x = g[c].dropna().values
            if not len(x):
                continue
            m = float(np.mean(x)); se = float(np.std(x, ddof=1) / np.sqrt(len(x))) if len(x) > 1 else 0.0
            sys2 = max(m * m - se * se, 0.0) if H.get("noise_correct", True) else m * m
            row.update({"mean_" + v: m, "se_" + v: se, "sys_" + v: math.sqrt(sys2)}); e2 += sys2
        row["err"] = math.sqrt(e2); rows.append(row)
        tot += g.w.iloc[0] * e2; wsum += g.w.iloc[0]
    rms = math.sqrt(tot / wsum + half_full ** 2) if wsum > 0 else float("nan")
    return rms, pd.DataFrame(rows)


def run_h4(ctx, beffs):
    H = ctx.plan["H4"]; df = ctx.df
    s = df[(df.set == "refstudy24") & (df.mesh == "REF2") & (df.status == "Done")]
    res = dict(budget={}, hole_meshes=[])
    if not len(s):
        ctx.verdict("H4", "-", "-", "no REF2 refinement data", None); return res
    p = H.get("richardson_p", 2)
    rows = []
    for dp, g in s.groupby("dp"):
        r = dict(dp=dp, t=g.t.iloc[0], r=g.r.iloc[0], n_reps=int(g.rep.nunique()))
        rho = {"filA": 2.0 if r["r"] < 2.55 else math.sqrt(2), "globB": math.sqrt(2)}
        for q in ["stress", "deform", "hole"]:
            if g[q].isna().all():
                continue
            m = g.groupby("variant")[q].apply(lambda v: np.exp(np.mean(np.log(v.astype(float)))))
            if "base" not in m:
                continue
            for v in ["filA", "globB"]:
                if v in m:
                    d = 100 * math.log(m[v] / m["base"])                 # change on refinement (%)
                    f = 1.0 / (1.0 - rho[v] ** (-p))                     # Richardson: rho=2 -> 4/3, rho=sqrt2 -> 2
                    r["d_%s_%s" % (v, q)] = d; r["e_%s_%s" % (v, q)] = f * d
                    r["gci_%s_%s" % (v, q)] = 3 * abs(d) / (rho[v] ** p - 1)
        rows.append(r)
    pt = pd.DataFrame(rows)
    pt["rb"] = np.digitize(pt.r, H["r_bins"]) - 1; pt["tb"] = np.digitize(pt.t, H["t_bins"]) - 1
    wr = np.diff(H["r_bins"]) / np.ptp(H["r_bins"]); wt = np.diff(H["t_bins"]) / np.ptp(H["t_bins"])
    pt["w"] = [wr[a] * wt[b] for a, b in zip(pt.rb, pt.tb)]
    ctx.table("H4_points", pt)
    half_full = ctx.extra.get("half_full_rms", 0.0)
    nstrata = pt.groupby(["rb", "tb"]).ngroups
    brng = np.random.default_rng(7); B = H.get("boot", 2000)
    for q in ["stress", "deform", "hole"]:
        if ("e_filA_" + q) not in pt and ("e_globB_" + q) not in pt:
            continue
        est, strata = _budget(pt, q, H, half_full)
        boots = [_budget(pt, q, H, half_full, brng)[0] for _ in range(B)]
        up = float(np.nanpercentile(boots, 100 * H.get("upper_q", 0.9)))
        strata["quantity"] = q; ctx.table("H4_strata_" + q, strata)
        res["budget"][q] = dict(rms=est, upper90=up)
    say("H4 budget:", res["budget"], "strata:", nstrata, "(full design: 6)")
    main = {k: v for k, v in res["budget"].items() if k in ("stress", "deform")}
    ok = all(v["rms"] <= H["rms_max_pct"] for v in main.values())
    ctx.verdict("H4a", "REF2 加密子集（%d 个点，%d 层；外推修正 ×4/3 或 ×2，扣噪声）" % (len(pt), nstrata),
                "REF2 系统误差设计空间 RMS ≤ %.1f%%" % H["rms_max_pct"],
                ", ".join("%s %.2f%%（90%% 上界 %.2f%%）" % (k, v["rms"], v["upper90"]) for k, v in res["budget"].items()),
                ok if nstrata >= 6 else None)          # incomplete strata: not a design-space RMS -> no verdict
    rr = []
    for o in ["stress", "deform", "hole"]:
        if o not in res["budget"]:
            continue
        for mesh in ctx.plan["ord_meshes"]:
            b = beffs.get((o, mesh)) or (beff_for(ctx, o, mesh) if o == "hole" else None)
            if not b:
                continue
            e = res["budget"][o]
            rr.append(dict(out=o, mesh=mesh, ref2_err=e["rms"], ref2_err_upper90=e["upper90"], B_eff=b["B_eff"],
                           ratio=e["rms"] / max(b["B_eff"], 1e-9), ratio_upper90=e["upper90"] / max(b["B_eff"], 1e-9),
                           judged=mesh in ctx.plan["H4"]["ratio_meshes"]))
    rr = pd.DataFrame(rr); ctx.table("H4_ratio", rr)
    j = rr[rr.judged & rr.out.isin(["stress", "deform"])] if len(rr) else rr
    hole = rr[rr.out == "hole"] if len(rr) else rr
    if True:
        if len(j):
            ctx.verdict("H4b", "REF2 误差 / 各普通网格 B_eff", "≤ 1/3（%s；ORD-¼ 只报告）" % ", ".join(H["ratio_meshes"]),
                        ", ".join("%s-%s %.2f" % (a, b, c) for a, b, c in zip(j.out, j.mesh, j.ratio)),
                        bool((j.ratio <= H["ratio_max"]).all()))
        else:  # v26: say so instead of omitting the line
            ctx.verdict("H4b", "REF2 误差 / 各普通网格 B_eff", "≤ 1/3", "没有 B_eff（要候选池数据，阶段 B 之后才有）", None)
        if len(hole):
            res["hole_meshes"] = list(hole[hole.ratio <= ctx.plan["hole"]["ratio_max"]].mesh)
            ctx.verdict("Q5-孔边", "孔边 REF2 误差 / 各网格孔边 B_eff", "≤ 1/3 的网格孔边应力进 H1、H6",
                        ", ".join("%s %.2f" % (m, x) for m, x in zip(hole.mesh, hole.ratio)) + "；进入：" + (",".join(res["hole_meshes"]) or "无"), None)
        else:  # v26: say so instead of omitting the line
            ctx.verdict("Q5-孔边", "-", "≤ 1/3 的网格孔边应力进 H1、H6", "没有孔边 B_eff（要候选池数据）或没有孔边 REF2 误差；孔边应力暂不进 H1、H6", None)
    return res


# ---------------------------------------------------------------- H6: spot-check estimator (design v2.4, 7.1 / H6)
ORD_HG = {"ORD1": 3.0, "ORDhalf": 3.0, "ORDauto": 3.0, "ORDquarter": 3.0}   # global size (mm) if no hg column


def _alloc(k, alloc_high):
    kh = max(2, int(round(alloc_high * k)))
    return kh, max(2, k - kh)


def _spot_draws(rng, k, draws, U_n, ex, v, frac, fpc, app2, alloc_high=0.5):
    """Returns arrays (est, var, dof) for `draws` spot checks (None if there are not enough points: k > population
    for random sampling, or a stratum smaller than the number of points it must supply - v26) of size k from a population of U_n points with
    per-point excess `ex`. v = indicator (None -> simple random sampling; else two strata: the top `frac` of v inside
    the population = high stratum with round(alloc_high*k) points (>= 2), the rest = low stratum (>= 2 points);
    weights = stratum shares). Without replacement; optional finite-population correction; t dof k-1 / k-2."""
    est = np.empty(draws); var = np.empty(draws)
    if v is None:
        if k < 2 or k > U_n:                       # v26: not enough points to draw k without replacement
            return None
        for i in range(draws):
            j = rng.choice(U_n, k, replace=False); x = ex[j]
            est[i] = app2 + x.mean(); var[i] = x.var(ddof=1) / k * ((1 - k / U_n) if fpc else 1.0)
        return est, var, k - 1
    if U_n < 4 or len(v) < 4:                       # v26: two strata of >= 2 points are impossible
        return None
    hi = v >= np.quantile(v, 1 - frac)
    ih, il = np.where(hi)[0], np.where(~hi)[0]
    Nh, Nl = len(ih), len(il); Wh = Nh / U_n; kh, kl = _alloc(k, alloc_high)
    if kh > Nh or kl > Nl:                         # v26: a stratum has fewer points than it must supply
        return None
    for i in range(draws):
        xh = ex[rng.choice(ih, kh, replace=False)]; xl = ex[rng.choice(il, kl, replace=False)]
        est[i] = app2 + Wh * xh.mean() + (1 - Wh) * xl.mean()
        var[i] = (Wh ** 2 * xh.var(ddof=1) / kh * ((1 - kh / Nh) if fpc else 1.0)
                  + (1 - Wh) ** 2 * xl.var(ddof=1) / kl * ((1 - kl / Nl) if fpc else 1.0))
    return est, var, kh + kl - 2


def h6_indicators(ctx, out, mesh, dpp, dpt, Xraw):
    """Stratification indicators on pool + test rows (same order as Xraw). Design v2.4: stress -> hf_over_r and
    unavg_minus_avg; deform -> hg_over_t (global size / t). Indicators that cannot be computed are skipped."""
    H = ctx.plan["H6"]; names = H["indicators"]
    names = names.get(out, names.get("stress", [])) if isinstance(names, dict) else names
    col = lambda c: np.r_[Dm.column(ctx.df, "pool", mesh, c, dpp), Dm.column(ctx.df, "test", mesh, c, dpt)]
    ind = {}
    for nm in names:
        if nm == "hf_over_r":
            hf = col("hf")
            if not np.all(np.isnan(hf)):
                ind[nm] = hf / Xraw[:, 1]
            elif mesh == "ORDauto":      # curvature sizing: 12 elements per 2*pi, capped at the global size
                ind[nm] = np.minimum(2 * np.pi * Xraw[:, 1] / 12, ORD_HG[mesh]) / Xraw[:, 1]
        elif nm == "unavg_minus_avg":
            ua = col("unavg_minus_avg")
            if not np.all(np.isnan(ua)):
                ind[nm] = ua
        elif nm == "hg_over_t":
            hg = col("hg")
            if np.all(np.isnan(hg)) and mesh in ORD_HG:
                hg = np.full(len(Xraw), ORD_HG[mesh])
            if not np.all(np.isnan(hg)):
                ind[nm] = hg / Xraw[:, 0]
        if nm in ind and np.any(np.isnan(ind[nm])):
            say("H6: indicator %s has missing values for %s/%s -> skipped" % (nm, out, mesh)); ind.pop(nm)
    return ind


def run_h6(ctx, preds, outputs=None, meshes=None, tag=""):
    """Design v2.4: evaluation population U = every point not used in this training run (untrained pool points +
    the whole test set). Apparent error, true error and excess all on U; spot checks drawn from U without
    replacement; strata = top `strata_high_fraction` of the indicator inside U, high stratum gets
    round(alloc_high*k) points; weights = stratum shares; finite-population correction; t intervals.
    H6a: stratified designs, k = primary_k, coverage over the combinations (output x mesh x surrogate x indicator):
    median >= median_min and minimum >= min_min. H6b: per (output x indicator), narrowing of the stratified
    interval vs simple random sampling (median > 0 and lower end of a 90% bootstrap interval over repetitions > 0).
    The v2.2 'cross-sample' version (spot checks from the untrained pool, truth on the test set) is descriptive."""
    from scipy.stats import t as tdist
    P = ctx.plan; H = P["H6"]; rows, cross = [], []; skipped = set()
    frac, alloc, fpc = H["strata_high_fraction"], H.get("alloc_high", 0.5), H.get("fpc", True)

    def interval(est, var, dof, tr):
        qt = tdist.ppf(0.95, dof); sd = np.sqrt(np.maximum(var, 0))
        lo = np.sqrt(np.maximum(est - qt * sd, 0)); hi_ = np.sqrt(np.maximum(est + qt * sd, 0))
        return (float(np.mean((lo <= tr) & (tr <= hi_))), 100 * float(np.mean(hi_ - lo)),
                float(np.median(np.sqrt(np.maximum(est, 0)) / tr)))

    for out in (outputs or P["outputs"]):
        for mesh in (meshes or H["meshes"]):
            b = pair(ctx, "test", mesh, out); a = pair(ctx, "pool", mesh, out)
            if a is None or b is None:
                continue
            Xt, zOt, zRt, dpt, Xrawt = b
            Xp, zOp, zRp, dpp, Xrawp = a
            zO = np.r_[zOp, zOt]; zR = np.r_[zRp, zRt]; Xraw = np.vstack([Xrawp, Xrawt]); npool = len(zOp)
            ind = h6_indicators(ctx, out, mesh, dpp, dpt, Xraw)
            for kind in P["surrogates"]:
                for rep in range(P["reps"]):
                    pr = preds.get((out, mesh, kind, H["n_train"], rep))
                    if pr is None:
                        continue
                    p = np.r_[pr["pool"], pr["test"]]
                    U = np.setdiff1d(np.arange(len(p)), pr["idx"])          # untrained pool points + all test points
                    app2_U = np.mean((p[U] - zO[U]) ** 2); tr = math.sqrt(np.mean((p[U] - zR[U]) ** 2))
                    exU = ((p - zR) ** 2 - (p - zO) ** 2)[U]
                    designs = {"random": None}
                    designs.update({"strat_" + nm: v[U] for nm, v in ind.items()})
                    for k in H["k"]:
                        for dname, v in designs.items():
                            rng = np.random.default_rng([1000 + rep, k, len(dname)])
                            res = _spot_draws(rng, k, H["draws"], len(U), exU, v, frac, fpc, app2_U, alloc)
                            if res is None:
                                skipped.add((out, mesh, k, dname, len(U))); continue
                            est, var, dof = res
                            cov, wid, rat = interval(est, var, dof, tr)
                            rows.append(dict(out=out, mesh=mesh, kind=kind, rep=rep, k=k, design=dname, N_U=len(U),
                                             cover=cov, width=wid, ratio_med=rat, true=100 * tr, app=100 * math.sqrt(app2_U)))
                    if H.get("cross_sample_secondary", True):   # v2.2 version, descriptive only (new strata)
                        Up = np.setdiff1d(np.arange(npool), pr["idx"])
                        pt_ = p[npool:]; app2_t = np.mean((pt_ - zOt) ** 2); tr_t = math.sqrt(np.mean((pt_ - zRt) ** 2))
                        exP = ((p - zR) ** 2 - (p - zO) ** 2)[Up]
                        cd = {"random": None}; cd.update({"strat_" + nm: v[Up] for nm, v in ind.items()})
                        k = H["primary_k"]
                        for dname, v in cd.items():
                            rng = np.random.default_rng([2000 + rep, k, len(dname)])
                            res = _spot_draws(rng, k, H["draws"], len(Up), exP, v, frac, False, app2_t, alloc)
                            if res is None:
                                skipped.add((out, mesh, k, "cross_" + dname, len(Up))); continue
                            est, var, dof = res
                            cov, wid, rat = interval(est, var, dof, tr_t)
                            cross.append(dict(out=out, mesh=mesh, kind=kind, rep=rep, k=k, design=dname,
                                              cover=cov, ratio_med=rat))
    groups = {}
    for (o, m, k, d, n) in skipped:                  # one line per k and table (main / cross-sample)
        groups.setdefault((k, d.startswith("cross_")), []).append((o, m, d, n))
    for (k, cr), g in sorted(groups.items()):
        ns = sorted({x[3] for x in g})
        ctx.note("H6%s：%sk = %d：点数不够，跳过（%d 个 输出×网格×设计 组合；可抽 %s 点）" % (
            tag, "跨样本表 " if cr else "", k, len(g), "、".join(str(x) for x in ns)))
    df = pd.DataFrame(rows)
    if not len(df):
        ctx.verdict("H6" + tag, "-", "-", "no data" + ("（点数不够，全部跳过）" if skipped else ""), None); return
    ctx.table("H6_runs" + tag, df)
    s = df.groupby(["out", "mesh", "kind", "k", "design"]).agg(coverage=("cover", "mean"), width=("width", "mean"),
                                                              ratio_med=("ratio_med", "median"), N_U=("N_U", "mean"),
                                                              true=("true", "median")).reset_index()
    ctx.table("H6_spotcheck" + tag, s)
    cov_k = s.pivot_table(index=["out", "mesh", "kind", "design"], columns="k", values="coverage").reset_index()
    cov_k.columns = [c if isinstance(c, str) else "cov_k%d" % c for c in cov_k.columns]
    ctx.table("H6_coverage_by_k" + tag, cov_k)
    if cross:
        c = pd.DataFrame(cross).groupby(["out", "mesh", "kind", "k", "design"]).agg(
            coverage=("cover", "mean"), ratio_med=("ratio_med", "median")).reset_index()
        ctx.table("H6_cross_sample" + tag, c)
    k0 = H["primary_k"]; sk = s[s.k == k0]
    if not len(sk):                                  # v26
        ctx.verdict("H6a" + tag, "k = %d" % k0, "-", "k = %d 点数不够，跳过" % k0, None)
        ctx.verdict("H6b" + tag, "k = %d" % k0, "-", "k = %d 点数不够，跳过" % k0, None); return
    strat = sk[sk.design.str.startswith("strat")]; rnd = sk[sk.design == "random"]
    rule = H["coverage_rule"]
    ok_cov = (bool(strat.coverage.median() >= rule["median_min"] and strat.coverage.min() >= rule["min_min"])
              if len(strat) else None)
    per_out = "；".join("%s 中位 %.0f%%、最低 %.0f%%（%d 个）" % (o, 100 * g.coverage.median(), 100 * g.coverage.min(), len(g))
                       for o, g in strat.groupby("out"))
    ctx.verdict("H6a" + tag, "k = %d，分层设计，各组合（输出×网格×代理模型×分层量）；U 约 %d 点；高层 %.0f%%、放 %d/%d 点；随机抽只报告" % (
                    k0, int(sk.N_U.mean()), 100 * frac, *_alloc(k0, alloc)),
                "覆盖率中位数 ≥ %.0f%% 且最低 ≥ %.0f%%" % (100 * rule["median_min"], 100 * rule["min_min"]),
                ("全部 %d 个组合：中位 %.0f%%、最低 %.0f%%（%s）；估计/真值中位数 %.2f–%.2f；随机抽覆盖率 %.0f–%.0f%%" % (
                    len(strat), 100 * strat.coverage.median(), 100 * strat.coverage.min(), per_out,
                    strat.ratio_med.min(), strat.ratio_med.max(), 100 * rnd.coverage.min(), 100 * rnd.coverage.max()))
                if len(strat) else "-", ok_cov)
    # H6b: narrowing per (output x indicator), bootstrap over repetitions
    d0 = df[df.k == k0]
    wr = d0.pivot_table(index=["out", "mesh", "kind", "rep"], columns="design", values="width")
    if "random" not in wr or not any(str(c).startswith("strat") for c in wr.columns):   # v26
        ctx.verdict("H6b" + tag, "k = %d" % k0, "窄幅中位数 > 0 且 90% bootstrap 区间下界 > 0", "没有可比较的随机抽和分层结果", None)
    if "random" in wr:
        brng = np.random.default_rng(11); B = H.get("narrow_boot", 2000)
        for out in wr.index.get_level_values("out").unique():
            wo = wr.xs(out, level="out")
            for cname in [c for c in wo.columns if c.startswith("strat")]:
                w = wo[["random", cname]].dropna().reset_index()
                if not len(w):
                    continue
                groups = [g for _, g in w.groupby(["mesh", "kind"])]
                narrow = lambda gs: float(np.median([1 - g[cname].mean() / g["random"].mean() for g in gs]))
                m0 = narrow(groups)
                boots = [narrow([g.iloc[brng.integers(0, len(g), len(g))] for g in groups]) for _ in range(B)]
                lo90, hi90 = float(np.percentile(boots, 5)), float(np.percentile(boots, 95))
                per = [1 - g[cname].mean() / g["random"].mean() for g in groups]
                ctx.verdict("H6b-%s-%s%s" % (out, cname[6:], tag), "k = %d，%s，%d 个组合（网格×代理模型）" % (k0, out, len(per)),
                            "窄幅中位数 > 0 且 90% bootstrap 区间下界 > 0（报告大小）",
                            "中位数 %.0f%%（90%% 区间 %.0f%% 到 %.0f%%；各组合 %.0f%% 到 %.0f%%）" % (
                                100 * m0, 100 * lo90, 100 * hi90, 100 * min(per), 100 * max(per)),
                            bool(m0 > 0 and lo90 > 0))


# ---------------------------------------------------------------- H7: remeshing noise
def run_h7(ctx, beffs):
    s = ctx.df[(ctx.df.set == "noise40") & (ctx.df.status == "Done")]
    if not len(s):
        ctx.verdict("H7", "-", "-", "no remeshing data", None); return
    rows, dev = [], {}
    for (dp, mesh), g in s.groupby(["dp", "mesh"]):
        z = np.log(g.sort_values("rep").stress.values)
        if len(z) >= 2:
            rows.append(dict(dp=dp, mesh=mesh, t=g.t.iloc[0], r=g.r.iloc[0], reps=len(z), sd_pct=100 * z.std(ddof=1),
                             sd_unavg=100 * np.log(g.stress_unavg.values.astype(float)).std(ddof=1) if g.stress_unavg.notna().all() else np.nan))
            dev[(dp, mesh)] = dict(zip(g.sort_values("rep").rep.values, z - z.mean()))
    pt = pd.DataFrame(rows); ctx.table("H7_points", pt)
    sm = pt.groupby("mesh").apply(lambda g: pd.Series(dict(remesh_sd=math.sqrt((g.sd_pct ** 2).mean()), points=len(g)))).reset_index()
    eff = {}
    for (o, m), b in beffs.items():
        if o == "stress":
            eff[m] = b["sigma_O"]; eff["REF2"] = b["sigma_R"]
    sm["effective_sd"] = sm.mesh.map(eff)
    sm["common_part"] = np.sqrt(np.clip(sm.effective_sd ** 2 - sm.remesh_sd ** 2, 0, None))
    rho = []
    for mesh in sm.mesh:
        if mesh == "REF2":
            continue
        a, b = [], []
        for (dp, m), dv in dev.items():
            if m == mesh and (dp, "REF2") in dev:
                for rep, v in dv.items():
                    if rep in dev[(dp, "REF2")]:
                        a.append(v); b.append(dev[(dp, "REF2")][rep])
        rho.append(dict(mesh=mesh, rho=float(np.corrcoef(a, b)[0, 1]) if len(a) > 3 else np.nan, n=len(a)))
    rho = pd.DataFrame(rho); sm = sm.merge(rho, on="mesh", how="left"); ctx.table("H7_noise", sm)
    have = sm.dropna(subset=["effective_sd"])
    ctx.verdict("H7a", "重划噪声（%d 个点）vs GP 有效噪声" % pt.dp.nunique(), "重划噪声 ≤ 有效噪声",
                ", ".join("%s %.2f/%.2f%%" % (m, a, b) for m, a, b in zip(have.mesh, have.remesh_sd, have.effective_sd)) or "无有效噪声估计",
                bool((have.remesh_sd <= have.effective_sd).all()) if len(have) else None)
    rr = sm.dropna(subset=["rho"])
    ctx.verdict("H7b", "同一扰动下 ORD 与 REF2 偏离的相关", "|ρ| < %.1f" % ctx.plan["H7"]["rho_max"],
                ", ".join("%s %.2f (n=%d)" % (m, r, n) for m, r, n in zip(rr.mesh, rr.rho, rr.n)) or "无配对数据",
                bool((rr.rho.abs() < ctx.plan["H7"]["rho_max"]).all()) if len(rr) else None)
    near = pt[(pt.mesh == "ORD1") & (pt.t < 5.5) & (pt.r < 2.0)]
    ctx.extra["remesh_noise_ref"] = float(math.sqrt((near.sd_pct ** 2).mean())) if len(near) else None


# ---------------------------------------------------------------- H0: description
def run_h0(ctx, beffs):
    df = ctx.df; c = df[(df.set == "checks2") & (df.status == "Done")]
    if len(c):
        rows = []
        for dp, g in c.groupby("dp"):
            v = g.set_index("mesh").stress
            r = dict(dp=dp, t=g.t.iloc[0], r=g.r.iloc[0], **{m: v.get(m) for m in v.index})
            for a, b in [("ORD1", "ORDhalf"), ("ORDhalf", "ORDquarter"), ("ORD1", "ORD2")]:
                if a in v and b in v:
                    r["%s_to_%s_pct" % (a, b)] = 100 * (v[b] / v[a] - 1)
            rows.append(r)
        t = pd.DataFrame(rows); ctx.table("H0_checks", t)
        nom = t[(t.t == 5.5) & (t.r == 5.5)]; wc = t[(t.t == 3) & (t.r == 1)]
        if len(nom) and len(wc):
            ok = (abs(nom["ORD1_to_ORDhalf_pct"].iloc[0]) < 1 and abs(nom["ORD1_to_ORD2_pct"].iloc[0]) < 1
                  and abs(wc["ORD1_to_ORDhalf_pct"].iloc[0]) > 10)
            ctx.verdict("H0a", "名义点和最坏角点", "名义点两种加密都 < 1%；最坏角点 ORD-1→ORD-½ > 10%",
                        "名义点 圆角 %+.2f%%、全局 %+.2f%%；最坏角点 %+.1f%%" % (nom["ORD1_to_ORDhalf_pct"].iloc[0],
                        nom["ORD1_to_ORD2_pct"].iloc[0], wc["ORD1_to_ORDhalf_pct"].iloc[0]), ok)
        else:  # v26: say so instead of omitting the line
            ctx.verdict("H0a", "-", "名义点两种加密都 < 1%；最坏角点 ORD-1→ORD-½ > 10%", "名义点或最坏角点的结果不全", None)
    else:
        ctx.verdict("H0a", "-", "名义点两种加密都 < 1%；最坏角点 ORD-1→ORD-½ > 10%", "没有阶段 A2（checks2）数据", None)
    st = {m: b["B_eff"] for (o, m), b in beffs.items() if o == "stress"}
    if len(st) >= 2:
        order = sorted(st, key=lambda m: -st[m])
        exp = ["ORDauto", "ORD1", "ORDhalf", "ORDquarter"]
        exp = [m for m in exp if m in st]
        ok = all(st[exp[i]] >= st[exp[i + 1]] * 0.8 if exp[i] == "ORDauto" else st[exp[i]] > st[exp[i + 1]] for i in range(len(exp) - 1))
        ctx.verdict("H0b", "候选池估计的应力 B_eff", "ORD-auto ≈ ORD-1 > ORD-½ > ORD-¼", ", ".join("%s %.2f%%" % (m, st[m]) for m in order), ok)
    else:  # v26: say so instead of omitting the line
        ctx.verdict("H0b", "-", "ORD-auto ≈ ORD-1 > ORD-½ > ORD-¼", "少于两套网格有 B_eff（要候选池数据）", None)
    rows = []
    for mesh in ctx.plan["ord_meshes"]:
        for sname in ["pool", "test"]:
            a = pair(ctx, sname, mesh, "stress")
            if a is None:
                continue
            X, zO, zR, dps, Xraw = a
            hf = Dm.column(df, sname, mesh, "hf", dps)
            if mesh == "ORDauto" or np.all(np.isnan(hf)):
                continue
            for h, rr, dd in zip(hf / Xraw[:, 1], Xraw[:, 1], zO - zR):
                rows.append(dict(mesh=mesh, h_over_r=h, d=dd))
    q = pd.DataFrame(rows)
    if len(q) and q.mesh.nunique() >= 1:
        best = None
        for qq in np.linspace(0.5, 3, 51):
            sse = 0.0
            for m, g in q.groupby("mesh"):
                xq = g.h_over_r.values ** qq; a = -float((g.d * xq).sum() / (xq ** 2).sum())
                sse += float(((g.d + a * xq) ** 2).sum())
            if best is None or sse < best[1]:
                best = (qq, sse)
        ctx.table("H0_q", pd.DataFrame([dict(q=best[0], meshes=",".join(sorted(q.mesh.unique())), n=len(q))]))
        ctx.verdict("H0c（探索）", "偏差 ∝ (h_f/r)^q，各网格共用 q", "试点粗估 q ≈ 1.5", "q = %.2f（%s）" % (best[0], ",".join(sorted(q.mesh.unique()))), None)
    else:  # v26: say so instead of omitting the line
        ctx.verdict("H0c（探索）", "-", "试点粗估 q ≈ 1.5", "没有候选池或测试集的 ORD/REF2 成对数据", None)


def describe(ctx):
    d = ctx.df[ctx.df.status.notna()]
    if "total_s" in d:
        t = d.groupby(["set", "mesh"]).agg(n=("dp", "size"), nodes_med=("nodes", "median"), time_med=("total_s", "median"),
                                          time_max=("total_s", "max"), rss_max=("rss_mb", "max")).reset_index()
        ctx.table("D_cost", t)
    if "flags" in d:
        f = d[d["flags"].fillna("") != ""]
        ctx.table("D_flags", f[["set", "dp", "mesh", "variant", "rep", "flags"]] if len(f) else pd.DataFrame(columns=["flags"]))
    bad = ctx.df[ctx.df.status != "Done"]
    ctx.table("D_failed", bad[["set", "dp", "mesh", "variant", "rep", "status"]] if len(bad) else pd.DataFrame(columns=["status"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", choices=["full", "rehearsal"], required=True)
    ap.add_argument("--root"); ap.add_argument("--out", required=True)
    ap.add_argument("--quick", action="store_true"); ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--ansys", default="/mnt/user-data/uploads/bracket_runs")
    ap.add_argument("--rehearsal-files", nargs="*", default=[])
    ap.add_argument("--rehearsal20", action="store_true")
    ap.add_argument("--control-a"); ap.add_argument("--half-full-rms", type=float, default=0.0)
    a = ap.parse_args()
    plan = json.load(open(os.path.join(HERE, "plan.json")))
    if a.quick:
        deep_update(plan, plan["quick"])
    extra = {"half_full_rms": a.half_full_rms}
    if a.source == "full":
        df = Dm.load_full(a.root)
        if a.rehearsal20:            # chain test on the 20-point rehearsal: first 14 points act as pool, rest as test
            r = df.set == "rehearsal20"; dps = sorted(df[r].dp.unique())
            df.loc[r, "set"] = np.where(df[r].dp.isin(dps[:14]), "pool", "test")
    else:
        df = Dm.load_ansys_old(a.ansys)
        if a.rehearsal_files:
            df = pd.concat([df, Dm.load_jsonl(a.rehearsal_files, "rehearsal")], ignore_index=True)
    if a.control_a and os.path.exists(a.control_a):
        ca = pd.read_csv(a.control_a); extra["control_A"] = ca[ca.set.isin(["pool", "test"])]
        extra["control_B_ref"] = ca[(ca.set == "B") & (ca.mesh == "REF2")][["theta_deg", "phi_deg", "vm_fil_avg"]]
    df = Dm.normalize(df)
    ctx = Ctx(df, plan, a.out, a.jobs, extra)
    say("data rows:", len(df), "sets:", sorted(df.set.unique()), "meshes:", sorted(df.mesh.dropna().unique()), "quick:", a.quick)
    t0 = time.time()
    # v26: every step is guarded - a genuine error is recorded as "出错（未判定）" and the next step still runs
    guarded(ctx, "describe", lambda: describe(ctx))
    beffs, preds = guarded(ctx, "H1", lambda: run_h1(ctx), ({}, {})); say("H1 done %.0fs" % (time.time() - t0))
    guarded(ctx, "H0", lambda: run_h0(ctx, beffs))
    guarded(ctx, "H7", lambda: run_h7(ctx, beffs))
    guarded(ctx, "H3", lambda: run_h3(ctx))
    h4 = guarded(ctx, "H4", lambda: run_h4(ctx, beffs), {}) or {}
    if h4.get("hole_meshes"):                       # Q5: hole stress enters H1 and H6 only for admitted meshes
        bh, ph = guarded(ctx, "H1-hole", lambda: run_h1(ctx, outputs=["hole"], meshes=h4["hole_meshes"], tag="-hole"), ({}, {}))
        guarded(ctx, "H6-hole", lambda: run_h6(ctx, ph, outputs=["hole"],
                                               meshes=[m for m in h4["hole_meshes"] if m in plan["H6"]["meshes"]], tag="-hole"))
    guarded(ctx, "H6", lambda: run_h6(ctx, preds)); say("H6 done %.0fs" % (time.time() - t0))
    guarded(ctx, "H2", lambda: run_h2(ctx, beffs)); say("H2 done %.0fs" % (time.time() - t0))
    ctx.verdict("H5", "-", "第二个零件：H1、H2 成立；偏差对 h_f/r 与支架共线", "轴的数据尚未产生", None)
    v = pd.DataFrame(ctx.verdicts); ctx.table("verdicts", v)
    with open(os.path.join(a.out, "report.md"), "w") as f:
        f.write("# 预定分析报告（%s%s）\n\n" % (a.source, "，quick 设置" if a.quick else ""))
        f.write("数据哈希 %s；行数 %d；耗时 %.0f 秒\n\n" % (ctx.dhash, len(df), time.time() - t0))
        f.write("| 预期 | 用的数据 | 预期内容 | 实测 | 判定 |\n|---|---|---|---|---|\n")
        for r in ctx.verdicts:
            f.write("| %s | %s | %s | %s | %s |\n" % (r["H"], r["data"], r["expected"], r["observed"], r["verdict"]))
        if ctx.notes:
            f.write("\n## 跳过和出错（v26）\n\n" + "\n".join("- " + n for n in ctx.notes) + "\n")
        if ctx.n_errors:
            f.write("\n**有 %d 个分析步骤出错，未判定；完整报错见 errors.log。**\n" % ctx.n_errors)
        f.write("\n表格：tables/*.csv\n\n```\n" + "\n".join(LOG[-60:]) + "\n```\n")
    say("report written, %.0fs" % (time.time() - t0))
    if ctx.n_errors:
        say("%d analysis step(s) raised an error - see %s" % (ctx.n_errors, os.path.join(a.out, "errors.log")))
        sys.exit(2)


if __name__ == "__main__":
    main()
