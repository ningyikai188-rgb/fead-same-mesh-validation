#!/usr/bin/env python3
"""verify_all.py — Unified, Strictly Read-Only Post-Hoc Sensitivity Verification Suite (Checks 1–9).

PURPOSE:
    Post-Hoc Sensitivity Analysis (Outside Frozen Plan) for the L-bracket (6,611 runs) and
    Stepped-Shaft (1,865 Done runs) FE surrogate verification paper targeting
    *Finite Elements in Analysis and Design* (FEAD).

NON-OVERWRITE GUARANTEE:
    This script NEVER modifies, overwrites, or deletes any frozen code, raw JSON/CSV archives,
    or 00–09 documents in ~/bracket, ~/shaft, or paper_shared/. All outputs are written
    exclusively to the directory specified by --out (default: this script's own directory,
    paper_shared/red-blue-review/posthoc_checks/).

USAGE (inside WSL2 Ubuntu-24.04 with ~/bracket_venv activated):
    source ~/bracket_venv/bin/activate
    python3 verify_all.py --checks all --jobs 8
    python3 verify_all.py --checks 1,2,3,5,6,7,8,9 --jobs 8
    python3 verify_all.py --checks 4 --jobs 8

CHECKS IMPLEMENTED:
    1. Stepped-shaft Kt benchmark verification (6 canonical (D/d, r/d) REF solves via exact
       production shaft.py + all 599 existing S1+S2 REF runs vs. Tipton et al. 1996 & Rolovic et al. 2001).
    2. Stepped-shaft H4 no-cancellation RMS + 2,000 within-stratum bootstrap 90% upper bound
       (p = 2.0 and empirical p = 1.75; independent shaft REF noise sources; ratio to ORD1/ORDhalf B_eff).
    3. Stepped-shaft vs. L-bracket GPnug active learning & remeshing noise sigma_O comparison.
    4. L-bracket 5 random 600-pool / 200-test re-splits (seeds 101–105 vs. frozen split 0)
       for B_eff, H1 (n=100, R=20), and H2 (MEPE vs. random, n=100, R=20, B=10,000 bootstrap).
    5. vm_fil_avg vs. vm_fil_unavg vs. vm_fil_ip bias (bracket test 200, pool+test 800, worst corner,
       shaft 599) and noise40 (40x5) remeshing noise comparison.
    6. Gmsh HighOrder optimization (ho_moved_nodes > 0) statistics across all 6,611 bracket &
       1,865 shaft solves + B_eff sensitivity after excluding triggered designs.
    7. Control A 80/20 matched-budget check (exact Control B angles + 50 random 80/20 splits) +
       unified 8-comparison TOST 90% CI & Bonferroni 98.75% CI export.
    8. 4D L-bracket effective dimensionality (ARD Matern-5/2 lengthscales + Sobol S1/ST indices) +
       Beff.csv deform sigma_diff 56x anomaly diagnosis (L-BFGS LML=-851.36 WhiteKernel collapse).
    9. H6 Welch-Satterthwaite effective DOF vs. frozen fixed (k-2) DOF post-hoc comparison on both
       L-bracket (36 stratified combos) and Stepped Shaft (16 stratified combos) at k=20 and k=40.
"""
import argparse, glob, json, math, os, pickle, subprocess, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import qmc, t as tdist
from sklearn.gaussian_process import GaussianProcessRegressor as GPR
from sklearn.gaussian_process.kernels import Matern, ConstantKernel as C, WhiteKernel as Wk

BRACKET_DIR = os.environ.get("BRACKET_DIR", os.path.expanduser("~/bracket"))
SHAFT_DIR = os.environ.get("SHAFT_DIR", os.path.expanduser("~/shaft"))
DEFAULT_OUT = os.path.dirname(os.path.abspath(__file__))

sys.path.insert(0, os.path.join(BRACKET_DIR, "analysis"))
sys.path.insert(0, os.path.join(SHAFT_DIR, "analysis"))
import analyze as A, data as Dm, models as Mo, stats as St, shaft_data as SD

# Verified analytical coefficients from Tipton et al. (1996) & Rolovic et al. (2001) PDFs
C_KT_BEND = (0.632, 0.377, -4.4, -0.5, -0.14, -0.363, 0.503, -2.39, 3.368)
C_KQ_BEND = (0.622, 0.38,  -4.3, -0.5, -0.322, -0.277, 0.599, -2.55, 5.27)
C_KT_TORS = (0.78,  0.2,  -10.0, -0.46, 0.002, -0.125, 0.123, -2.75, 2.55)


def tipton_rolovic_K(Dd, rd, c):
    c1, c2, c3, c4, c5, c6, c7, c8, c9 = c
    num = c5 + c6 * (Dd ** 2) + c7 * (Dd ** 4)
    den = 1.0 + c8 * (Dd ** 2) + c9 * (Dd ** 4)
    return c1 + c2 * (Dd ** c3) + (rd ** c4) * math.sqrt(num / den)


def tau_max_from_npz(npz_path):
    z = np.load(npz_path)
    ST = z["S_T"]
    tmax = 0.0
    for s in ST:
        T3 = np.array([[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]], dtype=float)
        ev = np.linalg.eigvalsh(T3)
        tmax = max(tmax, 0.5 * (ev[-1] - ev[0]))
    return tmax


def load_all_jsons(root_dir):
    recs = []
    for p in sorted(glob.glob(os.path.join(root_dir, "*", "*.json"))):
        if p.endswith(".job.json"):
            continue
        recs.append(json.load(open(p)))
    return recs


# ------------------------------------------------------------------------------
# CHECK 1: Stepped-Shaft Kt Benchmark vs. Tipton (1996) & Rolovic (2001)
# ------------------------------------------------------------------------------
def check1_shaft_kt(out_dir):
    cfg = json.load(open(os.path.join(SHAFT_DIR, "shaft_config.json")))
    d = float(cfg["d"])
    run_dir = os.path.join(out_dir, "kt_bench_runs")
    os.makedirs(run_dir, exist_ok=True)
    cases = [
        ("C1_TiptonT1_sharp",   1.50, 0.0625, "Tipton 1996 Table 1 (FEA Kt_bend=2.12, Exp=2.20)"),
        ("C2_Interior_1.5_0.1", 1.50, 0.1000, "Design-space interior (D/d=1.5, r/d=0.10)"),
        ("C3_D1.5_r0.20",       1.50, 0.2000, "Tipton 1996 / Rolovic 2001 curve (D/d=1.5, r/d=0.20; r<(D-d)/2)"),
        ("C4_RolovicT1_tors",   1.60, 0.1330, "Rolovic 2001 Table 1 (Kt_tors=1.32, G&O=1.31)"),
        ("C5_WorstCorner",      2.00, 0.0750, "Shaft design-space worst sharp corner (D=40, r=1.5)"),
        ("C6_LargeCorner",      2.00, 0.2000, "Shaft design-space large corner (D=40, r=4.0)"),
    ]
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = os.path.expanduser("~/bracket_venv/lib") + ":" + env.get("LD_LIBRARY_PATH", "")
    env["MKL_THREADING_LAYER"] = "GNU"
    env["MKL_INTERFACE_LAYER"] = "LP64"
    env["MKL_CBWR"] = "COMPATIBLE"
    env["PYTHONHASHSEED"] = "0"

    rows = []
    for idx, (label, Dd, rd, ref_note) in enumerate(cases, start=1):
        D, r = Dd * d, rd * d
        hf = min(math.pi * r / 32.0, 0.25)
        job_path = os.path.join(run_dir, f"job_{label}.json")
        res_path = os.path.join(run_dir, f"res_{label}.json")
        npz_path = os.path.join(run_dir, f"res_{label}.npz")
        if not os.path.exists(res_path):
            job = {
                "key": f"KT_BENCH|{label}", "set": "kt_bench",
                "point": {"dp": 9000 + idx, "r": r, "D": D, "k": 0.0},
                "mesh": {"name": "REF", "hg": cfg["meshes"]["REF"]["hg"], "hf": hf,
                         "growth": cfg["growth"], "half": True, "near": cfg["meshes"]["REF"]["near"],
                         "seed": cfg["gmsh_seed"], "ho": cfg["ho"], "node_cap": cfg["node_cap"]},
                "cases": ["B", "T"],
                "opts": {"nthreads": 1, "ccx_bin": cfg["ccx_bin"],
                         "slab_x": cfg["opts"]["slab_x"], "slab_tol": cfg["opts"]["slab_tol"]},
                "config_hash": "kt_bench_posthoc",
            }
            json.dump(job, open(job_path, "w"), indent=2)
            subprocess.run([sys.executable, os.path.join(SHAFT_DIR, "shaft.py"), job_path, res_path], check=True, env=env)
        rec = json.load(open(res_path))
        assert rec.get("status") == "Done"
        kt_b_fe = rec["bending_max_principal"] / 100.0
        kq_b_fe = rec["k_results"]["0"]["vm_fil_avg"] / 100.0
        kt_t_vm_fe = rec["torsion_only"]["vm_fil_avg"] / (100.0 * math.sqrt(3.0))
        kt_t_tr_fe = tau_max_from_npz(npz_path) / 100.0 if os.path.exists(npz_path) else float("nan")
        kt_b_ref = tipton_rolovic_K(Dd, rd, C_KT_BEND)
        kq_b_ref = tipton_rolovic_K(Dd, rd, C_KQ_BEND)
        kt_t_ref = tipton_rolovic_K(Dd, rd, C_KT_TORS)
        rows.append(dict(
            case=label, D_mm=round(D, 3), d_mm=d, r_mm=round(r, 4), D_over_d=Dd, r_over_d=rd,
            nodes=rec["nodes"], elems=rec["elems"], ho_moved_nodes=rec["ho_moved_nodes"],
            Kt_bend_FE=kt_b_fe, Kt_bend_Tipton96=kt_b_ref, Kt_bend_rel_err_pct=100.0 * (kt_b_fe / kt_b_ref - 1.0),
            Kq_bend_FE=kq_b_fe, Kq_bend_Tipton96=kq_b_ref, Kq_bend_rel_err_pct=100.0 * (kq_b_fe / kq_b_ref - 1.0),
            Kt_tors_FE_vm=kt_t_vm_fe, Kt_tors_FE_tresca=kt_t_tr_fe, Kt_tors_Rolovic01=kt_t_ref,
            Kt_tors_rel_err_pct=100.0 * (kt_t_vm_fe / kt_t_ref - 1.0),
            Kt_tors_tresca_rel_err_pct=100.0 * (kt_t_tr_fe / kt_t_ref - 1.0),
            total_s=rec["total_s"], ref_note=ref_note,
        ))
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "check1_shaft_kt_benchmark.csv"), index=False)

    # All 599 existing S1+S2 REF runs
    paths = sorted(glob.glob(os.path.join(SHAFT_DIR, "results", "S1", "*__REF__*.json"))) + \
            sorted(glob.glob(os.path.join(SHAFT_DIR, "results", "S2", "*__REF__*.json")))
    all_rows = []
    for p in paths:
        rec = json.load(open(p))
        if rec.get("status") != "Done":
            continue
        Dd, rd = rec["D"] / d, rec["r"] / d
        kt_b_fe = rec["bending_max_principal"] / 100.0
        kq_b_fe = rec["k_results"]["0"]["vm_fil_avg"] / 100.0
        kt_t_fe = rec["torsion_only"]["vm_fil_avg"] / (100.0 * math.sqrt(3.0))
        kt_b_ref, kq_b_ref, kt_t_ref = tipton_rolovic_K(Dd, rd, C_KT_BEND), tipton_rolovic_K(Dd, rd, C_KQ_BEND), tipton_rolovic_K(Dd, rd, C_KT_TORS)
        all_rows.append(dict(
            stage=rec["stage"], dp=rec["dp"], D_over_d=Dd, r_over_d=rd,
            Kt_bend_FE=kt_b_fe, Kt_bend_Tipton96=kt_b_ref, Kt_bend_err_pct=100.0 * (kt_b_fe / kt_b_ref - 1.0),
            Kq_bend_FE=kq_b_fe, Kq_bend_Tipton96=kq_b_ref, Kq_bend_err_pct=100.0 * (kq_b_fe / kq_b_ref - 1.0),
            Kt_tors_FE=kt_t_fe, Kt_tors_Rolovic01=kt_t_ref, Kt_tors_err_pct=100.0 * (kt_t_fe / kt_t_ref - 1.0),
        ))
    pd.DataFrame(all_rows).to_csv(os.path.join(out_dir, "check1_shaft_kt_all599_ref.csv"), index=False)
    print(f"[Check 1] Done: 6 canonical benchmarks + {len(all_rows)} existing REF runs.")


# ------------------------------------------------------------------------------
# CHECK 2 & 3: Shaft H4 No-Cancellation RMS & Shaft GPnug AL + sigma_O
# ------------------------------------------------------------------------------
def _nocancel_budget(pt, p_order, sigma_remesh, noise_mult, half_full, rng=None):
    tot, wsum = 0.0, 0.0
    for (_, _), g in pt.groupby(["rb", "tb"]):
        if rng is not None:
            g = g.iloc[rng.integers(0, len(g), len(g))]
        e2 = 0.0
        for v in ["filA", "globB"]:
            d_vals = g[f"d_{v}_stress"].values.astype(float)
            r_vals = g["r"].values.astype(float)
            nreps = g["n_reps"].values.astype(float)
            rho = np.where((v == "filA") & (r_vals < 2.55), 2.0, math.sqrt(2.0))
            f = 1.0 / (1.0 - rho ** (-p_order))
            e_vals = f * d_vals
            nvar = noise_mult * ((f * sigma_remesh) ** 2) / nreps
            e2 += max(float(np.mean(e_vals ** 2) - np.mean(nvar)), 0.0)
        w = float(g["w"].iloc[0])
        tot += w * e2
        wsum += w
    return math.sqrt(tot / wsum + half_full ** 2)


def check2_shaft_h4(out_dir):
    df_s3 = pd.DataFrame([dict(dp=d["dp"], variant=d["variant"], stress=d["vm_fil_avg"])
                          for p in sorted(glob.glob(os.path.join(SHAFT_DIR, "results", "S3", "*.json")))
                          for d in [json.load(open(p))] if d.get("status") == "Done"])
    df_s4 = pd.DataFrame([dict(dp=d["dp"], mesh=d["mesh_name"], stress=d["vm_fil_avg"])
                          for p in sorted(glob.glob(os.path.join(SHAFT_DIR, "results", "S4", "*.json")))
                          for d in [json.load(open(p))] if d.get("status") == "Done"])
    sigma_s4_ref = math.sqrt(np.mean([np.std(100.0 * np.log(g.stress.values), ddof=1) ** 2
                                      for _, g in df_s4[df_s4.mesh == "REF"].groupby("dp")]))
    sigma_s3_all = math.sqrt(np.mean([np.std(100.0 * np.log(g.stress.values), ddof=1) ** 2
                                      for _, g in df_s3.groupby(["dp", "variant"]) if len(g) >= 2]))
    sh_beff = pd.read_csv(os.path.join(SHAFT_DIR, "analysis_out", "tables", "Beff.csv"))
    sigma_gp_R = float(sh_beff[(sh_beff.out == "stress") & (sh_beff.mesh == "ORD1")]["sigma_R"].iloc[0])
    B_ORD1 = float(sh_beff[(sh_beff.out == "stress") & (sh_beff.mesh == "ORD1")]["B_eff"].iloc[0])
    B_ORDhalf = float(sh_beff[(sh_beff.out == "stress") & (sh_beff.mesh == "ORDhalf")]["B_eff"].iloc[0])
    sh_hf = pd.read_csv(os.path.join(SHAFT_DIR, "analysis_out", "tables", "H4_halffull.csv"))
    hf_s = float(sh_hf[sh_hf.quantity == "stress"]["HF"].iloc[0])
    hf_sc = float(sh_hf[sh_hf.quantity == "stress"]["HF_cons"].iloc[0])
    pt_sh = pd.read_csv(os.path.join(SHAFT_DIR, "analysis_out", "h4_stress_HF", "tables", "H4_points.csv"))

    rows = []
    sources = [("raw_no_sub", 0.0, 0.0), ("S4_REF_1x", sigma_s4_ref, 1.0), ("S4_REF_2x", sigma_s4_ref, 2.0),
               ("GP_sigmaR_1x", sigma_gp_R, 1.0), ("GP_sigmaR_2x", sigma_gp_R, 2.0),
               ("S3_all_1x", sigma_s3_all, 1.0), ("S3_all_2x", sigma_s3_all, 2.0)]
    for p_ord in [2.0, 1.75]:
        for hf_name, hf_val in [("HF", hf_s), ("HF_cons", hf_sc)]:
            for ns_name, sig_val, mult in sources:
                est = _nocancel_budget(pt_sh, p_ord, sig_val, mult, hf_val)
                brng = np.random.default_rng(7)
                up90 = float(np.percentile([_nocancel_budget(pt_sh, p_ord, sig_val, mult, hf_val, brng) for _ in range(2000)], 90))
                rows.append(dict(p_order=p_ord, hf_version=hf_name, hf_pct=hf_val, noise_source=ns_name,
                                 sigma_remesh_pct=sig_val, noise_mult=mult, rms_pct=est, upper90_pct=up90,
                                 ratio_ORD1=est / B_ORD1, ratio_ORD1_up90=up90 / B_ORD1,
                                 ratio_ORDhalf=est / B_ORDhalf, ratio_ORDhalf_up90=up90 / B_ORDhalf))
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "check2_shaft_h4_nocancel.csv"), index=False)
    print(f"[Check 2] Done: {len(rows)} shaft H4 no-cancellation rows.")


def check3_shaft_gpnug(out_dir):
    sh_al = pd.read_csv(os.path.join(SHAFT_DIR, "analysis_out", "tables", "H2_al.csv"))
    br_al = pd.read_csv(os.path.join(BRACKET_DIR, "final_report", "tables", "H2_al.csv"))
    sh_beff = pd.read_csv(os.path.join(SHAFT_DIR, "analysis_out", "tables", "Beff.csv"))
    br_beff = pd.read_csv(os.path.join(BRACKET_DIR, "final_report", "tables", "Beff.csv"))
    sh_h1 = pd.read_csv(os.path.join(SHAFT_DIR, "analysis_out", "tables", "H1_summary.csv"))
    br_h1 = pd.read_csv(os.path.join(BRACKET_DIR, "final_report", "tables", "H1_summary.csv"))
    rows = []
    for geom, al_df, beff_df, h1_df in [("Bracket", br_al, br_beff, br_h1), ("Shaft", sh_al, sh_beff, sh_h1)]:
        for _, r in al_df[(al_df.out == "stress") & (al_df.train_mesh.isin(["REF2", "ORDhalf", "ORD1"]))].iterrows():
            m = r["train_mesh"]
            if m == "REF2":
                sO = float(beff_df[(beff_df.out == "stress") & (beff_df.mesh == "ORD1")]["sigma_R"].iloc[0])
                e_app_rnd = e_true_rnd = float("nan")
            else:
                sO = float(beff_df[(beff_df.out == "stress") & (beff_df.mesh == m)]["sigma_O"].iloc[0])
                h_row = h1_df[(h1_df.out == "stress") & (h1_df.mesh == m) & (h1_df.kind == r["gp"]) & (h1_df.n == r["n"])]
                e_app_rnd = float(h_row["e_app"].iloc[0]) if len(h_row) else float("nan")
                e_true_rnd = float(h_row["e_true"].iloc[0]) if len(h_row) else float("nan")
            rows.append(dict(geometry=geom, train_mesh=m, gp=r["gp"], n=int(r["n"]), method=r["method"],
                             B_eff_pct=r["B_eff"], sigma_O_or_R_pct=sO, random_e_app_pct=e_app_rnd,
                             random_e_true_pct=e_true_rnd, benefit_apparent_pct=100.0 * r["benefit_apparent"],
                             benefit_true_pct=100.0 * r["benefit_true"], ci95_lo_pct=100.0 * r["ci95_lo"],
                             ci95_hi_pct=100.0 * r["ci95_hi"], p_value=r["p"]))
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "check3_shaft_vs_bracket_gpnug_al.csv"), index=False)
    print(f"[Check 3] Done: {len(rows)} GPint vs GPnug rows across Bracket & Shaft.")


# ------------------------------------------------------------------------------
# CHECK 4: L-Bracket 5 Random 600/200 Re-Splits
# ------------------------------------------------------------------------------
def _split_idx(sid):
    if sid == 0:
        return np.arange(600), np.arange(600, 800)
    perm = np.random.default_rng(100 + sid).permutation(800)
    return perm[:600], perm[600:]


def _beff_one(out, mesh, sid, X, zO, zR):
    ip, it = _split_idx(sid)
    be = St.beff(X[ip], zO[ip], zR[ip], X[it], seed=0)
    return dict(split_id=sid, split_type="frozen" if sid == 0 else f"resplit_{sid}", out=out, mesh=mesh,
                B_s_pct=be["B_s"], sigma_O_pct=be["sigma_O"], sigma_R_pct=be["sigma_R"],
                B_eff_pct=be["B_eff"], raw_test_rms_pct=St.rms(zO[it] - zR[it]))


def _h1_one(kind, Xp, zOp, Xt, zOt, zRt, n, rep):
    idx = np.random.default_rng(rep).permutation(len(Xp))[:n]
    p = Mo.fit_predict(kind, Xp[idx], zOp[idx], Xt, seed=rep)
    return dict(kind=kind, n=n, rep=rep, e_app=St.rms(p - zOt), e_true=St.rms(p - zRt))


def _al_one(method, gp, Xp, zp, Xt, rep):
    preds, _ = Mo.al_run(method, Xp, zp, Xt, seed=rep, n0=40, n_max=100, checkpoints=(100,), noise=(gp == "GPnug"))
    return dict(method=method, gp=gp, rep=rep, pred100=preds[100])


def check4_resplits(out_dir, n_jobs=8):
    df = Dm.normalize(Dm.load_full(os.path.join(BRACKET_DIR, "results")))
    splits = [0, 1, 2, 3, 4, 5]
    data_800 = {}
    for out in ["stress", "deform"]:
        for mesh in ["ORD1", "ORDhalf", "ORDauto", "ORDquarter"]:
            Xrp, Yp, _ = Dm.wide(df, "pool", [mesh, "REF2"], out)
            Xrt, Yt, _ = Dm.wide(df, "test", [mesh, "REF2"], out)
            data_800[(out, mesh)] = (Dm.scale(np.vstack([Xrp, Xrt])),
                                     np.log(np.r_[Yp[mesh], Yt[mesh]]),
                                     np.log(np.r_[Yp["REF2"], Yt["REF2"]]))
    b_jobs = [(o, m, s) for o in ["stress", "deform"] for m in ["ORD1", "ORDhalf", "ORDauto", "ORDquarter"] for s in splits]
    beff_rows = Parallel(n_jobs=n_jobs)(delayed(_beff_one)(o, m, s, *data_800[(o, m)]) for o, m, s in b_jobs)
    beff_cache = {(r["split_id"], r["out"], r["mesh"]): r["B_eff_pct"] for r in beff_rows}
    pd.DataFrame(beff_rows).to_csv(os.path.join(out_dir, "check4_resplit_beff.csv"), index=False)

    h1_rows = []
    for out, mesh in [("stress", "ORD1"), ("stress", "ORDhalf"), ("stress", "ORDauto"), ("deform", "ORD1")]:
        X, zO, zR = data_800[(out, mesh)]
        for sid in splits:
            ip, it = _split_idx(sid)
            B = beff_cache[(sid, out, mesh)]
            jobs = [(k, rep) for k in ["GPint", "GPnug", "MLP", "RF"] for rep in range(20)]
            rdf = pd.DataFrame(Parallel(n_jobs=n_jobs)(
                delayed(_h1_one)(k, X[ip], zO[ip], X[it], zO[it], zR[it], 100, rep) for k, rep in jobs))
            rdf["rel_err"] = np.sqrt(rdf["e_app"] ** 2 + B ** 2) / rdf["e_true"] - 1.0
            rdf["x"] = B / rdf["e_app"]
            rdf["cross_over_B2"] = (rdf["e_true"] ** 2 - rdf["e_app"] ** 2 - B ** 2) / max(B ** 2, 1e-12)
            for k, g in rdf.groupby("kind"):
                h1_rows.append(dict(split_id=sid, split_type="frozen" if sid == 0 else f"resplit_{sid}",
                                    out=out, mesh=mesh, kind=k, n=100, B_eff_pct=B,
                                    e_app_med_pct=float(g["e_app"].median()), e_true_med_pct=float(g["e_true"].median()),
                                    formula_rel_err_med_pct=100.0 * float(g["rel_err"].median()),
                                    x_med=float(g["x"].median()), cross_over_B2_med=float(g["cross_over_B2"].median())))
    pd.DataFrame(h1_rows).to_csv(os.path.join(out_dir, "check4_resplit_h1.csv"), index=False)

    h2_rows = []
    for out, mesh, gp in [("stress", "REF2", "GPint"), ("stress", "REF2", "GPnug"),
                          ("stress", "ORD1", "GPint"), ("stress", "ORD1", "GPnug"),
                          ("deform", "REF2", "GPint"), ("deform", "ORD1", "GPint")]:
        X, zO1, zR = data_800[(out, "ORD1")]
        for sid in splits:
            ip, it = _split_idx(sid)
            zp, zOt, B = (zR[ip], zR[it], 0.0) if mesh == "REF2" else (zO1[ip], zO1[it], beff_cache[(sid, out, "ORD1")])
            jobs = [(m, rep) for m in ["random", "mepe"] for rep in range(20)]
            res = Parallel(n_jobs=n_jobs)(delayed(_al_one)(m, gp, X[ip], zp, X[it], rep) for m, rep in jobs)
            E = lambda m, tg: np.array([(r["pred100"] - tg) ** 2 for r in res if r["method"] == m])
            Es_t, Er_t, Es_a, Er_a = E("mepe", zR[it]), E("random", zR[it]), E("mepe", zOt), E("random", zOt)
            s, lo95, hi95, lo90, hi90, pval = St.two_level_bootstrap(Es_t, Er_t, B=10000, seed=1)
            app_stat = float(np.mean(np.log(np.sqrt(Es_a.mean(1)) / np.sqrt(Er_a.mean(1)))))
            h2_rows.append(dict(split_id=sid, split_type="frozen" if sid == 0 else f"resplit_{sid}",
                                out=out, train_mesh=mesh, gp=gp, method="mepe", n=100, B_eff_pct=B,
                                benefit_apparent_pct=100.0 * (math.exp(app_stat) - 1.0),
                                benefit_true_pct=100.0 * (math.exp(s) - 1.0),
                                ci95_lo_pct=100.0 * (math.exp(lo95) - 1.0), ci95_hi_pct=100.0 * (math.exp(hi95) - 1.0),
                                ci90_lo_pct=100.0 * (math.exp(lo90) - 1.0), ci90_hi_pct=100.0 * (math.exp(hi90) - 1.0),
                                p_value=pval))
    pd.DataFrame(h2_rows).to_csv(os.path.join(out_dir, "check4_resplit_h2.csv"), index=False)
    print(f"[Check 4] Done: 5 random 600/200 re-splits (+ frozen split 0).")


# ------------------------------------------------------------------------------
# CHECK 5: vm_fil_avg vs vm_fil_unavg vs vm_fil_ip Bias & Noise
# ------------------------------------------------------------------------------
def check5_stress_metrics(out_dir, br_recs, sh_recs):
    df_br = pd.DataFrame([
        dict(set=d.get("set", d.get("key", "").split("|")[1] if "|" in d.get("key", "") else ""),
             dp=int(d.get("case", d.get("key", "").split("|")[2] if len(d.get("key", "").split("|")) > 2 else -1)),
             mesh=d.get("mesh_name"),
             variant=d.get("key", "").split("|")[4] if len(d.get("key", "").split("|")) > 4 else "base",
             rep=int(d.get("rep", 0)), t=d.get("t"), r=d.get("r"),
             avg=d.get("vm_fil_avg"), unavg=d.get("vm_fil_unavg"), ip=d.get("vm_fil_ip"))
        for d in br_recs if d.get("status") == "Done" and "mesh_name" in d
    ])
    bias_rows = []
    for scope_name, sets in [("test_200", ["test"]), ("pool_plus_test_800", ["pool", "test"]), ("worst_corner_t3_r1", ["checks2"])]:
        sub = df_br[df_br["set"].isin(sets) & (df_br["variant"] == "base") & (df_br["rep"] == 0)]
        if scope_name == "worst_corner_t3_r1":
            sub = sub[(sub["t"] == 3.0) & (sub["r"] == 1.0)]
        ref = sub[sub["mesh"] == "REF2"].set_index(["set", "dp"])
        for mesh in ["ORD1", "ORDhalf", "ORDauto", "ORDquarter"]:
            om = sub[sub["mesh"] == mesh].set_index(["set", "dp"])
            common = om.index.intersection(ref.index)
            if not len(common):
                continue
            om_c, ref_c = om.loc[common], ref.loc[common]
            for metric in ["avg", "unavg", "ip"]:
                yO, yR = om_c[metric].values.astype(float), ref_c[metric].values.astype(float)
                rel, log_e = 100.0 * (yO / yR - 1.0), 100.0 * np.log(yO / yR)
                im = int(np.argmin(rel))
                bias_rows.append(dict(scope=scope_name, n=len(common), mesh=mesh, metric=f"vm_fil_{metric}",
                                      rms_log_pct=float(np.sqrt(np.mean(log_e ** 2))),
                                      mean_rel_pct=float(np.mean(rel)), median_rel_pct=float(np.median(rel)),
                                      min_rel_pct=float(np.min(rel)), min_log_pct=float(np.min(log_e)),
                                      max_rel_pct=float(np.max(rel)), worst_t=float(om_c.iloc[im]["t"]),
                                      worst_r=float(om_c.iloc[im]["r"]),
                                      min_rel_vs_REF2avg_pct=float(np.min(100.0 * (yO / ref_c["avg"].values.astype(float) - 1.0)))))
    df_sh = pd.DataFrame([
        dict(set=d.get("set"), dp=d.get("dp"), mesh=d.get("mesh_name"), D=d.get("D"), r=d.get("r"),
             avg=d.get("vm_fil_avg"), unavg=d.get("vm_fil_unavg"), ip=d.get("vm_fil_ip"))
        for d in sh_recs if d.get("status") == "Done" and d.get("set") in ("test", "pool")
    ])
    ref_s = df_sh[df_sh["mesh"] == "REF"].set_index(["set", "dp"])
    for mesh in ["ORD1", "ORDhalf"]:
        om = df_sh[df_sh["mesh"] == mesh].set_index(["set", "dp"])
        common = om.index.intersection(ref_s.index)
        om_c, ref_c = om.loc[common], ref_s.loc[common]
        for metric in ["avg", "unavg", "ip"]:
            yO, yR = om_c[metric].values.astype(float), ref_c[metric].values.astype(float)
            rel, log_e = 100.0 * (yO / yR - 1.0), 100.0 * np.log(yO / yR)
            im = int(np.argmin(rel))
            bias_rows.append(dict(scope="shaft_S1S2_599", n=len(common), mesh=mesh, metric=f"vm_fil_{metric}",
                                  rms_log_pct=float(np.sqrt(np.mean(log_e ** 2))),
                                  mean_rel_pct=float(np.mean(rel)), median_rel_pct=float(np.median(rel)),
                                  min_rel_pct=float(np.min(rel)), min_log_pct=float(np.min(log_e)),
                                  max_rel_pct=float(np.max(rel)), worst_t=float(om_c.iloc[im]["D"]),
                                  worst_r=float(om_c.iloc[im]["r"]),
                                  min_rel_vs_REF2avg_pct=float(np.min(100.0 * (yO / ref_c["avg"].values.astype(float) - 1.0)))))
    pd.DataFrame(bias_rows).to_csv(os.path.join(out_dir, "check5_stress_extraction_bias.csv"), index=False)

    n_pts = [dict(dp=dp, mesh=mesh,
                  sd_avg=100.0 * float(np.std(np.log(g["avg"].values.astype(float)), ddof=1)),
                  sd_unavg=100.0 * float(np.std(np.log(g["unavg"].values.astype(float)), ddof=1)),
                  sd_ip=100.0 * float(np.std(np.log(g["ip"].values.astype(float)), ddof=1)))
             for (dp, mesh), g in df_br[df_br["set"] == "noise40"].groupby(["dp", "mesh"]) if len(g) >= 2]
    n_sum = []
    for mesh, g in pd.DataFrame(n_pts).groupby("mesh"):
        sa, su, si = math.sqrt(float(np.mean(g.sd_avg ** 2))), math.sqrt(float(np.mean(g.sd_unavg ** 2))), math.sqrt(float(np.mean(g.sd_ip ** 2)))
        n_sum.append(dict(mesh=mesh, n_points=len(g), remesh_sd_avg_pct=sa, remesh_sd_unavg_pct=su,
                          remesh_sd_ip_pct=si, ratio_unavg_to_avg=su / sa, ratio_ip_to_avg=si / sa))
    pd.DataFrame(n_sum).to_csv(os.path.join(out_dir, "check5_stress_extraction_noise40.csv"), index=False)
    print(f"[Check 5] Done: {len(bias_rows)} bias rows + {len(n_sum)} noise40 rows.")


# ------------------------------------------------------------------------------
# CHECK 6: Gmsh HighOrder Optimization (ho_moved_nodes > 0) Stats & B_eff
# ------------------------------------------------------------------------------
def check6_ho_opt(out_dir, br_recs, sh_recs):
    br_df = pd.DataFrame([
        dict(geometry="Bracket", stage=d.get("stage"),
             set=d.get("set", d.get("key", "").split("|")[1] if "|" in d.get("key", "") else ""),
             dp=int(d.get("case", d.get("key", "").split("|")[2] if len(d.get("key", "").split("|")) > 2 else -1)),
             mesh=d.get("mesh_name"), t=d.get("t"), r=d.get("r"),
             ho_moved=d.get("ho_moved_nodes", 0), minjac_before=d.get("minjac_before_ho"), minjac_after=d.get("minjac"))
        for d in br_recs if d.get("status") == "Done" and "mesh_name" in d
    ])
    sh_df = pd.DataFrame([
        dict(geometry="Shaft", stage=d.get("stage"), set=d.get("set"), dp=d.get("dp"),
             mesh=d.get("mesh_name"), t=d.get("D"), r=d.get("r"),
             ho_moved=d.get("ho_moved_nodes", 0), minjac_before=d.get("minjac_before_ho"), minjac_after=d.get("minjac"))
        for d in sh_recs if d.get("status") == "Done"
    ])
    ho_rows = []
    for geom, gdf in [("Bracket", br_df), ("Shaft", sh_df)]:
        for mesh, mg in list(gdf.groupby("mesh")) + [("ALL_TOTAL", gdf)]:
            tr = mg[mg["ho_moved"] > 0]
            ho_rows.append(dict(
                geometry=geom, mesh=mesh, total_runs=len(mg), ho_moved_gt0_n=len(tr),
                ho_moved_gt0_pct=100.0 * len(tr) / len(mg),
                moved_nodes_med=float(tr["ho_moved"].median()) if len(tr) else 0.0,
                moved_nodes_max=int(tr["ho_moved"].max()) if len(tr) else 0,
                t_or_D_min_trig=float(tr["t"].min()) if len(tr) else np.nan,
                t_or_D_med_trig=float(tr["t"].median()) if len(tr) else np.nan,
                t_or_D_max_trig=float(tr["t"].max()) if len(tr) else np.nan,
                r_min_trig=float(tr["r"].min()) if len(tr) else np.nan,
                r_med_trig=float(tr["r"].median()) if len(tr) else np.nan,
                r_max_trig=float(tr["r"].max()) if len(tr) else np.nan,
                minjac_before_min=float(tr["minjac_before"].min()) if len(tr) else np.nan,
                minjac_after_min=float(tr["minjac_after"].min()) if len(tr) else np.nan,
            ))
    pd.DataFrame(ho_rows).to_csv(os.path.join(out_dir, "check6_ho_moved_nodes_summary.csv"), index=False)

    df_full = Dm.normalize(Dm.load_full(os.path.join(BRACKET_DIR, "results")))
    ho_map = br_df[br_df["set"].isin(["pool", "test"])].set_index(["set", "dp", "mesh"])["ho_moved"]
    sens = []
    for out in ["stress", "deform"]:
        for mesh in ["ORD1", "ORDhalf", "ORDauto", "ORDquarter"]:
            Xrp, Yp, dpp = Dm.wide(df_full, "pool", [mesh, "REF2"], out)
            Xrt, Yt, dpt = Dm.wide(df_full, "test", [mesh, "REF2"], out)
            Xp, zOp, zRp = Dm.scale(Xrp), np.log(Yp[mesh]), np.log(Yp["REF2"])
            Xt, zOt, zRt = Dm.scale(Xrt), np.log(Yt[mesh]), np.log(Yt["REF2"])
            be_all = St.beff(Xp, zOp, zRp, Xt, seed=0)
            kp = np.array([(ho_map.get(("pool", dp, mesh), 0) == 0) and (ho_map.get(("pool", dp, "REF2"), 0) == 0) for dp in dpp])
            kt = np.array([(ho_map.get(("test", dp, mesh), 0) == 0) and (ho_map.get(("test", dp, "REF2"), 0) == 0) for dp in dpt])
            be_cl = St.beff(Xp[kp], zOp[kp], zRp[kp], Xt[kt], seed=0) if (~kp).any() or (~kt).any() else be_all
            sens.append(dict(out=out, mesh=mesh, n_pool_dropped=int((~kp).sum()), n_test_dropped=int((~kt).sum()),
                             B_eff_all_pct=be_all["B_eff"], B_eff_no_ho_pct=be_cl["B_eff"],
                             delta_B_eff_pp=be_cl["B_eff"] - be_all["B_eff"],
                             rel_change_pct=100.0 * (be_cl["B_eff"] / be_all["B_eff"] - 1.0),
                             raw_test_rms_all_pct=St.rms(zOt - zRt), raw_test_rms_no_ho_pct=St.rms(zOt[kt] - zRt[kt])))
    pd.DataFrame(sens).to_csv(os.path.join(out_dir, "check6_ho_beff_sensitivity.csv"), index=False)
    print(f"[Check 6] Done: {len(ho_rows)} HO summary rows + {len(sens)} B_eff sensitivity rows.")


# ------------------------------------------------------------------------------
# CHECK 7: Control A 80/20 + TOST 90% CI & Bonferroni 98.75% CI
# ------------------------------------------------------------------------------
def check7_controlA_and_tost(out_dir):
    ca = pd.read_csv(os.path.join(BRACKET_DIR, "results", "controlA", "control_A.csv"))
    a_o = ca[(ca["set"].isin(["pool", "test"])) & (ca["mesh"] == "ORD1")].sort_values(["set", "cp"]).reset_index(drop=True)
    a_r = ca[(ca["set"].isin(["pool", "test"])) & (ca["mesh"] == "REF2")].sort_values(["set", "cp"]).reset_index(drop=True)
    X_all = np.c_[(a_o["theta_deg"].values + 60.0) / 120.0, (a_o["phi_deg"].values + 30.0) / 60.0]
    ca_rows = []
    for out_name, col in [("stress", "vm_fil_avg"), ("deform", "max_def")]:
        zO_all, zR_all = np.log(a_o[col].values), np.log(a_r[col].values)
        mp, mt = (a_o["set"] == "pool").values, (a_o["set"] == "test").values
        p_fr = Mo.GP(2, noise=True).fit(X_all[mp], zO_all[mp], seed=0).predict(X_all[mt])
        ca_rows.append(dict(output=out_name, protocol="ControlA_frozen_300_200", n_train=300, n_test=200,
                            e_app_med_pct=St.rms(p_fr - zO_all[mt]), e_app_q25_pct=np.nan, e_app_q75_pct=np.nan,
                            e_true_med_pct=St.rms(p_fr - zR_all[mt]), e_true_q25_pct=np.nan, e_true_q75_pct=np.nan))
        b_o = ca[(ca["set"] == "B") & (ca["mesh"] == "ORD1")].reset_index(drop=True)
        b_r = ca[(ca["set"] == "B") & (ca["mesh"] == "REF2")].reset_index(drop=True)
        Xb = np.c_[(b_o["theta_deg"].values + 60.0) / 120.0, (b_o["phi_deg"].values + 30.0) / 60.0]
        p_b80 = Mo.GP(2, noise=True).fit(Xb[:80], np.log(b_o[col].values[:80]), seed=0).predict(Xb[80:])
        ca_rows.append(dict(output=out_name, protocol="ControlA_fixed_on_B_angles_80_20", n_train=80, n_test=20,
                            e_app_med_pct=St.rms(p_b80 - np.log(b_o[col].values[80:])), e_app_q25_pct=np.nan, e_app_q75_pct=np.nan,
                            e_true_med_pct=St.rms(p_b80 - np.log(b_r[col].values[80:])), e_true_q25_pct=np.nan, e_true_q75_pct=np.nan))
        rng, ea, et = np.random.default_rng(2026), [], []
        for rep in range(50):
            perm = rng.permutation(len(X_all))
            tr, te = perm[:80], perm[80:100]
            pr = Mo.GP(2, noise=True).fit(X_all[tr], zO_all[tr], seed=rep).predict(X_all[te])
            ea.append(St.rms(pr - zO_all[te])); et.append(St.rms(pr - zR_all[te]))
        ca_rows.append(dict(output=out_name, protocol="ControlA_50x_random_80_20", n_train=80, n_test=20,
                            e_app_med_pct=float(np.median(ea)), e_app_q25_pct=float(np.percentile(ea, 25)),
                            e_app_q75_pct=float(np.percentile(ea, 75)), e_true_med_pct=float(np.median(et)),
                            e_true_q25_pct=float(np.percentile(et, 25)), e_true_q75_pct=float(np.percentile(et, 75))))
    h3 = pd.read_csv(os.path.join(BRACKET_DIR, "final_report", "tables", "H3_control.csv"))
    br = h3[h3["case"] == "B_same_mesh_validation"].iloc[0]
    ca_rows.append(dict(output="stress", protocol="ControlB_remeshed_frozen_80_20", n_train=80, n_test=20,
                        e_app_med_pct=float(br["e_app"]), e_app_q25_pct=np.nan, e_app_q75_pct=np.nan,
                        e_true_med_pct=float(br["e_true"]), e_true_q25_pct=np.nan, e_true_q75_pct=np.nan))
    pd.DataFrame(ca_rows).to_csv(os.path.join(out_dir, "check7_controlA_80_20.csv"), index=False)

    # Unified 8-comparison TOST 90% + Bonferroni 98.75% CI table
    br_c98 = pd.read_csv(os.path.join(BRACKET_DIR, "addendum_1202", "2f_ci9875", "H2_confirmatory_ci9875.csv"))
    sh_al = pd.read_csv(os.path.join(SHAFT_DIR, "analysis_out", "tables", "H2_al.csv"))
    sh_df = SD.load(os.path.join(SHAFT_DIR, "results"))
    _, Yt_sh, _ = SD.wide(sh_df, "test", ["ORD1", "REF2"], "stress")
    zRt_sh = np.log(Yt_sh["REF2"])
    all8 = [dict(geometry="Bracket", out=r["out"], train_mesh=r["train_mesh"], method=r["method"], gp=r["gp"], n=int(r["n"]),
                 benefit_apparent_pct=100.0 * r["benefit_apparent"], benefit_true_pct=100.0 * r["benefit_true"],
                 ci95_lo_pct=100.0 * r["ci95_lo"], ci95_hi_pct=100.0 * r["ci95_hi"],
                 ci90_lo_pct=100.0 * r["ci90_lo"], ci90_hi_pct=100.0 * r["ci90_hi"],
                 ci9875_lo_pct=100.0 * r["ci9875_lo"], ci9875_hi_pct=100.0 * r["ci9875_hi"],
                 p_raw=float(r["p"]), equiv_90_uncorrected=bool(r["equiv_90_uncorrected"]),
                 equiv_9875_bonf8=bool(r["equiv_9875_bonferroni8"])) for _, r in br_c98.iterrows()]
    for mesh_tag in ["REF2", "ORD1"]:
        cpath = sorted(glob.glob(os.path.join(SHAFT_DIR, "analysis_out", "cache", f"al_stress_{mesh_tag}_*.pkl")))[0]
        res = pickle.load(open(cpath, "rb"))
        Es = np.array([(r["preds"][100] - zRt_sh) ** 2 for r in res if r["method"] == "mepe" and r["gp"] == "GPint"])
        Er = np.array([(r["preds"][100] - zRt_sh) ** 2 for r in res if r["method"] == "random" and r["gp"] == "GPint"])
        rng, R, N, B = np.random.default_rng(1), Es.shape[0], Es.shape[1], 10000
        stat = lambda ri, ti: float(np.mean(np.log(np.sqrt(Es[np.ix_(ri, ti)].mean(1)) / np.sqrt(Er[np.ix_(ri, ti)].mean(1)))))
        s0 = stat(np.arange(R), np.arange(N))
        bs = np.array([stat(rng.integers(0, R, R), rng.integers(0, N, N)) for _ in range(B)])
        lo95, hi95 = np.percentile(bs, [2.5, 97.5])
        lo90, hi90 = np.percentile(bs, [5.0, 95.0])
        lo9875, hi9875 = np.percentile(bs, [0.625, 99.375])
        pv = max(min(2 * min(np.mean(bs <= 0), np.mean(bs >= 0)), 1.0), 1.0 / B)
        alr = sh_al[(sh_al.out == "stress") & (sh_al.train_mesh == mesh_tag) & (sh_al.gp == "GPint") & (sh_al.n == 100) & (sh_al.method == "mepe")].iloc[0]
        all8.append(dict(geometry="Shaft", out="stress", train_mesh=mesh_tag, method="mepe", gp="GPint", n=100,
                         benefit_apparent_pct=100.0 * alr["benefit_apparent"], benefit_true_pct=100.0 * (math.exp(s0) - 1),
                         ci95_lo_pct=100.0 * (math.exp(lo95) - 1), ci95_hi_pct=100.0 * (math.exp(hi95) - 1),
                         ci90_lo_pct=100.0 * (math.exp(lo90) - 1), ci90_hi_pct=100.0 * (math.exp(hi90) - 1),
                         ci9875_lo_pct=100.0 * (math.exp(lo9875) - 1), ci9875_hi_pct=100.0 * (math.exp(hi9875) - 1),
                         p_raw=pv, equiv_90_uncorrected=bool(math.exp(lo90) - 1 >= -0.10 and math.exp(hi90) - 1 <= 0.10),
                         equiv_9875_bonf8=bool(math.exp(lo9875) - 1 >= -0.10 and math.exp(hi9875) - 1 <= 0.10)))
    df8 = pd.DataFrame(all8); df8["p_holm8"] = St.holm(df8["p_raw"].values)
    df8.to_csv(os.path.join(out_dir, "check7_tost_ci90_ci9875_all8.csv"), index=False)
    pd.read_csv(os.path.join(BRACKET_DIR, "addendum_1202", "2d_ci90", "H2_al_ci90.csv")).to_csv(
        os.path.join(out_dir, "check7_bracket_H2_al_all90_ci90.csv"), index=False)
    print("[Check 7] Done: Control A 80/20 + unified 8-test TOST/98.75% CI tables.")


# ------------------------------------------------------------------------------
# CHECK 8: 4D Bracket ARD + Sobol Sensitivity + Deform sigma_diff Diagnosis
# ------------------------------------------------------------------------------
def _sobol(predict_fn, dim=4, n_base=16384, seed=42):
    AB = qmc.Sobol(d=2 * dim, scramble=True, seed=seed).random(n_base)
    A_, B_ = AB[:, :dim], AB[:, dim:]
    fA, fB = predict_fn(A_), predict_fn(B_)
    varY = np.var(np.r_[fA, fB], ddof=1)
    S1, ST = np.zeros(dim), np.zeros(dim)
    for j in range(dim):
        ABj = A_.copy(); ABj[:, j] = B_[:, j]
        fABj = predict_fn(ABj)
        S1[j] = float(np.mean(fB * (fABj - fA)) / varY)
        ST[j] = float(0.5 * np.mean((fA - fABj) ** 2) / varY)
    return S1, ST


def _diag_deform_mesh(mesh, df_full):
    Xrp, Yp, _ = Dm.wide(df_full, "pool", [mesh, "REF2"], "deform")
    Xrt, Yt, _ = Dm.wide(df_full, "test", [mesh, "REF2"], "deform")
    Xp, zOp, zRp = Dm.scale(Xrp), np.log(Yp[mesh]), np.log(Yp["REF2"])
    Xt, zOt, zRt = Dm.scale(Xrt), np.log(Yt[mesh]), np.log(Yt["REF2"])
    d_pool, d_test = zOp - zRp, zOt - zRt
    gd_fr = St.fit_noise_gp(Xp, d_pool, seed=0, restarts=4)
    gO_fr, gR_fr = St.fit_noise_gp(Xp, zOp, seed=0, restarts=4), St.fit_noise_gp(Xp, zRp, seed=0, restarts=4)
    best_gp, best_lml = gd_fr, float(gd_fr.log_marginal_likelihood_value_)
    for i, (ls0, wk0) in enumerate([(np.array([0.3, 0.3, 1.0, 1.0]), 1e-6), (np.array([0.5, 0.5, 2.0, 2.0]), 1e-5),
                                    (np.array([1.0, 1.0, 5.0, 5.0]), 1e-4), (np.array([0.1, 0.1, 0.5, 0.5]), 1e-7)]):
        g_try = GPR(C(1.0, (1e-3, 1e3)) * Matern(ls0, (1e-3, 1e3), nu=2.5) + Wk(wk0, (1e-10, 1.0)),
                    normalize_y=True, n_restarts_optimizer=3, random_state=200 + i).fit(Xp, d_pool)
        if float(g_try.log_marginal_likelihood_value_) > best_lml:
            best_lml, best_gp = float(g_try.log_marginal_likelihood_value_), g_try
    Bs_fr, Bs_b = St.rms(gd_fr.predict(Xt)), St.rms(best_gp.predict(Xt))
    sO, sR = 100.0 * St.noise_sd(gO_fr), 100.0 * St.noise_sd(gR_fr)
    return dict(mesh=mesh, d_pool_rms_pct=St.rms(d_pool), d_pool_std_pct=100.0 * float(np.std(d_pool)),
                d_pool_mean_pct=100.0 * float(np.mean(d_pool)), sigma_O_pct=sO, sigma_R_pct=sR,
                frozen_sigma_diff_pct=100.0 * St.noise_sd(gd_fr), frozen_LML=float(gd_fr.log_marginal_likelihood_value_),
                frozen_k1_const=float(gd_fr.kernel_.k1.k1.constant_value),
                frozen_LS=str(np.round(gd_fr.kernel_.k1.k2.length_scale, 3).tolist()),
                frozen_wk_noise_level=float(gd_fr.kernel_.k2.noise_level),
                frozen_Bs_pct=Bs_fr, frozen_test_rmse_pct=St.rms(gd_fr.predict(Xt) - d_test),
                best_sigma_diff_pct=100.0 * St.noise_sd(best_gp), best_LML=best_lml,
                best_k1_const=float(best_gp.kernel_.k1.k1.constant_value),
                best_LS=str(np.round(best_gp.kernel_.k1.k2.length_scale, 3).tolist()),
                best_wk_noise_level=float(best_gp.kernel_.k2.noise_level),
                best_Bs_pct=Bs_b, best_test_rmse_pct=St.rms(best_gp.predict(Xt) - d_test),
                Beff_frozen_pct=math.sqrt(max(Bs_fr ** 2 + sR ** 2 - sO ** 2, 0.0)),
                Beff_best_pct=math.sqrt(max(Bs_b ** 2 + sR ** 2 - sO ** 2, 0.0)),
                raw_test_rms_pct=St.rms(d_test))


def check8_ard_sobol_and_sigmadiff(out_dir, n_jobs=4):
    df_full = Dm.normalize(Dm.load_full(os.path.join(BRACKET_DIR, "results")))
    vars_4d = ["t", "r", "d", "xh"]
    ard_rows = []
    for tname, out, mode in [("REF2_stress_log", "stress", "ref_log"), ("REF2_stress_raw", "stress", "ref_raw"),
                             ("REF2_deform_log", "deform", "ref_log"), ("REF2_deform_raw", "deform", "ref_raw"),
                             ("ORD1_stress_bias_log", "stress", "bias_log"), ("ORD1_deform_bias_log", "deform", "bias_log")]:
        Xrp, Yp, _ = Dm.wide(df_full, "pool", ["ORD1", "REF2"], out)
        Xrt, Yt, _ = Dm.wide(df_full, "test", ["ORD1", "REF2"], out)
        Xp, Xt = Dm.scale(Xrp), Dm.scale(Xrt)
        yp, yt = (np.log(Yp["REF2"]), np.log(Yt["REF2"])) if mode == "ref_log" else (
            (Yp["REF2"], Yt["REF2"]) if mode == "ref_raw" else (np.log(Yp["ORD1"]) - np.log(Yp["REF2"]), np.log(Yt["ORD1"]) - np.log(Yt["REF2"])))
        gp = St.fit_noise_gp(Xp, yp, seed=0, restarts=6)
        r2 = 1.0 - float(np.sum((yt - gp.predict(Xt)) ** 2) / np.sum((yt - yt.mean()) ** 2))
        ls = gp.kernel_.k1.k2.length_scale
        S1, ST = _sobol(gp.predict, dim=4, n_base=16384, seed=42)
        for j, vn in enumerate(vars_4d):
            ard_rows.append(dict(target=tname, param=vn, ard_lengthscale=float(ls[j]),
                                 inv_ls_norm=float((1.0 / ls[j]) / np.sum(1.0 / ls)),
                                 sobol_S1=S1[j], sobol_ST=ST[j], test_R2=r2, gp_noise_sd=St.noise_sd(gp)))
    pd.DataFrame(ard_rows).to_csv(os.path.join(out_dir, "check8_bracket_ard_sobol.csv"), index=False)

    diag_rows = Parallel(n_jobs=min(n_jobs, 4))(delayed(_diag_deform_mesh)(m, df_full) for m in ["ORD1", "ORDhalf", "ORDauto", "ORDquarter"])
    pd.DataFrame(diag_rows).to_csv(os.path.join(out_dir, "check8_deform_sigma_diff_diagnosis.csv"), index=False)
    print(f"[Check 8] Done: {len(ard_rows)} ARD/Sobol rows + {len(diag_rows)} deform sigma_diff diagnosis rows.")


# ------------------------------------------------------------------------------
# CHECK 9: H6 Welch-Satterthwaite DOF Post-Hoc Comparison (Bracket & Shaft)
# ------------------------------------------------------------------------------
def _spot_draws_ws(rng, k, draws, U_n, ex, v, frac, fpc, app2, alloc_high):
    est, var, dof_ws = np.empty(draws), np.empty(draws), np.empty(draws)
    if v is None:
        for i in range(draws):
            x = ex[rng.choice(U_n, k, replace=False)]
            est[i] = app2 + x.mean()
            var[i] = x.var(ddof=1) / k * ((1.0 - k / U_n) if fpc else 1.0)
            dof_ws[i] = k - 1
        return est, var, float(k - 1), dof_ws
    hi = v >= np.quantile(v, 1.0 - frac)
    ih, il = np.where(hi)[0], np.where(~hi)[0]
    Nh, Nl = len(ih), len(il); Wh = Nh / U_n
    kh = max(2, int(round(alloc_high * k))); kl = max(2, k - kh)
    if kh > Nh or kl > Nl:
        return None
    fh, fl = ((1.0 - kh / Nh) if fpc else 1.0), ((1.0 - kl / Nl) if fpc else 1.0)
    for i in range(draws):
        xh, xl = ex[rng.choice(ih, kh, replace=False)], ex[rng.choice(il, kl, replace=False)]
        est[i] = app2 + Wh * xh.mean() + (1.0 - Wh) * xl.mean()
        vh, vl = (Wh ** 2) * xh.var(ddof=1) / kh * fh, ((1.0 - Wh) ** 2) * xl.var(ddof=1) / kl * fl
        vtot = vh + vl; var[i] = vtot
        den = (vh ** 2) / (kh - 1) + (vl ** 2) / (kl - 1)
        dof_ws[i] = (vtot ** 2) / den if (den > 0.0 and vtot > 0.0) else float(kh + kl - 2)
    return est, var, float(kh + kl - 2), dof_ws


def _h6_geom(geom_name, df, plan, cache_dir, outputs, meshes, ks=(20, 40)):
    H = plan["H6"]
    frac, alloc, fpc, draws, n_train = H["strata_high_fraction"], H.get("alloc_high", 0.5), H.get("fpc", True), H["draws"], H["n_train"]
    wide_fn = SD.wide if geom_name == "Shaft" else Dm.wide
    ctx = type("C", (), {"df": df, "plan": plan})()
    rows = []
    for out in outputs:
        for mesh in meshes:
            cf = glob.glob(os.path.join(cache_dir, f"h1v22_{out}_{mesh}_*.pkl"))
            if not cf:
                continue
            preds = {(r["kind"], r["n"], r["rep"]): dict(test=r["pred"], pool=r["pred_pool"], idx=r["idx"])
                     for r in pickle.load(open(cf[0], "rb"))}
            Xrt, Yt, dpt = wide_fn(df, "test", [mesh, "REF2"], out)
            Xrp, Yp, dpp = wide_fn(df, "pool", [mesh, "REF2"], out)
            zO = np.r_[np.log(Yp[mesh]), np.log(Yt[mesh])]
            zR = np.r_[np.log(Yp["REF2"]), np.log(Yt["REF2"])]
            ind = A.h6_indicators(ctx, out, mesh, dpp, dpt, np.vstack([Xrp, Xrt]))
            for kind in plan["surrogates"]:
                for rep in range(plan["reps"]):
                    pr = preds.get((kind, n_train, rep))
                    if pr is None:
                        continue
                    p = np.r_[pr["pool"], pr["test"]]
                    U = np.setdiff1d(np.arange(len(p)), pr["idx"])
                    app2_U = float(np.mean((p[U] - zO[U]) ** 2))
                    tr = math.sqrt(float(np.mean((p[U] - zR[U]) ** 2)))
                    exU = ((p - zR) ** 2 - (p - zO) ** 2)[U]
                    designs = {"random": None, **{"strat_" + nm: v[U] for nm, v in ind.items()}}
                    for k in ks:
                        for dname, v in designs.items():
                            res = _spot_draws_ws(np.random.default_rng([1000 + rep, k, len(dname)]),
                                                 k, draws, len(U), exU, v, frac, fpc, app2_U, alloc)
                            if res is None:
                                continue
                            est, var, dof_fix, dof_ws = res
                            sd = np.sqrt(np.maximum(var, 0.0))
                            q_f, q_w = tdist.ppf(0.95, dof_fix), tdist.ppf(0.95, dof_ws)
                            lo_f, hi_f = np.sqrt(np.maximum(est - q_f * sd, 0.0)), np.sqrt(np.maximum(est + q_f * sd, 0.0))
                            lo_w, hi_w = np.sqrt(np.maximum(est - q_w * sd, 0.0)), np.sqrt(np.maximum(est + q_w * sd, 0.0))
                            rows.append(dict(geometry=geom_name, out=out, mesh=mesh, kind=kind, rep=rep, k=k, design=dname,
                                             cov_fixed=float(np.mean((lo_f <= tr) & (tr <= hi_f))),
                                             wid_fixed=100.0 * float(np.mean(hi_f - lo_f)),
                                             cov_ws=float(np.mean((lo_w <= tr) & (tr <= hi_w))),
                                             wid_ws=100.0 * float(np.mean(hi_w - lo_w)),
                                             dof_fixed=dof_fix, dof_ws_med=float(np.median(dof_ws)),
                                             dof_ws_q10=float(np.percentile(dof_ws, 10))))
    s = pd.DataFrame(rows).groupby(["geometry", "out", "mesh", "kind", "k", "design"]).agg(
        cov_fixed=("cov_fixed", "mean"), wid_fixed=("wid_fixed", "mean"),
        cov_ws=("cov_ws", "mean"), wid_ws=("wid_ws", "mean"),
        dof_fixed=("dof_fixed", "first"), dof_ws_med=("dof_ws_med", "median"), dof_ws_q10=("dof_ws_q10", "median")
    ).reset_index()
    s["delta_cov_pp"] = 100.0 * (s["cov_ws"] - s["cov_fixed"])
    s["wid_ratio_ws_over_fix"] = s["wid_ws"] / s["wid_fixed"]
    return s


def check9_h6_ws(out_dir):
    br_plan = json.load(open(os.path.join(BRACKET_DIR, "analysis", "plan.json")))
    br_df = Dm.normalize(Dm.load_full(os.path.join(BRACKET_DIR, "results")))
    s_br = _h6_geom("Bracket", br_df, br_plan, os.path.join(BRACKET_DIR, "final_report", "cache"),
                    ["stress", "deform"], ["ORD1", "ORDhalf", "ORDauto"])
    sh_plan = json.load(open(os.path.join(SHAFT_DIR, "analysis_out", "plan_effective.json")))
    sh_df = SD.load(os.path.join(SHAFT_DIR, "results"))
    s_sh = _h6_geom("Shaft", sh_df, sh_plan, os.path.join(SHAFT_DIR, "analysis_out", "cache"),
                    ["stress"], ["ORD1", "ORDhalf"])
    all_s = pd.concat([s_br, s_sh], ignore_index=True)
    all_s.to_csv(os.path.join(out_dir, "check9_h6_welch_satterthwaite.csv"), index=False)
    print(f"[Check 9] Done: {len(all_s)} H6 Welch-Satterthwaite comparison rows.")


def main():
    ap = argparse.ArgumentParser(description="Run Post-Hoc Sensitivity Verification Suite (Checks 1–9).")
    ap.add_argument("--checks", default="all", help="Comma-separated check numbers (e.g. 1,2,3) or 'all'.")
    ap.add_argument("--out", default=DEFAULT_OUT, help="Output directory for CSVs and kt_bench_runs/.")
    ap.add_argument("--jobs", type=int, default=8, help="Parallel workers for Checks 4 and 8.")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    sel = set(range(1, 10)) if args.checks.strip().lower() == "all" else {int(x) for x in args.checks.split(",")}

    t0 = time.time()
    br_recs = sh_recs = None
    if sel & {5, 6}:
        print("Loading raw bracket (6,611) & shaft (1,866) JSON archives (read-only)...")
        br_recs = load_all_jsons(os.path.join(BRACKET_DIR, "results"))
        sh_recs = load_all_jsons(os.path.join(SHAFT_DIR, "results"))

    if 1 in sel: check1_shaft_kt(args.out)
    if 2 in sel: check2_shaft_h4(args.out)
    if 3 in sel: check3_shaft_gpnug(args.out)
    if 4 in sel: check4_resplits(args.out, n_jobs=args.jobs)
    if 5 in sel: check5_stress_metrics(args.out, br_recs, sh_recs)
    if 6 in sel: check6_ho_opt(args.out, br_recs, sh_recs)
    if 7 in sel: check7_controlA_and_tost(args.out)
    if 8 in sel: check8_ard_sobol_and_sigmadiff(args.out, n_jobs=args.jobs)
    if 9 in sel: check9_h6_ws(args.out)
    print(f"All selected checks {sorted(sel)} finished in {time.time() - t0:.1f}s -> {args.out}")


if __name__ == "__main__":
    main()
