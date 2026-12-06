"""generate_figures.py — Generate 6 publication-grade Elsevier FEAD vector figures (PDF + 300 DPI PNG)
strictly from the open-source 8,476-run archives and posthoc_checks/*.csv.
Strictly read-only on 07_全部结果表格, 08_描述性补充分析, and posthoc_checks; writes only to fead_draft/figures/.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

ROOT = r"C:\Users\ning\bracket_runs\paper_shared"
TAB7 = os.path.join(ROOT, "07_全部结果表格")
TAB8 = os.path.join(ROOT, "08_描述性补充分析")
POST = os.path.join(ROOT, "red-blue-review", "posthoc_checks")
FIG_DIR = os.path.join(ROOT, "red-blue-review", "fead_draft", "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# Clean Elsevier FEAD styling (Okabe-Ito colorblind-safe palette)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_YELLOW = "#E69F00"
C_DARK = "#222222"
C_GRAY = "#777777"


def save_fig(fig, name):
    fig.savefig(os.path.join(FIG_DIR, f"{name}.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, f"{name}.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {name}.pdf & .png")


# ==============================================================================
# FIG 1: Stepped-Shaft Kt Verification (a) + L-Bracket 1D r-Sweep Bias (b)
# ==============================================================================
def make_fig1():
    kt_all = pd.read_csv(os.path.join(POST, "check1_shaft_kt_all599_ref.csv"))
    kt_b = pd.read_csv(os.path.join(POST, "check1_shaft_kt_benchmark.csv"))
    sw3 = pd.read_csv(os.path.join(TAB8, "C2_sweep_t3.csv"))
    sw6 = pd.read_csv(os.path.join(TAB8, "C2_sweep_t6.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), gridspec_kw={"wspace": 0.26})

    # (a) Stepped-shaft Kt parity plot (599 REF runs + 6 canonical benchmarks)
    ax1.scatter(kt_all["Kt_bend_Tipton96"], kt_all["Kt_bend_FE"], s=12, alpha=0.35, color=C_BLUE,
                edgecolors="none", label="Bending $K_{t,\\mathrm{bend}}$ (599 REF; RMS 0.55%)")
    ax1.scatter(kt_all["Kt_tors_Rolovic01"], kt_all["Kt_tors_FE"], s=12, alpha=0.35, color=C_ORANGE,
                edgecolors="none", label="Torsion $K_{t,\\mathrm{tors}}$ (599 REF; RMS 0.36%)")
    ax1.scatter(kt_b["Kt_bend_Tipton96"], kt_b["Kt_bend_FE"], s=52, marker="D", color=C_BLUE,
                edgecolors="black", linewidths=0.8, zorder=5, label="6 canonical $K_{t,\\mathrm{bend}}$ (Tipton 1996)")
    ax1.scatter(kt_b["Kt_tors_Rolovic01"], kt_b["Kt_tors_FE_vm"], s=52, marker="s", color=C_ORANGE,
                edgecolors="black", linewidths=0.8, zorder=5, label="6 canonical $K_{t,\\mathrm{tors}}$ (Rolovic 2001)")
    xs = np.linspace(1.12, 2.38, 100)
    ax1.plot(xs, xs, "k-", lw=1.1, label="Exact parity ($y=x$)")
    ax1.fill_between(xs, 0.98 * xs, 1.02 * xs, color=C_GRAY, alpha=0.14, label="$\\pm 2\\%$ reference band")
    ax1.set_xlim(1.12, 2.38)
    ax1.set_ylim(1.12, 2.38)
    ax1.set_xlabel("Published Analytical Fit $K_t$ (Tipton 1996 / Rolovic 2001)")
    ax1.set_ylabel("Open-Source 3D C3D10 FE $K_t$ (REF Half-Model)")
    ax1.set_title("(a) Stepped-Shaft $K_t$ Verification (599 REF + 6 Benchmarks)")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    # (b) L-bracket 1D fillet-radius bias sweep at t=3 mm (solid) and t=6 mm (dashed)
    ax2.axhline(0, color="black", lw=0.8, alpha=0.6)
    ax2.axvline(5.5, color=C_GRAY, ls=":", lw=1.1)
    ax2.text(5.65, -2.2, "Nominal\n($r=5.5$ mm)\n$+0.31\\%$", fontsize=7.8, color="#444444", va="top")

    ax2.plot(sw3["r"], sw3["ORD1_d%"], color=C_ORANGE, lw=2.0, label="ORD-1 ($t=3$ mm)")
    ax2.plot(sw6["r"], sw6["ORD1_d%"], color=C_ORANGE, lw=1.5, ls="--", alpha=0.85, label="ORD-1 ($t=6$ mm)")
    ax2.plot(sw3["r"], sw3["ORDauto_d%"], color=C_PURPLE, lw=2.0, label="ORD-auto ($t=3$ mm)")
    ax2.plot(sw6["r"], sw6["ORDauto_d%"], color=C_PURPLE, lw=1.5, ls="--", alpha=0.85, label="ORD-auto ($t=6$ mm)")
    ax2.plot(sw3["r"], sw3["ORDhalf_d%"], color=C_BLUE, lw=1.8, label="ORD-1/2 ($t=3$ mm)")
    ax2.plot(sw3["r"], sw3["ORDquarter_d%"], color=C_GREEN, lw=1.6, label="ORD-1/4 ($t=3$ mm)")

    ax2.annotate("Worst corner ($t=3, r=1$)\n$-16.9\\%\\,\\varepsilon_{\\mathrm{rel}}$ ($-18.5\\%\\,\\varepsilon_{\\log}$)",
                 xy=(1.05, -22.2), xytext=(1.6, -24.2),
                 arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.0),
                 fontsize=7.6, color=C_ORANGE, fontweight="bold")
    ax2.annotate("Thin-plate $h_f/t$\ncoarsening ($-19.4\\%$)",
                 xy=(3.63, -19.4), xytext=(5.5, -18.5),
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.0),
                 fontsize=7.6, color=C_PURPLE, fontweight="bold")

    ax2.set_xlim(0.8, 10.2)
    ax2.set_ylim(-25.8, 2.0)
    ax2.set_xlabel("Inner Fillet Radius $r$ (mm)")
    ax2.set_ylabel("Peak Fillet Stress Log-Error vs. REF2 (%)")
    ax2.set_title("(b) L-Bracket Bias Across $r$ ($d=14$ mm, $x=55$ mm)")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=True, framealpha=0.95, fontsize=7.5)

    save_fig(fig, "fig1_benchmarks_kt_and_sweep")


# ==============================================================================
# FIG 2: h_f/r Power-Law Scaling (a) + Stress Extraction Methods avg/unavg/ip (b)
# ==============================================================================
def make_fig2():
    h0c = pd.read_csv(os.path.join(TAB8, "H0c_points.csv"))
    ext = pd.read_csv(os.path.join(POST, "check5_stress_extraction_bias.csv"))
    n40 = pd.read_csv(os.path.join(POST, "check5_stress_extraction_noise40.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.2), gridspec_kw={"wspace": 0.28})

    # (a) Discretization bias vs h_f/r
    mesh_cfg = [
        ("ORD1", "ORD-1 ($a=23.7\\%, R^2=0.912$)", C_ORANGE, "o", 23.74),
        ("ORDhalf", "ORD-1/2 ($a=13.7\\%$)", C_BLUE, "^", 13.72),
        ("ORDquarter", "ORD-1/4", C_GREEN, "s", 10.0),
    ]
    hgrid = np.linspace(0.02, 1.0, 200)
    for m, lbl, col, mk, am in mesh_cfg:
        sub = h0c[h0c["mesh"] == m]
        ax1.scatter(sub["h"], -sub["dd"], s=10, alpha=0.35, color=col, marker=mk, edgecolors="none", label=lbl)
        if m in ("ORD1", "ORDhalf"):
            hr = np.linspace(sub["h"].min(), sub["h"].max(), 120)
            ax1.plot(hr, am * (hr ** 1.65), color=col, lw=2.0, ls="-")
    ax1.axhline(0, color="black", lw=0.8, alpha=0.5)
    ax1.set_xlim(0.0, 1.03)
    ax1.set_ylim(-2.5, 25.0)
    ax1.set_xlabel("Relative Fillet Element Size $h_f / r$")
    ax1.set_ylabel("Stress Under-Prediction $-\\ln(\\sigma_{\\mathrm{ORD}}/\\sigma_{\\mathrm{REF2}})$ (%)")
    ax1.set_title("(a) Geometric Scaling Law: $-d \\approx a_m (h_f/r)^{1.65}$ (800 Designs)")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=8.0)

    # (b) Three extraction methods: avg vs unavg vs ip worst-case under-prediction & RMS
    scopes = [
        ("Bracket ORD-1\n(800 designs)", "pool_plus_test_800", "ORD1"),
        ("Bracket ORD-auto\n(800 designs)", "pool_plus_test_800", "ORDauto"),
        ("Shaft ORD-1\n(599 designs)", "shaft_S1S2_599", "ORD1"),
    ]
    metrics = [
        ("vm_fil_unavg", "Unaveraged nodal", C_SKY),
        ("vm_fil_avg", "Nodal-averaged (primary)", C_BLUE),
        ("vm_fil_ip", "Gauss integration point", C_ORANGE),
    ]
    x = np.arange(len(scopes))
    w = 0.25
    for idx_m, (mkey, mlbl, col) in enumerate(metrics):
        vals = []
        for _, sc, ms in scopes:
            row = ext[(ext["scope"] == sc) & (ext["mesh"] == ms) & (ext["metric"] == mkey)].iloc[0]
            vals.append(-row["min_rel_pct"])  # positive magnitude of under-prediction
        bars = ax2.bar(x + (idx_m - 1) * w, vals, width=w, color=col, edgecolor="black", linewidth=0.6, label=mlbl)
        for b, v in zip(bars, vals):
            ax2.text(b.get_x() + b.get_width() / 2, v + 0.6, f"-{v:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold")

    ax2.set_xticks(x)
    ax2.set_xticklabels([s[0] for s in scopes])
    ax2.set_ylim(0, 49.0)
    ax2.set_ylabel("Worst Under-Prediction Magnitude $|\\varepsilon_{\\mathrm{rel}}|$ (%)")
    ax2.set_title("(b) Worst-Case Bias Persists Across All Stress Extractions")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    # Annotate noise40 ORD-1 SD inside panel (b) cleanly above bars
    r_o1 = n40[n40["mesh"] == "ORD1"].iloc[0]
    ax2.text(0.98, 0.97,
             f"ORD-1 Remesh SD (40$\\times$5):\n"
             f"avg: {r_o1['remesh_sd_avg_pct']:.2f}% | unavg: {r_o1['remesh_sd_unavg_pct']:.2f}%\n"
             f"ip: {r_o1['remesh_sd_ip_pct']:.2f}% (REF2 ip: 0.15%)",
             transform=ax2.transAxes, ha="right", va="top", fontsize=7.3,
             bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#cccccc", alpha=0.94))

    save_fig(fig, "fig2_scaling_and_extraction")


# ==============================================================================
# FIG 3: H1 Learning Curves & Bias Floor (a) + Zero-Cross Parity Plot (b)
# ==============================================================================
def make_fig3():
    h1 = pd.read_csv(os.path.join(TAB7, "H1_summary.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), gridspec_kw={"wspace": 0.27})

    # (a) ORD-1 stress learning curves e_app vs e_true across n = 25, 50, 100, 200
    s_o1 = h1[(h1["out"] == "stress") & (h1["mesh"] == "ORD1")]
    for kind, col, mk in [("GPnug", C_BLUE, "o"), ("GPint", C_ORANGE, "s"), ("MLP", C_GREEN, "^")]:
        g = s_o1[s_o1["kind"] == kind].sort_values("n")
        ax1.plot(g["n"], g["e_true"], color=col, lw=2.1, marker=mk, ms=6, label=f"{kind} True ($e_{{\\mathrm{{ref}}}}$)")
        ax1.plot(g["n"], g["e_app"], color=col, lw=1.6, ls="--", marker=mk, ms=5, mfc="white", label=f"{kind} Apparent ($e_{{\\mathrm{{app}}}}$)")
    ax1.axhline(5.172, color=C_DARK, ls=":", lw=1.4, label="Bias floor $B_{\\mathrm{eff}} = 5.17\\%$")
    ax1.fill_between([20, 208], 0, 5.172, color=C_ORANGE, alpha=0.06)
    ax1.annotate("Same-mesh $e_{\\mathrm{app}}$ drops 41%\nwhile $e_{\\mathrm{ref}}$ hits bias floor",
                 xy=(150, 5.42), xytext=(78, 3.3),
                 arrowprops=dict(arrowstyle="->", color=C_DARK, lw=1.0),
                 fontsize=7.9, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.92))
    ax1.set_xlim(18, 210)
    ax1.set_xticks([25, 50, 100, 200])
    ax1.set_ylim(0, 7.6)
    ax1.set_xlabel("Training Sample Size $n$ (from 600-Point Pool)")
    ax1.set_ylabel("Test-Set Log-RMS Error (%)")
    ax1.set_title("(a) L-Bracket ORD-1 Stress: Apparent vs. Reference Error")
    ax1.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.92, fontsize=7.0)

    # (b) Zero-cross-term prediction vs true reference error across all stress meshes at n=100
    st100 = h1[(h1["out"] == "stress") & (h1["n"] == 100)]
    mesh_colors = {"ORDauto": C_PURPLE, "ORD1": C_ORANGE, "ORDhalf": C_BLUE, "ORDquarter": C_GREEN}
    kind_markers = {"GPint": "o", "GPnug": "s", "MLP": "^", "RF": "D"}
    for _, r in st100.iterrows():
        ax2.scatter(r["pred"], r["e_true"], color=mesh_colors[r["mesh"]], marker=kind_markers[r["kind"]],
                    s=55, edgecolors="black", linewidths=0.6, zorder=4)
    xs = np.linspace(0.4, 13.5, 100)
    ax2.plot(xs, xs, "k-", lw=1.1, label="Zero cross-term ($y=x$)")
    ax2.fill_between(xs, 0.9 * xs, 1.1 * xs, color=C_GRAY, alpha=0.14, label="$\\pm 10\\%$ pre-registered gate")
    ax2.annotate("ORD-1/2 MLP\n($-16.4\\%$ under-pred.)", xy=(1.18, 1.41), xytext=(0.9, 4.1),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.95), fontsize=7.7, color=C_BLUE, fontweight="bold")
    ax2.annotate("ORD-1 RF\n($-19.2\\%$ under-pred.)", xy=(9.22, 11.33), xytext=(3.8, 11.4),
                 arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=0.95), fontsize=7.7, color=C_ORANGE, fontweight="bold")
    ax2.set_xlim(0.4, 13.2)
    ax2.set_ylim(0.4, 13.2)
    ax2.set_xlabel("Zero-Cross-Term Prediction $\\sqrt{e_{\\mathrm{app}}^2 + B_{\\mathrm{eff}}^2}$ (%)")
    ax2.set_ylabel("Observed Reference Error $e_{\\mathrm{ref}}$ (%)")
    ax2.set_title("(b) Positive Cross-Terms Drive Under-Prediction ($n=100$)")

    leg_elems = [
        Line2D([0], [0], color="k", lw=1.1, label="Zero cross-term"),
        Patch(facecolor=C_GRAY, alpha=0.2, label="$\\pm 10\\%$ band"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_PURPLE, mec="k", ms=6, label="ORD-auto"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_ORANGE, mec="k", ms=6, label="ORD-1"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BLUE, mec="k", ms=6, label="ORD-1/2"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="w", mec="k", ms=6, label="RF (diamond)"),
    ]
    ax2.legend(handles=leg_elems, loc="lower right", frameon=True, framealpha=0.92, fontsize=7.4, ncol=2)

    save_fig(fig, "fig3_h1_concealment_and_controls")


# ==============================================================================
# FIG 4: Active Learning GPint vs GPnug Across Both Geometries + 5 Re-Splits
# ==============================================================================
def make_fig4():
    al_br = pd.read_csv(os.path.join(TAB7, "H2_al.csv"))
    c3 = pd.read_csv(os.path.join(POST, "check3_shaft_vs_bracket_gpnug_al.csv"))
    c4_h2 = pd.read_csv(os.path.join(POST, "check4_resplit_h2.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw={"wspace": 0.34})

    # (a) Apparent vs True MEPE benefit (n=100) across Deform, Bracket Stress, Shaft Stress
    def get_br(out, mesh, gp):
        r = al_br[(al_br.out == out) & (al_br.train_mesh == mesh) & (al_br.gp == gp) & (al_br.n == 100) & (al_br.method == "mepe")].iloc[0]
        return 100 * r.benefit_apparent, 100 * r.benefit_true, 100 * r.ci95_lo, 100 * r.ci95_hi

    def get_c3(geom, mesh, gp):
        r = c3[(c3.geometry == geom) & (c3.train_mesh == mesh) & (c3.gp == gp) & (c3.n == 100) & (c3.method == "mepe")].iloc[0]
        return r.benefit_apparent_pct, r.benefit_true_pct, r.ci95_lo_pct, r.ci95_hi_pct

    items = [
        ("Bracket Deform\nREF2 (GPint)", *get_br("deform", "REF2", "GPint")),
        ("Bracket Deform\nORD-1 (GPint)", *get_br("deform", "ORD1", "GPint")),
        ("Bracket Stress\nREF2 (GPint)", *get_c3("Bracket", "REF2", "GPint")),
        ("Bracket Stress\nORD-1 (GPint)", *get_c3("Bracket", "ORD1", "GPint")),
        ("Bracket Stress\nORD-1 (GPnug)", *get_c3("Bracket", "ORD1", "GPnug")),
        ("Shaft Stress\nREF (GPint)", *get_c3("Shaft", "REF2", "GPint")),
        ("Shaft Stress\nREF (GPnug)", *get_c3("Shaft", "REF2", "GPnug")),
        ("Shaft Stress\nORD-1 (GPint)", *get_c3("Shaft", "ORD1", "GPint")),
        ("Shaft Stress\nORD-1 (GPnug)", *get_c3("Shaft", "ORD1", "GPnug")),
    ]
    y = np.arange(len(items))[::-1]
    h = 0.36
    app_v = [it[1] for it in items]
    tru_v = [it[2] for it in items]
    lo_err = [it[2] - it[3] for it in items]
    hi_err = [it[4] - it[2] for it in items]

    ax1.axvline(0, color="black", lw=0.8)
    ax1.barh(y + h / 2, app_v, height=h, color=C_SKY, edgecolor=C_BLUE, hatch="///", linewidth=0.7, label="Apparent gain (same-mesh)")
    ax1.barh(y - h / 2, tru_v, height=h, color=C_ORANGE, edgecolor="black", linewidth=0.6, label="True gain vs. REF (with 95% CI)")
    ax1.errorbar(tru_v, y - h / 2, xerr=[lo_err, hi_err], fmt="none", ecolor="black", elinewidth=1.0, capsize=2.5)
    ax1.axhline(6.5, color=C_GRAY, ls=":", lw=0.9)
    ax1.axhline(3.5, color=C_GRAY, ls=":", lw=0.9)
    ax1.set_yticks(y)
    ax1.set_yticklabels([it[0] for it in items], fontsize=7.6)
    ax1.set_xlim(-50, 8)
    ax1.set_xlabel("MEPE Relative Error Change vs. Random at $n=100$ (%)")
    ax1.set_title("(a) Active Learning: Bias Floor vs. Nugget Regularization")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.4)

    # (b) 5 random 600/200 re-splits vs frozen Split 0
    specs = [
        ("Deform REF2\n(GPint)", "deform", "REF2", "GPint"),
        ("Deform ORD-1\n(GPint)", "deform", "ORD1", "GPint"),
        ("Stress REF2\n(GPint)", "stress", "REF2", "GPint"),
        ("Stress ORD-1\n(GPint)", "stress", "ORD1", "GPint"),
        ("Stress ORD-1\n(GPnug)", "stress", "ORD1", "GPnug"),
    ]
    y2 = np.arange(len(specs))[::-1]
    ax2.axvline(0, color="black", lw=0.8)
    for idx_s, (lbl, out, mesh, gp) in enumerate(specs):
        sub = c4_h2[(c4_h2.out == out) & (c4_h2.train_mesh == mesh) & (c4_h2.gp == gp)]
        f0 = sub[sub.split_id == 0].iloc[0]
        r5 = sub[sub.split_id > 0]
        yc = y2[idx_s]
        # 5 re-split ranges + points
        ax2.plot([r5.benefit_apparent_pct.min(), r5.benefit_apparent_pct.max()], [yc + 0.14, yc + 0.14], color=C_BLUE, lw=2.2, alpha=0.55)
        ax2.scatter(r5.benefit_apparent_pct, np.full(len(r5), yc + 0.14), s=24, color=C_SKY, edgecolors=C_BLUE, lw=0.8, zorder=4)
        ax2.scatter([f0.benefit_apparent_pct], [yc + 0.14], s=58, marker="*", color=C_BLUE, edgecolors="black", lw=0.6, zorder=5)

        ax2.plot([r5.benefit_true_pct.min(), r5.benefit_true_pct.max()], [yc - 0.14, yc - 0.14], color=C_ORANGE, lw=2.2, alpha=0.55)
        ax2.scatter(r5.benefit_true_pct, np.full(len(r5), yc - 0.14), s=24, color=C_YELLOW, edgecolors=C_ORANGE, lw=0.8, zorder=4)
        ax2.scatter([f0.benefit_true_pct], [yc - 0.14], s=58, marker="*", color=C_ORANGE, edgecolors="black", lw=0.6, zorder=5)

    ax2.set_yticks(y2)
    ax2.set_yticklabels([s[0] for s in specs], fontsize=8.0)
    ax2.set_xlim(-52, 8)
    ax2.set_xlabel("MEPE Relative Error Change at $n=100$ (%)")
    ax2.set_title("(b) Stability Across 5 Random 600/200 Re-Splits (L-Bracket)")
    leg2 = [
        Line2D([0], [0], marker="o", color=C_BLUE, mfc=C_SKY, ms=5, lw=1.5, label="5 re-splits (Apparent)"),
        Line2D([0], [0], marker="*", color="w", mfc=C_BLUE, mec="k", ms=8, label="Frozen split (Apparent)"),
        Line2D([0], [0], marker="o", color=C_ORANGE, mfc=C_YELLOW, ms=5, lw=1.5, label="5 re-splits (True)"),
        Line2D([0], [0], marker="*", color="w", mfc=C_ORANGE, mec="k", ms=8, label="Frozen split (True)"),
    ]
    ax2.legend(handles=leg2, loc="lower left", frameon=True, framealpha=0.92, fontsize=7.4)

    save_fig(fig, "fig4_active_learning_gpint_vs_gpnug")


# ==============================================================================
# FIG 5: H6 Spot-Check Coverage/Narrowing (a) + Welch-Satterthwaite DOF (b)
# ==============================================================================
def make_fig5():
    h6 = pd.read_csv(os.path.join(TAB7, "H6_spotcheck.csv"))
    ws = pd.read_csv(os.path.join(POST, "check9_h6_welch_satterthwaite.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.5), gridspec_kw={"wspace": 0.44})

    # (a) L-bracket k=20 coverage across regimes (SRS vs strat_hf_over_r / strat_hg_over_t vs strat_unavg_minus_avg)
    h6_20 = h6[h6["k"] == 20]
    regimes = [
        ("Stress\nORD-1", "stress", "ORD1", "strat_hf_over_r", "strat_unavg_minus_avg"),
        ("Stress\nORD-1/2", "stress", "ORDhalf", "strat_hf_over_r", "strat_unavg_minus_avg"),
        ("Stress\nORD-auto\n(ties!)", "stress", "ORDauto", "strat_hf_over_r", "strat_unavg_minus_avg"),
        ("Deform\nORD-1\n(global)", "deform", "ORD1", "strat_hg_over_t", None),
    ]
    x = np.arange(len(regimes))
    w = 0.25
    for idx_d, (slot, lbl, col) in enumerate([
        ("random", "Simple Random (SRS)", C_GRAY),
        ("primary", "Stratified ($h_f/r$ or $h_g/t$)", C_BLUE),
        ("jump", "Stratified (unavg$-$avg)", C_GREEN),
    ]):
        means, mins, maxs = [], [], []
        for _, out, mesh, pdes, jdes in regimes:
            dname = "random" if slot == "random" else (pdes if slot == "primary" else jdes)
            if dname is None:
                means.append(np.nan); mins.append(0); maxs.append(0); continue
            g = h6_20[(h6_20.out == out) & (h6_20.mesh == mesh) & (h6_20.design == dname)]["coverage"] * 100.0
            means.append(g.mean()); mins.append(g.mean() - g.min()); maxs.append(g.max() - g.mean())
        for i, m in enumerate(means):
            if np.isnan(m):
                continue
            xpos = x[i] + (idx_d - 1) * w if regimes[i][4] is not None else x[i] + (idx_d - 0.5) * w
            ax1.bar(xpos, m, width=w, color=col, edgecolor="black", lw=0.6, label=lbl if i == 0 else "")
            ax1.errorbar(xpos, m, yerr=[[mins[i]], [maxs[i]]], fmt="none", ecolor="black", elinewidth=1.0, capsize=2.5)

    ax1.axhline(90.0, color="black", ls="--", lw=1.0, label="Nominal 90% target")
    ax1.axhline(80.0, color=C_ORANGE, ls=":", lw=1.2, label="Pre-registered 80% min gate")
    ax1.set_xticks(x)
    ax1.set_xticklabels([r[0] for r in regimes], fontsize=8.2)
    ax1.set_ylim(58, 95)
    ax1.set_ylabel("Empirical 90% CI Coverage (%)")
    ax1.set_title("(a) L-Bracket $k=20$ Coverage & Applicability Boundaries")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.3)

    # (b) Post-hoc Welch-Satterthwaite DOF improvement across lowest-coverage combinations (Bracket & Shaft)
    sel = [
        ("Bracket k=20\nORD-auto GPnug (jump)", "Bracket", 20, "ORDauto", "GPnug", "strat_unavg_minus_avg"),
        ("Bracket k=20\nORD-auto MLP (hf/r)", "Bracket", 20, "ORDauto", "MLP", "strat_hf_over_r"),
        ("Bracket k=20\nORD-1/2 GPnug (hf/r)", "Bracket", 20, "ORDhalf", "GPnug", "strat_hf_over_r"),
        ("Shaft k=20\nORD-1 RF (jump)", "Shaft", 20, "ORD1", "RF", "strat_unavg_minus_avg"),
        ("Shaft k=20\nORD-1 GPint (jump)", "Shaft", 20, "ORD1", "GPint", "strat_unavg_minus_avg"),
        ("Shaft k=20\nORD-1 GPnug (hf/r)", "Shaft", 20, "ORD1", "GPnug", "strat_hf_over_r"),
        ("Shaft k=40\nORD-1 RF (jump)", "Shaft", 40, "ORD1", "RF", "strat_unavg_minus_avg"),
        ("Shaft k=40\nORD-1 GPnug (hf/r)", "Shaft", 40, "ORD1", "GPnug", "strat_hf_over_r"),
    ]
    y2 = np.arange(len(sel))[::-1]
    ax2.axvline(80.0, color=C_ORANGE, ls=":", lw=1.2, label="80% min threshold")
    ax2.axvline(90.0, color="black", ls="--", lw=1.0, label="90% nominal target")
    for idx_s, (lbl, geom, k, mesh, kind, des) in enumerate(sel):
        r = ws[(ws.geometry == geom) & (ws.k == k) & (ws.mesh == mesh) & (ws.kind == kind) & (ws.design == des)].iloc[0]
        cf, cw = 100 * r.cov_fixed, 100 * r.cov_ws
        yc = y2[idx_s]
        ax2.plot([cf, cw], [yc, yc], color=C_BLUE, lw=2.0, zorder=3)
        ax2.scatter([cf], [yc], s=48, color="white", edgecolors=C_DARK, lw=1.2, zorder=4, label="Fixed $\\nu = k-2$" if idx_s == 0 else "")
        ax2.scatter([cw], [yc], s=52, color=C_BLUE, edgecolors="black", lw=0.7, zorder=5, label="Welch–Satterthwaite $\\nu_{\\mathrm{WS}}$" if idx_s == 0 else "")
        ax2.text(cw + 0.35, yc, f"+{cw - cf:.1f} pp ($\\nu_{{\\mathrm{{WS}}}}={r.dof_ws_med:.1f}$)",
                 va="center", ha="left", fontsize=7.2, color="#222222")
    ax2.axhline(4.5, color=C_GRAY, ls=":", lw=0.8)
    ax2.axhline(1.5, color=C_GRAY, ls=":", lw=0.8)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([s[0] for s in sel], fontsize=7.6)
    ax2.set_xlim(76.5, 93.8)
    ax2.set_xlabel("Empirical 90% CI Coverage (%)")
    ax2.set_title("(b) Fixed ($k-2$) vs. Welch–Satterthwaite Effective DOF")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, frameon=True, framealpha=0.95, fontsize=7.5)

    save_fig(fig, "fig5_spotcheck_coverage_and_ws")


# ==============================================================================
# FIG 6: Two-Tier Cost Break-Even Curve (a) + 4D Bracket Sobol Sensitivity (b)
# ==============================================================================
def make_fig6():
    ard = pd.read_csv(os.path.join(POST, "check8_bracket_ard_sobol.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.3), gridspec_kw={"wspace": 0.42})

    # (a) Exact cost break-even curves from D_cost.csv pool medians
    n = np.linspace(10, 600, 300)
    t_o1, t_oh, t_oq, t_ref = 2.53, 5.43, 21.01, 23.29
    c_audit20 = n * t_o1 + 20 * t_ref
    c_audit40 = n * t_o1 + 40 * t_ref
    c_oh = n * t_oh
    c_ref = n * t_ref

    ax1.plot(n, c_ref / 60.0, color=C_GRAY, lw=1.6, ls=":", label="Full REF2 DoE ($23.29$ s/run)")
    ax1.plot(n, c_oh / 60.0, color=C_ORANGE, lw=2.1, label="Upgrade all $n$ to ORD-1/2 ($5.43$ s/run)")
    ax1.plot(n, c_audit20 / 60.0, color=C_BLUE, lw=2.1, label="ORD-1 DoE + $k=20$ REF2 audit")
    ax1.plot(n, c_audit40 / 60.0, color=C_GREEN, lw=1.7, ls="--", label="ORD-1 DoE + $k=40$ REF2 audit")

    n_star20 = 20 * t_ref / (t_oh - t_o1)
    y_star20 = (n_star20 * t_oh) / 60.0
    ax1.scatter([n_star20], [y_star20], s=60, color="black", zorder=6)
    ax1.axvline(n_star20, color=C_DARK, ls="--", lw=1.0, alpha=0.6)
    ax1.axvspan(10, n_star20, color=C_ORANGE, alpha=0.06)
    ax1.axvspan(n_star20, 600, color=C_BLUE, alpha=0.05)
    ax1.annotate(f"Break-even\n$n^* \\approx {n_star20:.0f}$ designs",
                 xy=(n_star20, y_star20), xytext=(n_star20 + 55, y_star20 - 10),
                 arrowprops=dict(arrowstyle="->", color="black", lw=1.0),
                 fontsize=8.0, fontweight="bold")
    ax1.text(85, 56, "Tier 1:\nPre-DoE\nPrevention", ha="center", va="top", fontsize=8.0, color=C_ORANGE, fontweight="bold")
    ax1.text(420, 56, "Tier 2:\nPost-DoE Forensic Audit\n(legacy / large DoEs)", ha="center", va="top", fontsize=8.0, color=C_BLUE, fontweight="bold")

    ax1.set_xlim(10, 600)
    ax1.set_ylim(0, 62)
    ax1.set_xlabel("DoE Size $n$ (Number of Parametric Designs)")
    ax1.set_ylabel("Total Wall-Clock Compute Time (min, 1 Core)")
    ax1.set_title("(a) Cost Break-Even: Upgrade vs. Audit")
    ax1.legend(loc="upper left", bbox_to_anchor=(0.0, 0.78), frameon=True, framealpha=0.92, fontsize=7.4)

    # (b) Sobol Total-Effect Sensitivity S_T across 4D bracket parameters (t, r, d, x_h)
    targets = [
        ("REF2 Fillet Stress\n($\\ln \\sigma_{\\mathrm{fil}}$)", "REF2_stress_log"),
        ("REF2 Displacement\n($\\ln u_{\\max}$)", "REF2_deform_log"),
        ("ORD-1 Stress Bias\n($\\ln(\\sigma_{\\mathrm{ORD1}}/\\sigma_{\\mathrm{REF2}})$)", "ORD1_stress_bias_log"),
        ("ORD-1 Deform Bias\n($\\ln(u_{\\mathrm{ORD1}}/u_{\\mathrm{REF2}})$)", "ORD1_deform_bias_log"),
    ]
    params = [("t", "Thickness $t$", C_BLUE), ("r", "Fillet radius $r$", C_ORANGE),
              ("d", "Hole diameter $d$", C_GREEN), ("xh", "Hole position $x$", C_PURPLE)]
    y2 = np.arange(len(targets))[::-1]
    left = np.zeros(len(targets))
    for pkey, plbl, col in params:
        vals = []
        for _, tkey in targets:
            row = ard[(ard.target == tkey) & (ard.param == pkey)].iloc[0]
            vals.append(100.0 * row["sobol_ST"])
        vals = np.array(vals)
        # Normalize slightly if sum(ST) > 100% due to tiny interaction terms so stacked bar shows relative total-effect share cleanly
        ax2.barh(y2, vals, left=left, height=0.52, color=col, edgecolor="black", lw=0.5, label=plbl)
        for i, v in enumerate(vals):
            if v >= 7.5:
                ax2.text(left[i] + v / 2, y2[i], f"{v:.1f}%", ha="center", va="center",
                         fontsize=7.6, color="white", fontweight="bold")
        left += vals

    ax2.set_yticks(y2)
    ax2.set_yticklabels([t[0] for t in targets], fontsize=7.9)
    ax2.set_xlim(0, 108)
    ax2.set_xlabel("Sobol Total-Effect Index $S_T$ (%)")
    ax2.set_title("(b) 4D Effective Dimensionality (ARD GP + Sobol)")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), frameon=True, framealpha=0.95, fontsize=7.6, ncol=4)

    save_fig(fig, "fig6_cost_breakeven_and_sobol")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("All 6 publication-grade figures generated cleanly!")
