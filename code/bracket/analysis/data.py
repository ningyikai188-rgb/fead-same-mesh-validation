"""data.py - load results into one long table: one row per (set, dp, mesh, variant, rep).

Columns: set, dp, t, r, d, xh, mesh, variant, rep, stress (fillet max von Mises, nodal-averaged), deform (max total
displacement), stress_unavg, stress_ip, unavg_minus_avg, hole (hole max von Mises), hf, hg, half, nodes, status,
flags, source.
Sources:
  load_full(root)    : results of run_full.py (one JSON per job) - the real data
  load_ansys_old(dir): the ANSYS student-licence data (ORD -> ORD1, REF -> REF2). Internal rehearsal only.
  load_pilot(...)    : cloud pilot / pre-run test JSONL files (rehearsal only)
"""
import os, json, glob
import numpy as np, pandas as pd

LO = np.array([3.0, 1.0, 8.0, 35.0]); HI = np.array([8.0, 10.0, 20.0, 75.0])
XCOLS = ["t", "r", "d", "xh"]
RHO = 7850e-9


def scale(X):
    return (np.asarray(X, float) - LO) / (HI - LO)


def mass_formula(t, r, d, xh):
    return RHO * (40 * (100 * t + (100 - t) * t + r ** 2 * (1 - np.pi / 4)) - np.pi * (d / 2) ** 2 * t)


def _row_from_rec(r, source):
    k = r.get("key", "").split("|")
    if r.get("theta_deg") is None and r.get("load") is not None and abs(r["load"][2]) + abs(r["load"][0]) > 0:
        fx, fy, fz = r["load"]; F = float(np.sqrt(fx * fx + fy * fy + fz * fz))     # control B: angles from the load
        r = dict(r, theta_deg=round(float(np.degrees(np.arctan2(fx, -fy))), 4), phi_deg=round(float(np.degrees(np.arcsin(fz / F))), 4))
    variant = k[4] if len(k) > 4 else "base"
    return dict(set=r.get("set", k[1] if len(k) > 1 else ""), dp=int(r.get("case", k[2] if len(k) > 2 else -1)),
                t=r.get("t"), r=r.get("r"), d=r.get("d"), xh=r.get("xh"), mesh=r.get("mesh_name"), variant=variant,
                rep=int(r.get("rep", 0)), stress=r.get("vm_fil_avg"), deform=r.get("max_def"),
                stress_unavg=r.get("vm_fil_unavg"), stress_ip=r.get("vm_fil_ip"),
                unavg_minus_avg=r.get("unavg_minus_avg"), hole=r.get("vm_hole_avg"), hf=r.get("hf"), hg=r.get("hg"),
                half=r.get("half"), nodes=r.get("nodes"), status=r.get("status"), flags=";".join(r.get("flags", []) or []),
                total_s=r.get("total_s"), rss_mb=r.get("rss_mb"), xh_used=r.get("xh_used"),
                theta_deg=r.get("theta_deg"), phi_deg=r.get("phi_deg"), config_hash=r.get("config_hash"), source=source)


def load_full(root, stages=None):
    rows = []
    for fn in glob.glob(os.path.join(root, "*", "*.json")):
        if fn.endswith(".job.json"):
            continue
        st = os.path.basename(os.path.dirname(fn))
        if stages and st not in stages:
            continue
        r = json.load(open(fn))
        if "mesh_name" not in r:
            continue
        rows.append(_row_from_rec(r, "full:" + st))
    df = pd.DataFrame(rows)
    hashes = sorted(df.config_hash.dropna().unique()) if len(df) else []
    if len(hashes) > 1:
        raise RuntimeError("results under %s mix config hashes %s" % (root, hashes))
    return df


def load_jsonl(files, source):
    rows = []
    for f in files:
        for ln in open(f):
            r = json.loads(ln)
            if "mesh_name" in r or "scheme" in r:
                if "mesh_name" not in r:                       # pilot format (bracket.py v1)
                    r["mesh_name"] = r["scheme"]
                rows.append(_row_from_rec(r, source))
    return pd.DataFrame(rows)


def load_ansys_old(U):
    """ANSYS student data (internal only). Returns the long table with mesh ORD1 / REF2, sets test / pool."""
    out = []
    for setname, files in [("test", ["results_step8.csv", "results_step8_fix.csv"]),
                           ("pool", ["results_pool.csv", "results_pool_B.csv", "results_pool_fix.csv"])]:
        r = pd.concat([pd.read_csv(os.path.join(U, f)) for f in files], ignore_index=True)
        r = r[r.status == "Done"].drop_duplicates(["dp", "level"], keep="last")
        for lev, mesh in [("ORD", "ORD1"), ("REF", "REF2")]:
            s = r[r.level == lev]
            out.append(pd.DataFrame(dict(set=setname, dp=s.dp.values, t=s.t_mm.values, r=s.r_mm.values, d=s.d_mm.values,
                                         xh=s.xh_mm.values, mesh=mesh, variant="base", rep=0,
                                         stress=s.max_vm_fillet_MPa.values, deform=s.max_def_mm.values,
                                         hf=s.hf_mm.values, hg=s.hg_mm.values, nodes=s.nodes.values,
                                         mass=s.mass_value.values, status="Done", source="ansys_old")))
    df = pd.concat(out, ignore_index=True)
    ok = np.abs(df.mass / mass_formula(df.t, df.r, df.d, df.xh) - 1) < 2e-4      # stale-geometry check
    bad = sorted(df.dp[~ok].unique())
    df = df[~df.dp.isin(bad)]
    return df


STD_COLS = ["set", "dp", "t", "r", "d", "xh", "mesh", "variant", "rep", "stress", "deform", "stress_unavg", "stress_ip",
            "unavg_minus_avg", "hole", "hf", "hg", "half", "nodes", "status", "flags", "total_s", "rss_mb", "xh_used",
            "theta_deg", "phi_deg", "config_hash", "source"]


def normalize(df):
    for c in STD_COLS:
        if c not in df.columns:
            df[c] = np.nan
    return df


def wide(df, setname, meshes, out="stress", variant="base", rep=0):
    """Design points of one set that have all requested meshes; returns (X raw, dict mesh -> values, dp)."""
    s = df[(df.set == setname) & (df.variant == variant) & (df.rep == rep) & (df.status == "Done")]
    piv = s.pivot_table(index="dp", columns="mesh", values=out, aggfunc="first")
    piv = piv.dropna(subset=[m for m in meshes if m in piv.columns])
    meshes = [m for m in meshes if m in piv.columns]
    geo = s.drop_duplicates("dp").set_index("dp").loc[piv.index, XCOLS]
    return geo.values.astype(float), {m: piv[m].values.astype(float) for m in meshes}, piv.index.values


def column(df, setname, mesh, col, dps, variant="base", rep=0):
    if col not in df.columns:
        return np.full(len(dps), np.nan)
    s = df[(df.set == setname) & (df.mesh == mesh) & (df.variant == variant) & (df.rep == rep)].set_index("dp")
    return s.reindex(dps)[col].values.astype(float)
