"""shaft_data.py - read the shaft results (run_shaft.py) into the long table used by the frozen bracket analysis
(design v2.5, 2.3 / 7.4). One row per (set, dp, mesh, variant, rep).

Columns (bracket names where they exist, so the frozen analyze.py can use the table unchanged):
  set      test (S1), pool (S2), budget12 (S3), halffull3 (S4), pilot6 (P)
  dp, D, r, k            design point (k = the point's own torsion/bending ratio)
  mesh     ORD1, ORDhalf, REF2 (= shaft REF, half model y >= 0), REF2_full (S4 only)
  variant, rep           base / filA / globB; remesh index (S3, S4)
  stress   fillet max von Mises, nodal-averaged, at the point's k (both halves for the half model)
  stress_unavg, stress_ip, unavg_minus_avg
  deform   small-end rotation magnitude (rad) at the point's k  (the shaft's global quantity; descriptive only)
  hf, hg   fillet / global element size of the ordinary meshes (mm); hf_over_r recorded by shaft.py
  hole     NaN (the shaft has no hole); t, d, xh NaN (bracket parameters)
  status, flags, nodes, elems, total_s, rss_mb, config_hash, stage, lb_perturb, ho_moved_nodes,
  bending_max_principal, torsion_vm (pure torsion, nodal-averaged)
Mirror rule for the y = 0 half model (12-02 decision): mirror side S' = -(R S R), R = diag(1, -1, 1), for both unit
cases (frd component order xx yy zz xy yz zx -> xy and yz flip, then all x -1). recompute_npz() re-derives the fillet
maximum from the saved tensors with this rule; check_npz() compares it with what shaft.py wrote (cross-check of the two
implementations; tensors are stored as float32, tolerance 1e-5).
Design-point coordinates for the frozen code: XCOLS = ["D", "r", "k"] (r MUST be column 1: the frozen H6 code takes r
from column 1 for h_f/r), scaled to the unit cube with LO = (32, 1, 0), HI = (40, 5, 1)."""
import os, json, glob
import numpy as np, pandas as pd

XCOLS = ["D", "r", "k"]
LO = np.array([32.0, 1.0, 0.0]); HI = np.array([40.0, 5.0, 1.0])
SETS = {"P": "pilot6", "S1": "test", "S2": "pool", "S3": "budget12", "S4": "halffull3"}
MESH = {"ORD1": "ORD1", "ORDhalf": "ORDhalf", "REF": "REF2", "REF_full": "REF2_full"}
MOP_FRD = np.array([1, 1, 1, -1, -1, 1.0])


def von_mises(s):
    s = np.asarray(s, float)
    sx, sy, sz, a, b, c = [s[..., i] for i in range(6)]
    return np.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3.0 * (a * a + b * b + c * c))


def row_from_rec(r, stage):
    k = r.get("key", "").split("|")
    tq = r.get("torsion_only") or {}
    return dict(set=SETS.get(stage, stage), dp=int(r.get("dp") if r.get("dp") is not None else k[2]),
                D=r.get("D"), r=r.get("r"), k=r.get("k_point"), mesh=MESH.get(r.get("mesh_name"), r.get("mesh_name")),
                variant=r.get("variant", "base"), rep=int(r.get("rep", 0) or 0),
                stress=r.get("vm_fil_avg"), stress_unavg=r.get("vm_fil_unavg"), stress_ip=r.get("vm_fil_ip"),
                unavg_minus_avg=r.get("unavg_minus_avg"), deform=r.get("rot_end"), hole=np.nan,
                hf=r.get("hf"), hg=r.get("hg"), half=r.get("half"), nodes=r.get("nodes"), elems=r.get("elems"),
                status=r.get("status"), flags=";".join(r.get("flags", []) or []), total_s=r.get("total_s"),
                rss_mb=r.get("rss_mb"), config_hash=r.get("config_hash"), stage=stage, key=r.get("key"),
                lb_perturb=r.get("lb_perturb"), ho_moved_nodes=r.get("ho_moved_nodes"),
                bending_max_principal=r.get("bending_max_principal"), torsion_vm=tq.get("vm_fil_avg"),
                fil_angle_deg=r.get("fil_angle_deg"), t=np.nan, d=np.nan, xh=np.nan)


def load(root, stages=("S1", "S2", "S3", "S4")):
    rows = []
    for st in stages:
        for fn in sorted(glob.glob(os.path.join(root, st, "*.json"))):
            rows.append(row_from_rec(json.load(open(fn)), st))
    df = pd.DataFrame(rows)
    if len(df):
        hs = sorted(df.config_hash.dropna().unique())
        if len(hs) > 1:
            raise RuntimeError("results under %s mix config hashes %s" % (root, hs))
    return df


def completeness(df, pkg_dir, stages=("S1", "S2", "S3", "S4")):
    """Expected jobs (from the frozen job list of run_shaft.py) vs results: missing keys and jobs not Done."""
    import sys
    sys.path.insert(0, pkg_dir)
    import run_shaft as R
    cfg = json.load(open(os.path.join(pkg_dir, "shaft_config.json")))
    exp = {j["key"] for st in stages for j in R.jobs_for_stage(cfg, st)}
    got = set(df.key) if len(df) else set()
    bad = df[df.status != "Done"] if len(df) else df
    return dict(expected=len(exp), found=len(got & exp), missing=sorted(exp - got), extra=sorted(got - exp),
                not_done=bad[["key", "status"]].values.tolist() if len(bad) else [])


def recompute_npz(npz_path, k):
    """Fillet max von Mises (nodal-averaged) at ratio k from the saved tensors, both halves for the half model."""
    z = np.load(npz_path)
    SB, ST, X = z["S_B"].astype(float), z["S_T"].astype(float), z["fil_xyz"].astype(float)
    S0 = SB + k * ST
    if not bool(z["half"]):
        return float(von_mises(S0).max())
    S1 = -(SB + k * ST) * MOP_FRD                   # mirror side (y < 0)
    onp = np.abs(X[:, 1]) < 1e-9
    avg = 0.5 * (S0 + S1)                           # nodes on y = 0: two-sided average
    S0 = np.where(onp[:, None], avg, S0); S1 = np.where(onp[:, None], avg, S1)
    return float(max(von_mises(S0).max(), von_mises(S1).max()))


def check_npz(root, df, mesh=("REF2", "REF2_full"), tol=1e-5):
    """Recompute the fillet maximum of every row of the given meshes from its .npz and compare with the JSON."""
    worst, n, bad = 0.0, 0, []
    for _, r in df[df.mesh.isin(mesh) & (df.status == "Done")].iterrows():
        p = os.path.join(root, r.stage, r.key.replace("|", "__") + ".npz")
        if not os.path.exists(p):
            continue
        v = recompute_npz(p, float(r.k)); d = abs(v / r.stress - 1); n += 1; worst = max(worst, d)
        if d > tol:
            bad.append((r.key, d))
    return dict(checked=n, worst=worst, bad=bad, tol=tol)


def wide(df, setname, meshes, out="stress", variant="base", rep=0):
    """Same as the frozen data.wide (for code outside analyze.py): X raw (D, r, k), dict mesh -> values, dp."""
    s = df[(df.set == setname) & (df.variant == variant) & (df.rep == rep) & (df.status == "Done")]
    piv = s.pivot_table(index="dp", columns="mesh", values=out, aggfunc="first").dropna(subset=[m for m in meshes])
    geo = s.drop_duplicates("dp").set_index("dp").loc[piv.index, XCOLS]
    return geo.values.astype(float), {m: piv[m].values.astype(float) for m in meshes}, piv.index.values
