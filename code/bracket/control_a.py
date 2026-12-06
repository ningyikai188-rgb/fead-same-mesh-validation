"""control_a.py - control case A (design v2.1, 2.2): fixed geometry, fixed mesh, load-angle inputs, by superposition.

For each mesh (ORD1, REF2): one half mesh (z <= 20), three unit-load solves: vertical (-Y... any sign, linear) and
axial (X) with the symmetric BC u_z = 0 on z = 20, lateral (Z) with the antisymmetric BC u_x = u_y = 0 on z = 20.
For every (theta, phi) in points/control_pool.csv + control_test.csv the nodal stress tensor on BOTH fillet halves is
the linear combination (mirror side: xz, yz flip sign; lateral case additionally changes sign), nodes on z = 20 take
the two-sided average, and the fillet von Mises maximum and the maximum displacement are taken over both halves.
Verified against a direct solve on the mirrored full mesh by test_superposition.py.
Note: the ORD-1 mesh here is a half mesh mirrored (a symmetric full mesh); production ORD-1 meshes are full models.

Usage: python3 control_a.py OUTDIR [--config config.json]
"""
import sys, os, json, math, time, shutil, argparse
import numpy as np, pandas as pd, gmsh
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fecore as fc, bracket2 as b2, meshrules as M
import run_full as RF


def unit_solves(cfg, mesh_name, geom, workroot):
    t, r, d, xh = geom
    m = RF.mesh_for(cfg, mesh_name, t, r)
    m["half"] = True
    gmsh.initialize(["-noenv"]); gmsh.option.setNumber("General.Terminal", 0)
    try:
        gmsh.model.add("c")
        vtag, S, gvol = b2.build_geometry(gmsh, t, r, d, xh, half=True)
        b2.set_sizes(gmsh, m, S)
        gmsh.model.mesh.generate(3); gmsh.model.mesh.setOrder(2)
        if m.get("ho", "always") == "always":
            gmsh.option.setNumber("Mesh.HighOrderOptimize", 2)
            gmsh.model.mesh.optimize("HighOrderElastic"); gmsh.model.mesh.optimize("HighOrder")
        nt, X, eids, conn = fc.gmsh_tet10(gmsh)
        getn = lambda ss: np.unique(np.concatenate([gmsh.model.mesh.getNodes(2, s, True)[0] for s in ss])).astype(np.int64)
        fixn, symn, filn = getn(S["fixed"]), getn(S["sym"]), getn(S["fil"])
        ul = {k: fc.tri6_traction_loads(gmsh, S["load"], v)[0]
              for k, v in {"X": [0.5, 0, 0], "Y": [0, 0.5, 0], "Z": [0, 0, 0.5]}.items()}
    finally:
        gmsh.finalize()
    symf = np.setdiff1d(symn, fixn)
    res = {}
    for k in "XYZ":
        wd = os.path.join(workroot, "%s_%s" % (mesh_name, k)); os.makedirs(wd, exist_ok=True)
        bcs = {"FIX": (fixn, [1, 2, 3]), "SYM": (symf, [3] if k in "XY" else [1, 2])}
        fc.write_inp(os.path.join(wd, "job.inp"), nt, X, eids, conn, bcs, ul[k], None, solver="PARDISO")
        ok, dt, rss = fc.run_ccx(wd, "job", nthreads=cfg["ccx_threads"])
        assert ok, wd
        disp, st = fc.read_frd(os.path.join(wd, "job.frd"))
        res[k] = (np.array([st[int(n)] for n in nt]), np.array([disp[int(n)] for n in nt]))
        shutil.rmtree(wd, ignore_errors=True)
    return dict(nt=nt, X=X, filn=filn, res=res, nodes=len(nt))


def evaluate(U, angles):
    pos = {int(n): i for i, n in enumerate(U["nt"])}
    fi = np.array([pos[int(n)] for n in U["filn"]])
    onp = np.abs(U["X"][:, 2] - 20.0) < 1e-9
    Mop = np.array([1, 1, 1, 1, -1, -1.0])       # frd order xx yy zz xy yz zx: yz, zx flip under z-mirror
    Mu = np.array([1, 1, -1.0])
    sg = {"X": 1.0, "Y": 1.0, "Z": -1.0}
    out = []
    for th, ph in angles:
        th, ph = math.radians(th), math.radians(ph)
        Fv = 200.0 * np.array([math.sin(th) * math.cos(ph), -math.cos(th) * math.cos(ph), math.sin(ph)])
        sA = sum(Fv[i] * U["res"][k][0] for i, k in enumerate("XYZ"))
        sB = sum(Fv[i] * sg[k] * U["res"][k][0] * Mop for i, k in enumerate("XYZ"))
        avg = 0.5 * (sA + sB)
        sA = np.where(onp[:, None], avg, sA); sB = np.where(onp[:, None], avg, sB)
        uA = sum(Fv[i] * U["res"][k][1] for i, k in enumerate("XYZ"))
        uB = sum(Fv[i] * sg[k] * U["res"][k][1] * Mu for i, k in enumerate("XYZ"))
        vm = max(fc.von_mises(sA[fi]).max(), fc.von_mises(sB[fi]).max())
        dmax = max(np.linalg.norm(uA, axis=1).max(), np.linalg.norm(uB, axis=1).max())
        out.append((float(vm), float(dmax)))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("outdir"); ap.add_argument("--config", default=os.path.join(HERE, "config.json"))
    a = ap.parse_args()
    cfg = json.load(open(a.config))
    vers = RF.versions(cfg); H = RF.config_hash(cfg, vers)
    os.makedirs(a.outdir, exist_ok=True)
    P = pd.concat([pd.read_csv(os.path.join(HERE, "points/control_pool.csv")).assign(set="pool"),
                   pd.read_csv(os.path.join(HERE, "points/control_test.csv")).assign(set="test"),
                   pd.read_csv(os.path.join(HERE, "points/control_B.csv")).assign(set="B")])   # REF2 truth for control B
    rows = []
    for mesh in ["ORD1", "REF2"]:
        t0 = time.time()
        U = unit_solves(cfg, mesh, tuple(cfg["control_geometry"]), os.path.join(a.outdir, "work"))
        ev = evaluate(U, list(zip(P.theta_deg, P.phi_deg)))
        for (cp, th, ph, s), (vm, dm) in zip(P[["cp", "theta_deg", "phi_deg", "set"]].values, ev):
            rows.append(dict(cp=int(cp), set=s, theta_deg=th, phi_deg=ph, mesh=mesh, vm_fil_avg=vm, max_def=dm,
                             nodes_half=U["nodes"], config_hash=H))
        print(mesh, "done", round(time.time() - t0, 1), "s", flush=True)
    df = pd.DataFrame(rows)
    tmp = os.path.join(a.outdir, "control_A.csv.tmp"); df.to_csv(tmp, index=False)
    os.replace(tmp, os.path.join(a.outdir, "control_A.csv"))
    shutil.rmtree(os.path.join(a.outdir, "work"), ignore_errors=True)
    print("wrote", len(df), "rows")
