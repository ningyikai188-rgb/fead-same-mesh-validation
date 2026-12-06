"""bracket2.py - one parametric L-bracket solve (Gmsh/OpenCASCADE -> C3D10 -> CalculiX), production version.

Usage as a worker:  python3 bracket2.py JOB.json RESULT.json
  JOB.json  : {"key", "point": {"case","t","r","d","xh"}, "mesh": {...}, "opts": {...}, "config_hash"}
  RESULT.json is written atomically (tmp file + rename). A tensor file RESULT.npz is written next to it.

Geometry = ANSYS Discovery script ("支架几何脚本"): L-section in XY, outer corner at the origin, vertical leg +Y,
horizontal leg +X, width +Z (0..40). Legs 100 mm, thickness t, inner fillet centre (t+r, t+r) radius r.
Hole: axis along Y, centre (x = xh, z = 20), diameter d, through the horizontal leg.
Fixed: x = 0 face. Load: 200 N in -Y (default; job['load'] overrides) as a uniform traction on the x = 100 face.
Fillet face: cylindrical face with centroid x < 20. Hole face: cylindrical face with centroid x > 20.
Half model: z <= 20 with u_z = 0 on z = 20 (symmetric load only).

mesh spec keys:
  name, hg, hf (None -> curvature sizing with curv_n elements per 2*pi, capped at hg), growth (size slope, 0.85 =
  growth rate 1.85), half (bool), band (None or {"width": w, "size": hb}: size <= hb within distance w of the
  fillet face, then growing with the same slope), alg2d, alg3d, seed, ho ("always" | "onfail" | "opt" | "never"),
  node_cap
opts keys: xh_perturb (mm, added to xh for remeshing), save_tensors (bool), ring_width (mm), nthreads (ccx),
  workdir
"""
import sys, os, json, math, time, shutil, traceback, hashlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fecore as fc

L, W, F = 100.0, 40.0, 200.0
RHO_KG_MM3 = 7850e-9


def mass_formula_kg(t, r, d, xh):
    return RHO_KG_MM3 * (W * (L * t + (L - t) * t + r * r * (1 - math.pi / 4)) - math.pi * (d / 2) ** 2 * t)


def build_geometry(gmsh, t, r, d, xh, half=False):
    occ = gmsh.model.occ
    p = [occ.addPoint(0, 0, 0), occ.addPoint(L, 0, 0), occ.addPoint(L, t, 0), occ.addPoint(t + r, t, 0),
         occ.addPoint(t + r, t + r, 0), occ.addPoint(t, t + r, 0), occ.addPoint(t, L, 0), occ.addPoint(0, L, 0)]
    c = [occ.addLine(p[0], p[1]), occ.addLine(p[1], p[2]), occ.addLine(p[2], p[3]),
         occ.addCircleArc(p[3], p[4], p[5]), occ.addLine(p[5], p[6]), occ.addLine(p[6], p[7]), occ.addLine(p[7], p[0])]
    s = occ.addPlaneSurface([occ.addCurveLoop(c)])
    ext = occ.extrude([(2, s)], 0, 0, W)
    vol = [e for e in ext if e[0] == 3][0]
    cyl = occ.addCylinder(xh, -1.0, W / 2, 0, t + 2.0, 0, d / 2)
    out, _ = occ.cut([vol], [(3, cyl)])
    if half:
        box = occ.addBox(-1, -1, W / 2, L + 2, L + 2, W)
        out, _ = occ.cut(out, [(3, box)])
    occ.synchronize()
    vtag = out[0][1]
    S = dict(fixed=[], load=[], fil=[], hole=[], sym=[])
    for _, sf in gmsh.model.getEntities(2):
        cx = occ.getCenterOfMass(2, sf)
        typ = gmsh.model.getType(2, sf)
        if typ == "Plane" and abs(cx[0]) < 0.01:
            S["fixed"].append(sf)
        elif typ == "Plane" and abs(cx[0] - L) < 0.01:
            S["load"].append(sf)
        elif typ == "Cylinder" and cx[0] < 20.0:
            S["fil"].append(sf)
        elif typ == "Cylinder":
            S["hole"].append(sf)
        elif half and typ == "Plane" and abs(cx[2] - W / 2) < 0.01:
            S["sym"].append(sf)
    return vtag, S, occ.getMass(3, vtag)


def set_sizes(gmsh, m, S):
    g = gmsh.option
    for k in ("General.NumThreads", "Mesh.MaxNumThreads1D", "Mesh.MaxNumThreads2D", "Mesh.MaxNumThreads3D"):
        g.setNumber(k, 1)
    g.setNumber("Mesh.RandomSeed", int(m.get("seed", 1)))
    g.setNumber("Mesh.Algorithm", int(m.get("alg2d", 6)))
    g.setNumber("Mesh.Algorithm3D", int(m.get("alg3d", 1)))
    g.setNumber("Mesh.MeshSizeMax", m["hg"])
    if m.get("hf") is None:   # curvature-based sizing only (ORD-auto)
        g.setNumber("Mesh.MeshSizeFromCurvature", int(m.get("curv_n", 12)))
        g.setNumber("Mesh.MeshSizeExtendFromBoundary", 1)
        return
    g.setNumber("Mesh.MeshSizeFromPoints", 0)
    g.setNumber("Mesh.MeshSizeFromCurvature", 0)
    g.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    hg, hf, gr = m["hg"], m["hf"], m.get("growth", 0.85)
    fld = gmsh.model.mesh.field
    f1 = fld.add("Distance")
    fld.setNumbers(f1, "SurfacesList", S["fil"])
    fld.setNumber(f1, "Sampling", 200)
    f2 = fld.add("MathEval")
    fld.setString(f2, "F", "Min(%.9g, %.9g + %.9g*F%d)" % (hg, hf, gr, f1))
    f3 = fld.add("Constant")
    fld.setNumbers(f3, "SurfacesList", S["fil"])
    fld.setNumber(f3, "IncludeBoundary", 1)
    fld.setNumber(f3, "VIn", hf)
    fld.setNumber(f3, "VOut", 1e22)
    flist = [f2, f3]
    b = m.get("band")
    if b:
        hb, w = min(b["size"], hg), b["width"]
        f5 = fld.add("Threshold")   # size hb up to distance w, then growing with the same slope up to hg
        fld.setNumber(f5, "InField", f1)
        fld.setNumber(f5, "SizeMin", hb)
        fld.setNumber(f5, "SizeMax", hg)
        fld.setNumber(f5, "DistMin", w)
        fld.setNumber(f5, "DistMax", w + max(hg - hb, 1e-6) / gr)
        flist.append(f5)
    f4 = fld.add("Min")
    fld.setNumbers(f4, "FieldsList", flist)
    fld.setAsBackgroundMesh(f4)


def fillet_distance_xy(X, t, r):
    """Distance in the XY plane from points to the quarter-cylinder fillet surface (z ignored)."""
    c = t + r
    dx, dy = X[:, 0] - c, X[:, 1] - c
    inq = (dx <= 0) & (dy <= 0)
    d_arc = np.abs(np.hypot(dx, dy) - r)
    p1 = np.hypot(X[:, 0] - c, X[:, 1] - t)
    p2 = np.hypot(X[:, 0] - t, X[:, 1] - c)
    return np.where(inq, d_arc, np.minimum(p1, p2))


def run(job):
    P, m, o = job["point"], job["mesh"], job.get("opts", {})
    t, r, d = float(P["t"]), float(P["r"]), float(P["d"])
    xh = float(P["xh"]) + float(o.get("xh_perturb", 0.0))
    half = bool(m.get("half", False))
    rec = dict(key=job["key"], config_hash=job.get("config_hash"), case=P.get("case"), t=t, r=r, d=d,
               xh=float(P["xh"]), xh_used=xh, mesh_name=m["name"], hg=m["hg"], hf=m.get("hf"),
               growth=m.get("growth", 0.85), half=int(half), band=m.get("band"), alg2d=m.get("alg2d", 6),
               seed=m.get("seed", 1), ho_mode=m.get("ho", "always"), status="FAIL", flags=[])
    for k in ("stage", "group", "rep", "set"):
        if k in job:
            rec[k] = job[k]
    import gmsh
    t0 = time.time()
    gmsh.initialize(["-noenv"]); gmsh.option.setNumber("General.Terminal", 0)
    try:
        gmsh.model.add("b")
        vtag, S, gvol = build_geometry(gmsh, t, r, d, xh, half)
        fh = 0.5 if half else 1.0
        mexp = mass_formula_kg(t, r, d, xh) * fh
        rec.update(n_faces={k: len(v) for k, v in S.items()}, mass_formula=mexp,
                   mass_err_geom=gvol * RHO_KG_MM3 / mexp - 1)
        if (len(S["fixed"]) != 1 or len(S["load"]) != 1 or len(S["fil"]) != 1 or len(S["hole"]) != 1
                or abs(rec["mass_err_geom"]) > 1e-6 or (half and not S["sym"])):
            rec["status"] = "BAD_GEOM"; return rec
        set_sizes(gmsh, m, S)
        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.setOrder(2)
        nt, X, eids, conn = fc.gmsh_tet10(gmsh)
        vol, mj0 = fc.mesh_volume_and_minjac(gmsh)
        rec["minjac_before_ho"] = mj0
        ho = m.get("ho", "always")
        rec["ho_applied"] = 0
        if ho == "always" or (ho == "onfail" and mj0 <= 0):
            gmsh.option.setNumber("Mesh.HighOrderOptimize", 2)
            gmsh.model.mesh.optimize("HighOrderElastic")
            gmsh.model.mesh.optimize("HighOrder")
            nt, X, eids, conn = fc.gmsh_tet10(gmsh)
            vol, _ = fc.mesh_volume_and_minjac(gmsh)
            rec["ho_applied"] = 1
        elif ho == "opt":          # quality optimisation of poor curved elements only (no elastic curving)
            X_before = X.copy()
            gmsh.model.mesh.optimize("HighOrder")
            nt, X, eids, conn = fc.gmsh_tet10(gmsh)
            rec["ho_moved_nodes"] = int((np.abs(X - X_before).max(axis=1) > 0).sum()) if X.shape == X_before.shape else -1
            vol, _ = fc.mesh_volume_and_minjac(gmsh)
            rec["ho_applied"] = 1
        _, mj = fc.mesh_volume_and_minjac(gmsh)
        rec.update(nodes=int(len(nt)), elems=int(len(eids)), minjac=mj, mass_mesh_err=vol / (mexp / RHO_KG_MM3) - 1,
                   mesh_s=round(time.time() - t0, 2))
        if mj <= 0:
            rec["status"] = "NEG_JAC"; return rec
        if len(nt) > int(m.get("node_cap", 10 ** 9)):
            rec["status"] = "SKIP_NODES"; return rec
        getn = lambda ss: np.unique(np.concatenate([gmsh.model.mesh.getNodes(2, s, True)[0] for s in ss])).astype(np.int64)
        fixn, filn, holen = getn(S["fixed"]), getn(S["fil"]), getn(S["hole"])
        lv = np.asarray(job.get("load", [0.0, -F, 0.0]), float)    # total force vector on the end face (N)
        if half and abs(lv[2]) > 0:
            raise ValueError("half model needs a load symmetric about z = 20 (no z component)")
        rec["load"] = lv.tolist()
        loads, Aload = fc.tri6_traction_loads(gmsh, S["load"], list(lv * fh))
        rec["load_area_err"] = Aload / (t * W * fh) - 1
        bcs = {"FIX": (fixn, [1, 2, 3])}
        if half:
            bcs["SYM"] = (np.setdiff1d(getn(S["sym"]), fixn), [3])
        et, eg, en = gmsh.model.mesh.getElements(2, S["fil"][0])
        tri = en[0].reshape(-1, 6)[:, :3].astype(np.int64)
    finally:
        gmsh.finalize()
    pos = np.full(int(nt.max()) + 1, -1, np.int64); pos[nt] = np.arange(len(nt))
    Pt = X[pos[tri]]
    el = np.concatenate([np.linalg.norm(Pt[:, a] - Pt[:, b], axis=1) for a, b in ((0, 1), (1, 2), (2, 0))])
    rec.update(fil_tris=int(len(tri)), fil_edge_mean=float(el.mean()))
    filmask = np.zeros(int(nt.max()) + 1, bool); filmask[filn] = True
    epr = eids[filmask[conn].any(axis=1)]
    wd = os.path.join(o.get("workdir", "/tmp"), "ccx_%s_%d_%d" % (hashlib.md5(job["key"].encode()).hexdigest()[:10],
                                                                    os.getpid(), int(time.time() * 1e3) % 10 ** 6))
    os.makedirs(wd, exist_ok=True)
    nth = int(o.get("nthreads", 2))
    try:
        ok = False
        for attempt, solver in enumerate(["PARDISO", "ITERATIVE CHOLESKY"]):
            fc.write_inp(os.path.join(wd, "job.inp"), nt, X, eids, conn, bcs, loads, epr, solver=solver)
            ok, dt, rss = fc.run_ccx(wd, "job", nthreads=nth, timeout=int(o.get("ccx_timeout", 7200)))
            rec.setdefault("solve_attempts", []).append(dict(solver=solver, ok=ok, s=round(dt, 2), rss_mb=round(rss, 1)))
            if ok:
                rec.update(solver=solver, solve_s=round(dt, 2), rss_mb=round(rss, 1))
                break
        if not ok:
            rec["status"] = "CCX_FAIL"; return rec
        disp, st = fc.read_frd(os.path.join(wd, "job.frd"))
        ips = fc.read_dat_ip_stress(os.path.join(wd, "job.dat"))
    finally:
        shutil.rmtree(wd, ignore_errors=True)
    U = np.array([disp[int(n)] for n in nt])
    Sn = np.array([st[int(n)] for n in nt])          # SXX SYY SZZ SXY SYZ SZX (nodal, averaged)
    vm = fc.von_mises(Sn)
    rec["max_def"] = float(np.linalg.norm(U, axis=1).max())
    ib = int(np.argmax(vm))
    rec.update(max_vm_body=float(vm[ib]), loc_body=[round(float(v), 4) for v in X[ib]])
    fi = pos[filn]; k = fi[int(np.argmax(vm[fi]))]; xk = X[k]
    ang = math.degrees(math.atan2(-(xk[1] - (t + r)), -(xk[0] - (t + r))))
    rec.update(vm_fil_avg=float(vm[k]), loc_fil=[round(float(v), 4) for v in xk],
               fil_dist_side=float(min(xk[2], W - xk[2])), fil_dist_fixed=float(xk[0]), fil_angle_deg=ang)
    hi = pos[holen]; kh = hi[int(np.argmax(vm[hi]))]
    rec.update(vm_hole_avg=float(vm[kh]), loc_hole=[round(float(v), 4) for v in X[kh]])
    best_un, best_ip, loc_un = -1.0, -1.0, None
    cmap = dict(zip(eids.tolist(), range(len(eids))))
    filset = set(int(n) for n in filn)
    for e, ip in ips.items():
        cn = conn[cmap[e]]
        v = fc.von_mises(fc.extrapolate_ip_to_nodes(ip))
        for j, n in enumerate(cn):
            if int(n) in filset and v[j] > best_un:
                best_un = float(v[j]); loc_un = X[pos[int(n)]]
        best_ip = max(best_ip, float(fc.von_mises(ip).max()))
    rec.update(vm_fil_unavg=best_un, vm_fil_ip=best_ip, unavg_minus_avg=best_un / rec["vm_fil_avg"] - 1,
               loc_fil_unavg=[round(float(v), 4) for v in loc_un] if loc_un is not None else None)
    # automatic checks / flags (flag, keep)
    if rec["fil_dist_fixed"] < t / 2:
        rec["flags"].append("peak_near_fixed")
    if rec["fil_dist_side"] < 0.05:
        rec["flags"].append("peak_on_side_edge")
    if not (rec["vm_fil_avg"] > 0 and rec["max_def"] > 0):
        rec["flags"].append("nonpositive_result")
    if abs(rec["mass_mesh_err"]) > 1e-4:
        rec["flags"].append("mesh_volume_off")
    # compressed tensors: nodes within ring_width of the fillet face, and within 1 mm of the hole surface
    if o.get("save_tensors", True):
        rw = float(o.get("ring_width", max(r, t / 2)))
        ring = fillet_distance_xy(X, t, r) <= rw
        hd = np.abs(np.hypot(X[:, 0] - xh, X[:, 2] - W / 2) - d / 2)
        hole_ring = hd <= float(o.get("hole_ring_width", 1.0))
        sel = ring | hole_ring
        rec["tensor_nodes"] = int(sel.sum())
        npz = job.get("_npz_path")
        if npz:
            tmp = npz + ".tmp.npz"
            np.savez_compressed(tmp, node=nt[sel].astype(np.int32), xyz=X[sel].astype(np.float32),
                                s=Sn[sel].astype(np.float32), u=U[sel].astype(np.float32),
                                is_fil=filmask[nt[sel]], in_ring=ring[sel], in_hole_ring=hole_ring[sel])
            os.replace(tmp, npz)
    rec["total_s"] = round(time.time() - t0, 2)
    rec["status"] = "Done"
    return rec


def main(job_path, out_path):
    job = json.load(open(job_path))
    job["_npz_path"] = os.path.splitext(out_path)[0] + ".npz"
    try:
        rec = run(job)
    except Exception:
        rec = dict(key=job.get("key"), config_hash=job.get("config_hash"), status="ERROR",
                   err=traceback.format_exc()[-3000:])
    tmp = out_path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(rec, f)
    os.replace(tmp, out_path)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
