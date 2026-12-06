"""shaft.py - one stepped-shaft solve (Gmsh/OpenCASCADE -> C3D10 -> CalculiX), design v2.5 section 2.3
(production version 2026-12-02: reference half model cut at y = 0, decided 12-02, design 2.3 "试点记录和两项决定").

Usage as a worker:  python3 shaft.py JOB.json RESULT.json      (RESULT.npz with fillet tensors is written next to it)

Geometry: shaft axis = x. Large segment x in [-Lb, 0], diameter D; small segment x in [0, Ls], diameter d = 20;
shoulder fillet of radius r between the shoulder face (x = 0) and the small segment (OCC fillet of the circular edge).
Defaults: Ls = 2d = 40 mm, Lb = 1.5 D (job["lengths"] may override them). Remeshing perturbation (error budget):
opts["lb_perturb"] (mm) is added to Lb, i.e. the fixed end moves by a negligible amount and the mesh changes.
Supports: large end face (x = -Lb) fully fixed. Small end face (x = Ls): *RIGID BODY with reference node at
(Ls, 0, 0); loads are pure moments on its rotation node.
Unit load cases (linear, combined in post-processing):
  B: bending moment Mz = sigma_nom * pi d^3 / 32 with sigma_nom = 100 MPa (bending in the x-y plane)
  T: torque      Mx = tau_nom * pi d^3 / 16 with tau_nom = 100 MPa
  stress(k) = S_B + k * S_T, k = tau_nom / sigma_nom in [0, 1]
Half model (reference mesh): y >= 0, cut plane y = 0 (contains the axis, normal to the bending direction y), so the
bending peak line (phi = 0, y = +d/2) lies inside the half model. Both unit cases are ANTISYMMETRIC about y = 0:
  plane y = 0: u_x = u_z = 0; rigid-body reference node: u_x = u_z = 0; rotation node: rotation about y = 0.
  Moments are halved on the half model.
  Mirror side (y < 0) in post-processing: S' = -(R S R), R = diag(1, -1, 1) (xy and yz flip, then x -1), for both
  cases and therefore for any combination S_B + k S_T. Von Mises is identical on both sides; the sign matters for
  nodes on the plane (two-sided average) and for principal stresses.

mesh spec keys: name, hg (global cap), hf (fillet face size), growth (size slope, 0.85 = growth rate 1.85),
  half (bool), near (None or {"xlim": 20, "size": 1.5}: size <= 1.5 for |x| <= 20), alg2d, alg3d, seed, ho, node_cap
job keys: key, point {dp (or sp), r, D, k (optional: the point's own torsion/bending ratio)}, set, mesh {...}, lengths (optional {"Ls", "Lb"}), cases (default ["B", "T"]),
  combo_k (optional: also solve the combined load directly, full model only, with *EL PRINT on every element),
  opts {nthreads, workdir, slab_x (default d), slab_tol (default 0.75)}, config_hash
"""
import sys, os, json, math, time, shutil, traceback, hashlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.environ.get("BRACKET_PKG", os.path.join(HERE, "..", "pkg")))
import fecore as fc          # unchanged helpers from the frozen bracket package (mesh export, I/O, von Mises)

d = 20.0
SIG_NOM = 100.0
M_UNIT = SIG_NOM * math.pi * d ** 3 / 32.0      # N mm
T_UNIT = SIG_NOM * math.pi * d ** 3 / 16.0      # N mm
MOP_FRD = np.array([1, 1, 1, -1, -1, 1.0])       # frd order xx yy zz xy yz zx: xy, yz flip under y -> -y
MOP_DAT = np.array([1, 1, 1, -1, 1, -1.0])       # dat order xx yy zz xy xz yz: xy, yz flip under y -> -y
CASE_SIGN = {"B": -1.0, "T": -1.0}               # both unit cases antisymmetric about y = 0
XMIR = np.array([1, -1, 1.0])                    # coordinates of the mirror side
PLANE_AXIS = 1                                   # cut plane y = 0


def default_lengths(D):
    return dict(Ls=2.0 * d, Lb=1.5 * D)


def volume_formula(D, r, Ls, Lb):
    Af = r * r * (1 - math.pi / 4)                                    # fillet cross-section (square minus quarter disc)
    yb = d / 2 + r * (10 - 3 * math.pi) / (3 * (4 - math.pi))         # its centroid radius (Pappus)
    return math.pi * (D / 2) ** 2 * Lb + math.pi * (d / 2) ** 2 * Ls + 2 * math.pi * yb * Af


def build_geometry(gmsh, D, r, Ls, Lb, half=False):
    occ = gmsh.model.occ
    b = occ.addCylinder(-Lb, 0, 0, Lb, 0, 0, D / 2)
    s = occ.addCylinder(0, 0, 0, Ls, 0, 0, d / 2)
    out, _ = occ.fuse([(3, b)], [(3, s)])
    occ.synchronize()
    edges = [t for _, t in gmsh.model.getEntities(1) if gmsh.model.getType(1, t) == "Circle" and
             np.allclose(gmsh.model.getBoundingBox(1, t), (0, -d / 2, -d / 2, 0, d / 2, d / 2), atol=1e-6)]
    if len(edges) != 1:
        raise RuntimeError("shoulder edge not found: %s" % edges)
    out = occ.fillet([out[0][1]], edges, [r])
    occ.synchronize()
    if half:
        bx = occ.addBox(-Lb - 1, -D, -D, Lb + Ls + 2, D, 2 * D)        # removes y < 0
        out, _ = occ.cut(out, [(3, bx)])
        occ.synchronize()
    vtag = out[0][1]
    S = dict(fixed=[], load=[], fil=[], sym=[])
    for _, sf in gmsh.model.getEntities(2):
        cx = occ.getCenterOfMass(2, sf)
        typ = gmsh.model.getType(2, sf)
        bb = gmsh.model.getBoundingBox(2, sf)
        if typ == "Plane" and abs(bb[0] + Lb) < 1e-6 and abs(bb[3] + Lb) < 1e-6:
            S["fixed"].append(sf)
        elif typ == "Plane" and abs(bb[0] - Ls) < 1e-6 and abs(bb[3] - Ls) < 1e-6:
            S["load"].append(sf)
        elif typ == "Torus":
            S["fil"].append(sf)
        elif half and typ == "Plane" and abs(bb[1]) < 1e-6 and abs(bb[4]) < 1e-6:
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
    nr = m.get("near")
    if nr:   # reference mesh: size <= nr["size"] for |x| <= xlim, then growing with the same slope up to hg
        hn, xl = min(nr["size"], hg), nr["xlim"]
        f5 = fld.add("Box")
        fld.setNumber(f5, "VIn", hn)
        fld.setNumber(f5, "VOut", 1e22)
        for k, v in (("XMin", -xl), ("XMax", xl), ("YMin", -1e3), ("YMax", 1e3), ("ZMin", -1e3), ("ZMax", 1e3)):
            fld.setNumber(f5, k, v)
        fld.setNumber(f5, "Thickness", max(hg - hn, 1e-6) / gr)
        flist.append(f5)
    f4 = fld.add("Min")
    fld.setNumbers(f4, "FieldsList", flist)
    fld.setAsBackgroundMesh(f4)


def write_inp(path, nt, X, eids, conn, bcs, load_nodes, refn, rotn, xref, ref_bc, rot_bc, moment, elprint,
              nodeprint_all=False, solver="PARDISO"):
    """bcs: dict name -> (nodes, dofs). ref_bc / rot_bc: dof lists fixed on the reference / rotation node.
    moment: (Mx, My, Mz) on the rotation node. elprint: element ids for *EL PRINT (or None)."""
    def nset(f, name, nodes):
        f.write("*NSET, NSET=%s\n" % name)
        nodes = list(nodes)
        for i in range(0, len(nodes), 16):
            f.write(",".join(str(int(n)) for n in nodes[i:i + 16]) + "\n")
    with open(path, "w") as f:
        f.write("*HEADING\nstepped shaft\n*NODE, NSET=NALL\n")
        for t, p in zip(nt, X):
            f.write("%d,%.10g,%.10g,%.10g\n" % (t, p[0], p[1], p[2]))
        f.write("%d,%.10g,0,0\n%d,%.10g,0,0\n" % (refn, xref, rotn, xref))
        f.write("*ELEMENT, TYPE=C3D10, ELSET=EALL\n")
        for e, c in zip(eids, conn):
            f.write("%d," % e + ",".join(str(int(x)) for x in c) + "\n")
        for name, (nodes, _) in bcs.items():
            nset(f, name, nodes)
        nset(f, "LOADN", load_nodes)
        nset(f, "NREFROT", [refn, rotn])
        if elprint is not None and len(elprint):
            f.write("*ELSET, ELSET=EPR\n")
            el = list(elprint)
            for i in range(0, len(el), 16):
                f.write(",".join(str(int(n)) for n in el[i:i + 16]) + "\n")
        f.write("*MATERIAL, NAME=STEEL\n*ELASTIC\n%.6g,%.6g\n" % (fc.E_MPA, fc.NU))
        f.write("*SOLID SECTION, ELSET=EALL, MATERIAL=STEEL\n")
        f.write("*RIGID BODY, NSET=LOADN, REF NODE=%d, ROT NODE=%d\n" % (refn, rotn))
        f.write("*BOUNDARY\n")
        for name, (nodes, dofs) in bcs.items():
            for k in dofs:
                f.write("%s,%d,%d\n" % (name, k, k))
        for k in ref_bc:
            f.write("%d,%d,%d\n" % (refn, k, k))
        for k in rot_bc:
            f.write("%d,%d,%d\n" % (rotn, k, k))
        f.write("*STEP\n*STATIC, SOLVER=%s\n*CLOAD\n" % solver)
        for k in range(3):
            if abs(moment[k]) > 0:
                f.write("%d,%d,%.12g\n" % (rotn, k + 1, moment[k]))
        f.write("*NODE FILE\nU\n*EL FILE\nS\n")
        f.write("*NODE PRINT, NSET=%s\nU\n" % ("NALL" if nodeprint_all else "NREFROT"))
        if elprint is not None and len(elprint):
            f.write("*EL PRINT, ELSET=EPR\nS\n")
        f.write("*END STEP\n")


def mesh_shaft(job):
    """Build geometry and mesh. Returns dict with arrays and records (gmsh finalized on return)."""
    P, m = job["point"], job["mesh"]
    r, D = float(P["r"]), float(P["D"])
    Lx = dict(default_lengths(D)); Lx.update(job.get("lengths") or {})
    Ls, Lb = float(Lx["Ls"]), float(Lx["Lb"]) + float((job.get("opts") or {}).get("lb_perturb", 0.0))
    half = bool(m.get("half", False))
    rec = dict(r=r, D=D, Ls=Ls, Lb=Lb, mesh_name=m["name"], hg=m["hg"], hf=m["hf"], growth=m.get("growth", 0.85),
               near=m.get("near"), half=int(half), seed=m.get("seed", 1), ho_mode=m.get("ho", "opt"),
               hf_over_r=m["hf"] / r, rho=2 * r / (D - d))
    import gmsh
    t0 = time.time()
    gmsh.initialize(["-noenv"]); gmsh.option.setNumber("General.Terminal", 0)
    try:
        gmsh.model.add("s")
        vtag, S, gvol = build_geometry(gmsh, D, r, Ls, Lb, half)
        vexp = volume_formula(D, r, Ls, Lb) * (0.5 if half else 1.0)
        rec.update(n_faces={k: len(v) for k, v in S.items()}, vol_formula=vexp, vol_err_geom=gvol / vexp - 1)
        if (len(S["fixed"]) != 1 or len(S["load"]) != 1 or len(S["fil"]) not in ((1, 2) if half else (1,))
                or abs(rec["vol_err_geom"]) > 1e-6 or (half and len(S["sym"]) != 1)):
            rec["status"] = "BAD_GEOM"; return rec, None
        set_sizes(gmsh, m, S)
        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.setOrder(2)
        nt, X, eids, conn = fc.gmsh_tet10(gmsh)
        vol, mj0 = fc.mesh_volume_and_minjac(gmsh)
        rec["minjac_before_ho"] = mj0
        ho = m.get("ho", "opt")
        rec["ho_applied"] = 0
        if ho == "opt":          # production rule (design v2.2, Q2): quality optimisation of poor curved elements only
            Xb = X.copy()
            gmsh.model.mesh.optimize("HighOrder")
            nt, X, eids, conn = fc.gmsh_tet10(gmsh)
            rec["ho_moved_nodes"] = int((np.abs(X - Xb).max(axis=1) > 0).sum()) if X.shape == Xb.shape else -1
            vol, _ = fc.mesh_volume_and_minjac(gmsh)
            rec["ho_applied"] = 1
        _, mj = fc.mesh_volume_and_minjac(gmsh)
        rec.update(nodes=int(len(nt)), elems=int(len(eids)), minjac=mj, vol_mesh_err=vol / vexp - 1,
                   mesh_s=round(time.time() - t0, 2))
        if mj <= 0:
            rec["status"] = "NEG_JAC"; return rec, None
        if len(nt) > int(m.get("node_cap", 10 ** 9)):
            rec["status"] = "SKIP_NODES"; return rec, None
        getn = lambda ss: np.unique(np.concatenate([gmsh.model.mesh.getNodes(2, s, True)[0] for s in ss])).astype(np.int64)
        G = dict(fixn=getn(S["fixed"]), loadn=getn(S["load"]), filn=getn(S["fil"]),
                 symn=getn(S["sym"]) if half else np.zeros(0, np.int64))
        tri = []
        for s in S["fil"]:
            et, eg, en = gmsh.model.mesh.getElements(2, s)
            tri.append(en[0].reshape(-1, 6)[:, :3].astype(np.int64))
        G["filtri"] = np.vstack(tri)
    finally:
        gmsh.finalize()
    G.update(nt=nt, X=X, eids=eids, conn=conn, Ls=Ls, Lb=Lb, half=half, r=r, D=D)
    pos = np.full(int(nt.max()) + 1, -1, np.int64); pos[nt] = np.arange(len(nt))
    Pt = X[pos[G["filtri"]]]
    el = np.concatenate([np.linalg.norm(Pt[:, a] - Pt[:, b], axis=1) for a, b in ((0, 1), (1, 2), (2, 0))])
    rec.update(fil_tris=int(len(G["filtri"])), fil_edge_mean=float(el.mean()))
    G["pos"] = pos
    return rec, G


def case_setup(G, case):
    """Boundary conditions and moment vector for case 'B', 'T' or ('C', k) (combined; full model only)."""
    fixn, loadn = G["fixn"], G["loadn"]
    bcs = {"FIX": (fixn, [1, 2, 3])}
    if case == "B":
        mom = (0.0, 0.0, M_UNIT)
    elif case == "T":
        mom = (T_UNIT, 0.0, 0.0)
    else:
        k = case[1]
        mom = (k * T_UNIT, 0.0, M_UNIT)
        ref_bc, rot_bc, symdofs = [], [], None
    if G["half"]:
        if case not in ("B", "T"):
            raise ValueError("combined load needs the full model")
        mom = tuple(0.5 * v for v in mom)
        symf = np.setdiff1d(np.setdiff1d(G["symn"], fixn), loadn)
        bcs["SYM"] = (symf, [1, 3])            # antisymmetric about y = 0 (both cases)
        ref_bc, rot_bc = [1, 3], [2]
    else:
        ref_bc, rot_bc = [], []
    return bcs, ref_bc, rot_bc, mom


def node_print_u(path):
    """*NODE PRINT displacements (7 significant digits): dict node -> [u1, u2, u3]."""
    U, on = {}, False
    for ln in open(path):
        if "displacements (vx,vy,vz)" in ln:
            on = True; continue
        if on:
            s = ln.split()
            if len(s) == 4:
                try:
                    U[int(s[0])] = [float(v) for v in s[1:]]
                except ValueError:
                    on = False
            elif s:
                on = False
    return U


def solve_case(G, case, wd, nth, elprint, nodeprint_all=False):
    nt = G["nt"]
    refn, rotn = int(nt.max()) + 1, int(nt.max()) + 2
    bcs, ref_bc, rot_bc, mom = case_setup(G, case)
    attempts = []
    for solver in ("PARDISO", "ITERATIVE CHOLESKY"):     # design section 5: retry once with the iterative solver
        write_inp(os.path.join(wd, "job.inp"), nt, G["X"], G["eids"], G["conn"], bcs, G["loadn"], refn, rotn, G["Ls"],
                  ref_bc, rot_bc, mom, elprint, nodeprint_all, solver=solver)
        ok, dt, rss = fc.run_ccx(wd, "job", nthreads=nth, timeout=7200)
        attempts.append(dict(solver=solver, ok=ok, s=round(dt, 2), rss_mb=round(rss, 1)))
        if ok:
            break
    out = dict(ok=ok, s=round(sum(a["s"] for a in attempts), 2), rss_mb=max(a["rss_mb"] for a in attempts),
               solver=attempts[-1]["solver"], attempts=attempts)
    if not ok:
        return out, None
    disp, st = fc.read_frd(os.path.join(wd, "job.frd"))
    ips = fc.read_dat_ip_stress(os.path.join(wd, "job.dat")) if elprint is not None else {}
    Sn = np.array([st[int(n)] for n in nt])
    U = np.array([disp[int(n)] for n in nt])
    pu = node_print_u(os.path.join(wd, "job.dat"))
    rot = np.array(pu[rotn]); ref = np.array(pu[refn])
    if nodeprint_all:
        U = np.array([pu[int(n)] for n in nt])
    for fn in os.listdir(wd):
        os.remove(os.path.join(wd, fn))
    return out, dict(S=Sn, U=U, rot=rot, ref=ref, ips=ips)


def fillet_data(G, R, epr):
    """Per case: nodal (averaged) tensors at fillet nodes and unaveraged (IP-extrapolated) tensors at
    (element, fillet node) pairs, plus raw IP tensors of the fillet elements."""
    pos, conn, eids, X = G["pos"], G["conn"], G["eids"], G["X"]
    fi = pos[G["filn"]]
    filmask = np.zeros(int(G["nt"].max()) + 1, bool); filmask[G["filn"]] = True
    cmap = dict(zip(eids.tolist(), range(len(eids))))
    pair_node, pair_elem = [], []
    for e in epr:
        cn = conn[cmap[int(e)]]
        for j, n in enumerate(cn):
            if filmask[n]:
                pair_node.append(pos[n]); pair_elem.append((int(e), j))
    pair_node = np.array(pair_node)
    out = dict(fil_idx=fi, pair_idx=pair_node)
    for c, Rc in R.items():
        out["S_" + c] = Rc["S"][fi]
        un = np.empty((len(pair_elem), 6)); ipa = []
        cache = {}
        for i, (e, j) in enumerate(pair_elem):
            if e not in cache:
                cache[e] = fc.extrapolate_ip_to_nodes(Rc["ips"][e])
            un[i] = cache[e][j]
        out["U_" + c] = un
        out["IP_" + c] = np.stack([Rc["ips"][int(e)] for e in epr])
    return out


def combine(G, FD, R, k):
    """Fillet von Mises maxima for stress = S_B + k S_T over the whole circumference (mirror side for half models).
    Returns averaged, unaveraged, IP maxima, location of the averaged maximum and the small-end rotation."""
    X = G["X"]
    sides = [(1.0, 1.0, np.array([1, 1, 1.0]))]
    if G["half"]:
        sides.append((CASE_SIGN["B"], CASE_SIGN["T"], XMIR))
    best = dict(avg=-1.0, unavg=-1.0, ip=-1.0)
    loc = None
    fx = X[FD["fil_idx"]]
    onp = np.abs(fx[:, PLANE_AXIS]) < 1e-9
    for si, (sB, sT, xm) in enumerate(sides):
        mf = MOP_FRD if si else np.ones(6)
        md = MOP_DAT if si else np.ones(6)
        Sa = sB * FD["S_B"] * mf + k * sT * FD["S_T"] * mf
        if G["half"]:   # nodes on the symmetry plane: two-sided average (as in control_a.py)
            Sa0 = FD["S_B"] + k * FD["S_T"]
            Sa1 = CASE_SIGN["B"] * FD["S_B"] * MOP_FRD + k * CASE_SIGN["T"] * FD["S_T"] * MOP_FRD
            Sa = np.where(onp[:, None], 0.5 * (Sa0 + Sa1), Sa)
        vm = fc.von_mises(Sa)
        i = int(np.argmax(vm))
        if vm[i] > best["avg"]:
            best["avg"] = float(vm[i]); loc = fx[i] * xm
        Su = sB * FD["U_B"] * md + k * sT * FD["U_T"] * md
        best["unavg"] = max(best["unavg"], float(fc.von_mises(Su).max()))
        Si = sB * FD["IP_B"] * md + k * sT * FD["IP_T"] * md
        best["ip"] = max(best["ip"], float(fc.von_mises(Si).max()))
    rot = R["B"]["rot"] + k * R["T"]["rot"]
    rr = math.hypot(loc[1], loc[2])
    return dict(vm_fil_avg=best["avg"], vm_fil_unavg=best["unavg"], vm_fil_ip=best["ip"],
                unavg_minus_avg=best["unavg"] / best["avg"] - 1, loc_fil=[round(float(v), 4) for v in loc],
                fil_angle_deg=math.degrees(math.atan2(d / 2 + G["r"] - rr, G["r"] - loc[0])),
                rot_end=float(np.linalg.norm(rot)), rot_vec=[float(v) for v in rot])


def nominal_check(G, R, x0, tol):
    """Beam theory at the small-segment section x = x0: bending sigma_xx = a*y + b fitted over the slab
    |x - x0| <= tol (max = |a| d/2), torsion tau = sqrt(sxy^2 + szx^2) = c * rho (max = c d/2)."""
    X = G["X"]
    sel = np.abs(X[:, 0] - x0) <= tol
    y, z = X[sel, 1], X[sel, 2]
    rho = np.hypot(y, z)
    SB = R["B"]["S"][sel]
    A = np.c_[y, np.ones_like(y)]
    a, b = np.linalg.lstsq(A, SB[:, 0], rcond=None)[0]
    sig_fit = abs(a) * d / 2
    surf = rho > d / 2 - 1e-3
    sig_surf = float(np.polyfit(y[surf], SB[surf, 0], 1)[0] * d / 2)     # same fit, surface nodes only
    ST = R["T"]["S"][sel]
    tau = np.hypot(ST[:, 3], ST[:, 5])
    c = float((tau * rho).sum() / (rho * rho).sum())
    tau_fit = c * d / 2
    tau_surf = float(tau[surf].mean())
    return dict(slab_x=x0, slab_tol=tol, slab_nodes=int(sel.sum()), surf_nodes=int(surf.sum()),
                sig_nom=SIG_NOM, sig_fit=float(sig_fit), sig_fit_err=float(sig_fit / SIG_NOM - 1),
                sig_surf=float(abs(sig_surf)), sig_surf_err=float(abs(sig_surf) / SIG_NOM - 1),
                tau_nom=SIG_NOM, tau_fit=float(tau_fit), tau_fit_err=float(tau_fit / SIG_NOM - 1),
                tau_surf=tau_surf, tau_surf_err=float(tau_surf / SIG_NOM - 1),
                sxx_offset=float(b))


def run(job):
    m, o = job["mesh"], job.get("opts", {})
    P0 = job["point"]
    rec = dict(key=job["key"], config_hash=job.get("config_hash"), sp=P0.get("sp"), dp=P0.get("dp"),
               k_point=(float(P0["k"]) if P0.get("k") is not None else None), status="FAIL", flags=[],
               lb_perturb=float((job.get("opts") or {}).get("lb_perturb", 0.0)))
    for k in ("stage", "group", "variant", "set", "rep"):
        if k in job:
            rec[k] = job[k]
    t0 = time.time()
    r0, G = mesh_shaft(job)
    rec.update(r0)
    if G is None:
        return rec
    rec.setdefault("status", "FAIL")
    pos, conn, eids = G["pos"], G["conn"], G["eids"]
    filmask = np.zeros(int(G["nt"].max()) + 1, bool); filmask[G["filn"]] = True
    epr = eids[filmask[conn].any(axis=1)]
    wd = os.path.join(o.get("workdir", "/tmp"), "ccx_%s_%d_%d" % (hashlib.md5(job["key"].encode()).hexdigest()[:10],
                                                                    os.getpid(), int(time.time() * 1e3) % 10 ** 6))
    os.makedirs(wd, exist_ok=True)
    nth = int(o.get("nthreads", 1))
    R = {}
    try:
        for c in job.get("cases", ["B", "T"]):
            info, Rc = solve_case(G, c, wd, nth, epr)
            rec["solve_" + c] = info
            if Rc is None:
                rec["status"] = "CCX_FAIL"; return rec
            R[c] = Rc
        if job.get("combo_k") is not None:          # pilot check 2: direct combined load vs superposition
            k = float(job["combo_k"])
            info_all = []
            for c in ("B", "T"):                       # re-solve unit cases with *EL PRINT on every element
                info, Rc = solve_case(G, c, wd, nth, eids, nodeprint_all=True)
                info_all.append(info); R[c + "_all"] = Rc
            info, Rc = solve_case(G, ("C", k), wd, nth, eids, nodeprint_all=True)
            info_all.append(info)
            if Rc is None or any(not i["ok"] for i in info_all):
                rec["status"] = "CCX_FAIL"; return rec
            ip_err = ip_scale = 0.0
            for e in eids:
                ref = R["B_all"]["ips"][int(e)] + k * R["T_all"]["ips"][int(e)]
                ip_err = max(ip_err, float(np.abs(Rc["ips"][int(e)] - ref).max()))
                ip_scale = max(ip_scale, float(np.abs(ref).max()))
            Usup = R["B_all"]["U"] + k * R["T_all"]["U"]
            u_err = float(np.abs(Rc["U"] - Usup).max()); u_scale = float(np.abs(Usup).max())
            Ssup = R["B_all"]["S"] + k * R["T_all"]["S"]
            fi = pos[G["filn"]]
            vm_sup = float(fc.von_mises(Ssup[fi]).max()); vm_dir = float(fc.von_mises(Rc["S"][fi]).max())
            rec["superposition"] = dict(k=k, note="IP stresses and displacements from .dat (7 significant digits); "
                                        "fillet von Mises from nodal .frd stresses (5 significant digits)", ip_max_abs_err=ip_err, ip_scale=ip_scale, ip_rel_err=ip_err / ip_scale,
                                        u_max_abs_err=u_err, u_scale=u_scale, u_rel_err=u_err / u_scale,
                                        vm_fil_direct=vm_dir, vm_fil_superposed=vm_sup,
                                        vm_rel_diff=vm_sup / vm_dir - 1,
                                        rot_direct=Rc["rot"].tolist(),
                                        rot_superposed=(R["B_all"]["rot"] + k * R["T_all"]["rot"]).tolist())
    finally:
        shutil.rmtree(wd, ignore_errors=True)
    solves = [rec["solve_" + c] for c in job.get("cases", ["B", "T"])]
    rec.update(solve_s=round(sum(s["s"] for s in solves), 2), rss_mb=max(s["rss_mb"] for s in solves))
    FD = fillet_data(G, {c: R[c] for c in ("B", "T")}, epr)
    rec["k_results"] = {("%g" % k): combine(G, FD, R, k) for k in (0.0, 0.25, 0.5, 0.75, 1.0)}
    if rec["k_point"] is not None:          # production: the point's own k is the main result of the row
        cp = combine(G, FD, R, rec["k_point"])
        rec.update({q: cp[q] for q in ("vm_fil_avg", "vm_fil_unavg", "vm_fil_ip", "unavg_minus_avg", "loc_fil",
                                       "fil_angle_deg", "rot_end", "rot_vec")})
        if not (1.0 <= cp["fil_angle_deg"] <= 89.0):
            rec["flags"].append("peak_on_fillet_edge")
    # pure torsion (for the Kt check later): stress = S_T only
    FDt = dict(FD); FDt["S_B"] = 0 * FD["S_B"]; FDt["U_B"] = 0 * FD["U_B"]; FDt["IP_B"] = 0 * FD["IP_B"]
    rt = combine(G, FDt, R, 1.0)
    rec["torsion_only"] = {kk: rt[kk] for kk in ("vm_fil_avg", "vm_fil_unavg", "vm_fil_ip", "loc_fil")}
    # maximum principal stress for bending only (Tipton et al. give Kt for both max principal and von Mises)
    SBf = FD["S_B"]
    ev = []
    for s in SBf:
        T3 = np.array([[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]])
        ev.append(np.linalg.eigvalsh(T3))
    ev = np.array(ev)
    s1 = ev[:, -1].max()                     # this side
    if G["half"]:                            # mirror side: S' = -(R S R) -> principal stresses -sigma_3 .. -sigma_1
        s1 = max(s1, (-ev[:, 0]).max())
    rec["bending_max_principal"] = float(s1)
    rec["nominal"] = nominal_check(G, R, float(o.get("slab_x", d)), float(o.get("slab_tol", 0.75)))
    # body maxima (where is the largest stress outside the fillet? for information)
    vmB = fc.von_mises(R["B"]["S"]); ib = int(np.argmax(vmB))
    rec.update(max_vm_body_B=float(vmB[ib]), loc_body_B=[round(float(v), 3) for v in G["X"][ib]])
    if rec["k_results"]["0"]["vm_fil_avg"] <= 0 or rec["k_results"]["1"]["vm_fil_avg"] <= 0:
        rec["flags"].append("nonpositive_result")
    if abs(rec["vol_mesh_err"]) > 1e-4:
        rec["flags"].append("mesh_volume_off")
    npz = job.get("_npz_path")
    if npz:
        tmp = npz + ".tmp.npz"
        X = G["X"]
        np.savez_compressed(tmp, fil_xyz=X[FD["fil_idx"]].astype(np.float32),
                            pair_xyz=X[FD["pair_idx"]].astype(np.float32),
                            S_B=FD["S_B"].astype(np.float32), S_T=FD["S_T"].astype(np.float32),
                            U_B=FD["U_B"].astype(np.float32), U_T=FD["U_T"].astype(np.float32),
                            IP_B=FD["IP_B"].astype(np.float32), IP_T=FD["IP_T"].astype(np.float32),
                            rot_B=R["B"]["rot"], rot_T=R["T"]["rot"], half=G["half"])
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
