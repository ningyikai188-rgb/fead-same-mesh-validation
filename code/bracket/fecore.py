"""fecore.py - shared helpers for the open-source pipeline (Gmsh mesh -> CalculiX C3D10 -> results).

Units: mm, N, MPa (tonne/mm^3 for density). Material = same values as ANSYS default Structural Steel:
E = 200 GPa, nu = 0.3, rho = 7850 kg/m^3.
"""
import os, subprocess, time, math, re
import numpy as np

E_MPA = 200000.0
NU = 0.3

# Gmsh 10-node tet -> CalculiX/Abaqus C3D10 node order (last two mid-edge nodes swapped)
PERM_TET10 = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]

# CalculiX C3D10 default 4-point rule: IP k sits near corner k (barycentric a on corner k, b elsewhere)
_A = 0.585410196624968
_B = 0.138196601125011


def gmsh_tet10(gmsh, vol_tag=-1):
    """Return node tags, coords (N,3), and C3D10 connectivity (M,10) of all 10-node tets."""
    ntags, xyz, _ = gmsh.model.mesh.getNodes()
    xyz = xyz.reshape(-1, 3)
    etypes, etags, enodes = gmsh.model.mesh.getElements(3, vol_tag)
    conn = None
    for et, eg, en in zip(etypes, etags, enodes):
        if et == 11:
            conn = en.reshape(-1, 10)[:, PERM_TET10]
            eids = eg
    if conn is None:
        raise RuntimeError("no 10-node tets")
    # drop orphan nodes (e.g. the fillet arc centre point is a geometric vertex but belongs to no element)
    used = np.zeros(int(ntags.max()) + 1, bool); used[conn.ravel()] = True
    keep = used[ntags.astype(np.int64)]
    return ntags[keep].astype(np.int64), xyz[keep], eids.astype(np.int64), conn.astype(np.int64)


def mesh_volume_and_minjac(gmsh):
    """Volume of the curved quadratic mesh by Gauss integration, and min Jacobian determinant."""
    loc, w = gmsh.model.mesh.getIntegrationPoints(11, "Gauss4")
    _, dets, _ = gmsh.model.mesh.getJacobians(11, loc)
    dets = dets.reshape(-1, len(w))
    vol = float((dets * w[None, :]).sum())
    return vol, float(dets.min())


def tri6_traction_loads(gmsh, surf_tags, total_force_vec):
    """Consistent nodal loads for a uniform traction on (flat) 6-node triangles.
    For a 6-node triangle under uniform traction, corner nodes get 0 and each mid-side node gets A/3."""
    tris = []
    for s in surf_tags:
        et, eg, en = gmsh.model.mesh.getElements(2, s)
        for a, b in zip(et, en):
            if a == 9:
                tris.append(b.reshape(-1, 6))
    tris = np.vstack(tris).astype(np.int64)
    ntags, xyz, _ = gmsh.model.mesh.getNodes()
    pos = {int(t): i for i, t in enumerate(ntags)}
    X = xyz.reshape(-1, 3)
    areas = np.empty(len(tris))
    for i, tr in enumerate(tris):
        p0, p1, p2 = X[pos[tr[0]]], X[pos[tr[1]]], X[pos[tr[2]]]
        areas[i] = 0.5 * np.linalg.norm(np.cross(p1 - p0, p2 - p0))
    A = areas.sum()
    q = np.asarray(total_force_vec, float) / A
    loads = {}
    for tr, a in zip(tris, areas):
        for n in tr[3:]:
            loads[int(n)] = loads.get(int(n), 0.0) + a / 3.0
    return {n: q * f for n, f in loads.items()}, A


def write_inp(path, ntags, xyz, eids, conn, fixed_dofs, cloads, elprint_elems=None,
              solver="SPOOLES", extra_bc=None):
    """fixed_dofs: dict nodeset_name -> (node list, dof list)."""
    with open(path, "w") as f:
        f.write("*HEADING\nopen-source pilot\n*NODE, NSET=NALL\n")
        for t, p in zip(ntags, xyz):
            f.write("%d,%.10g,%.10g,%.10g\n" % (t, p[0], p[1], p[2]))
        f.write("*ELEMENT, TYPE=C3D10, ELSET=EALL\n")
        for e, c in zip(eids, conn):
            f.write("%d," % e + ",".join(str(int(x)) for x in c) + "\n")
        for name, (nodes, dofs) in fixed_dofs.items():
            f.write("*NSET, NSET=%s\n" % name)
            nodes = list(nodes)
            for i in range(0, len(nodes), 16):
                f.write(",".join(str(int(n)) for n in nodes[i:i + 16]) + "\n")
        if elprint_elems is not None and len(elprint_elems):
            f.write("*ELSET, ELSET=EPR\n")
            el = list(elprint_elems)
            for i in range(0, len(el), 16):
                f.write(",".join(str(int(n)) for n in el[i:i + 16]) + "\n")
        f.write("*MATERIAL, NAME=STEEL\n*ELASTIC\n%.6g,%.6g\n" % (E_MPA, NU))
        f.write("*SOLID SECTION, ELSET=EALL, MATERIAL=STEEL\n")
        f.write("*BOUNDARY\n")
        for name, (nodes, dofs) in fixed_dofs.items():
            for d in dofs:
                f.write("%s,%d,%d\n" % (name, d, d))
        f.write("*STEP\n*STATIC, SOLVER=%s\n" % solver)
        f.write("*CLOAD\n")
        for n, v in cloads.items():
            for d in range(3):
                if abs(v[d]) > 0:
                    f.write("%d,%d,%.12g\n" % (n, d + 1, v[d]))
        f.write("*NODE FILE\nU\n*EL FILE\nS\n")
        if elprint_elems is not None and len(elprint_elems):
            f.write("*EL PRINT, ELSET=EPR\nS\n")
        f.write("*END STEP\n")


def run_ccx(workdir, job, nthreads=2, timeout=3600, ooc_mb=None):
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(nthreads)
    env["CCX_NPROC_EQUATION_SOLVER"] = str(nthreads)
    env["CCX_NPROC_RESULTS"] = str(nthreads)
    env["MKL_NUM_THREADS"] = str(nthreads)
    env["MKL_THREADING_LAYER"] = "GNU"
    env["MKL_INTERFACE_LAYER"] = "LP64"
    if ooc_mb:   # PARDISO in-core if it fits in ooc_mb MB, otherwise out-of-core on local disk (patched ccx)
        env["CCX_PARDISO_OOC"] = "1"
        env["MKL_PARDISO_OOC_MAX_CORE_SIZE"] = str(int(ooc_mb))
        env["MKL_PARDISO_OOC_PATH"] = os.path.join(os.path.abspath(workdir), "ooc")
    exe = os.environ.get("CCX_BIN", "ccx_pardiso")
    t0 = time.time()
    p = subprocess.run(["/usr/bin/time", "-v", exe, "-i", job], cwd=workdir, env=env,
                       capture_output=True, text=True, timeout=timeout)
    dt = time.time() - t0
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", p.stderr)
    rss_mb = int(m.group(1)) / 1024.0 if m else float("nan")
    ok = (p.returncode == 0) and ("Job finished" in p.stdout)
    if not ok:
        with open(os.path.join(workdir, job + "_ccx_stdout.txt"), "w") as g:
            g.write(p.stdout[-20000:] + "\n----\n" + p.stderr[-5000:])
    return ok, dt, rss_mb


def _parse_frd_block(lines, i, ncomp):
    """Parse a nodal result block starting after the ' -4' header lines; returns dict node->array."""
    out = {}
    while i < len(lines):
        ln = lines[i]
        if ln.startswith(" -3"):
            break
        if ln.startswith(" -1"):
            nid = int(ln[3:13])
            vals = [float(ln[13 + 12 * k: 25 + 12 * k]) for k in range(ncomp)]
            out[nid] = vals
        i += 1
    return out, i


def read_frd(path):
    """Return (disp dict node->[ux,uy,uz], stress dict node->[sxx,syy,szz,sxy,syz,szx]) (nodal, averaged)."""
    with open(path) as f:
        lines = f.read().splitlines()
    disp, stress = {}, {}
    i = 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith(" -4"):
            name = ln[5:13].strip()
            # skip component definition lines (-5)
            j = i + 1
            while j < len(lines) and lines[j].startswith(" -5"):
                j += 1
            if name == "DISP":
                disp, i = _parse_frd_block(lines, j, 3)
            elif name == "STRESS":
                stress, i = _parse_frd_block(lines, j, 6)
            else:
                i = j
        i += 1
    return disp, stress


def read_dat_ip_stress(path):
    """Integration-point stresses from *EL PRINT: dict elem -> array (nip,6) [sxx,syy,szz,sxy,sxz,syz]."""
    out = {}
    with open(path) as f:
        on = False
        for ln in f:
            if "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)" in ln:
                on = True
                continue
            if on:
                s = ln.split()
                if len(s) == 8:
                    try:
                        e = int(s[0]); k = int(s[1]); v = [float(x) for x in s[2:]]
                    except ValueError:
                        continue
                    out.setdefault(e, {})[k] = v
                elif len(s) > 0 and not s[0].lstrip("-").replace(".", "").isdigit():
                    on = False
    return {e: np.array([d[k] for k in sorted(d)]) for e, d in out.items()}


def von_mises(s):
    """s: (...,6) with normal comps first three, shear comps last three (any shear order)."""
    s = np.asarray(s, float)
    sx, sy, sz, a, b, c = [s[..., k] for k in range(6)]
    return np.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3.0 * (a * a + b * b + c * c))


def extrapolate_ip_to_nodes(ip):
    """ip: (4,6) stresses at the 4 IPs of a C3D10. Linear extrapolation to the 4 corners, mid-nodes = edge mean.
    Returns (10,6) in C3D10 node order."""
    S = ip.sum(axis=0)
    corners = (ip - _B * S[None, :]) / (_A - _B)
    edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
    mids = np.array([(corners[a] + corners[b]) / 2.0 for a, b in edges])
    return np.vstack([corners, mids])
