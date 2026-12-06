"""run_full.py - full-run driver for design v2.1 (bracket). Runs each mesh in a fresh process (bracket2.py).

  python3 run_full.py --stage B1 [--root results] [--workers 3] [--mem-gb 22] [--dry-run] [--limit N] [--retry-failed]
  python3 run_full.py --list            # stages and job counts

Rules (design v2.1, section 5 / deep-check A4):
  * every result carries the CONFIG HASH = sha256(config.json, bracket2.py, fecore.py, meshrules.py, versions);
    if a result file for a job exists with a different hash, the run STOPS (refuses to write) - start a new --root
  * results are written as tmp + rename (one JSON + one NPZ per job); a crashed process leaves a CRASH record
  * design points are read from points/*.csv only
"""
import os, sys, json, glob, hashlib, argparse, subprocess, threading, time, platform, math, re, shutil, queue
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import meshrules as M

CODE_FILES = ["bracket2.py", "fecore.py", "meshrules.py"]
SCRATCH = "/tmp/bracket_scratch"


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def versions(cfg):
    import importlib.metadata as md
    v = dict(python=platform.python_version(), platform=platform.platform(), machine=platform.machine())
    for p in ["gmsh", "numpy", "scipy", "scikit-learn", "pandas", "mkl"]:
        try:
            v[p] = md.version(p)
        except Exception:
            v[p] = None
    exe = cfg.get("ccx_bin", "ccx_pardiso")
    path = subprocess.run(["bash", "-lc", "command -v " + exe], capture_output=True, text=True).stdout.strip()
    v["ccx_bin"] = path
    v["ccx_sha256"] = sha256_file(path) if path else None
    out = subprocess.run([exe, "-v"], capture_output=True, text=True).stdout if path else ""
    m = re.search(r"Version\s+([\d.]+)", out)
    v["ccx_version"] = m.group(1) if m else None
    return v


def config_hash(cfg, vers):
    h = hashlib.sha256()
    h.update(json.dumps(cfg, sort_keys=True).encode())
    for f in CODE_FILES:
        h.update(sha256_file(os.path.join(HERE, f)).encode())
    for k in ["gmsh", "numpy", "mkl", "ccx_sha256", "ccx_version"]:
        h.update(str(vers.get(k)).encode())
    return h.hexdigest()[:16]


def pts(name):
    return pd.read_csv(os.path.join(HERE, "points", name + ".csv"))


def mesh_for(cfg, name, t, r, **mult):
    rc = cfg["ref2"]
    base = "REF2" if name.startswith("REF2") else name
    s = M.spec(base, t, r, band=rc["band"] if base == "REF2" else None, ho=cfg["ho"], node_cap=cfg["node_cap"],
               seed=cfg["gmsh_seed"], n_arc_min=rc["n_arc_min"], **mult)
    if name == "REF2_full":
        s["half"] = False; s["name"] = "REF2_full"
    return s


def perturbations(dp, n, scale=0.001):
    """Deterministic xh perturbations (mm) for remeshing: rep 0 = 0, others U(-scale, scale) seeded by dp."""
    rng = np.random.default_rng(20341 + int(dp))
    return [0.0] + list(np.round(rng.uniform(-scale, scale, n - 1), 7))


def jobs_for_stage(cfg, stage):
    J = []
    main = list(cfg["main_meshes"])
    allm = list(dict.fromkeys(main + ["ORDquarter"]))   # ORD-quarter on the test set always (and in main when full)

    def add(st, setname, row, mesh, variant="base", rep=0, xh_pert=0.0, mult=None, load=None, extra=None):
        t, r = float(row["t_mm"]), float(row["r_mm"])
        m = mesh_for(cfg, mesh, t, r, **(mult or {}))
        key = "%s|%s|%s|%s|%s|%d" % (st, setname, int(row["dp"] if "dp" in row else row["cp"]), mesh, variant, rep)
        j = dict(key=key, stage=st, set=setname, rep=rep, mesh=m,
                 point=dict(case=str(int(row["dp"] if "dp" in row else row["cp"])), t=t, r=r, d=float(row["d_mm"]),
                            xh=float(row["xh_mm"])),
                 opts=dict(cfg["opts"], xh_perturb=xh_pert, nthreads=cfg["ccx_threads"]))
        if load is not None:
            j["load"] = load
        if extra:
            j.update(extra)
        J.append(j)

    if stage == "P":                      # platform check: 6 pilot points, main meshes (compare to cloud)
        for _, row in pts("pilot6").iterrows():
            for m in allm:
                add("P", "pilot6", row, m)
    elif stage == "R":                    # rehearsal: 20 test points, all meshes of B1 + C1
        for _, row in pts("rehearsal20").iterrows():
            for m in allm + cfg["test_only_meshes"]:
                add("R", "rehearsal20", row, m)
    elif stage == "A1":                   # REF2 error budget: two directions, small-r layer remeshed twice
        for _, row in pts("refstudy24").iterrows():
            r = float(row["r_mm"])
            nrep = 2 if int(row["r_bin"]) == 0 else 1
            fil = dict(fil_mult=0.5 if r < 2.55 else 1 / math.sqrt(2))
            glob = dict(glob_mult=1 / math.sqrt(2))
            if cfg["ref2"]["band"]:
                glob["band_mult"] = 1 / math.sqrt(2)
            for rep, dx in enumerate(perturbations(row["dp"], nrep)):
                add("A1", "refstudy24", row, "REF2", "base", rep, dx)
                add("A1", "refstudy24", row, "REF2", "filA", rep, dx, fil)
                add("A1", "refstudy24", row, "REF2", "globB", rep, dx, glob)
    elif stage == "A2":                   # nominal point and worst corner: fillet 1 -> 0.5 -> 0.25, global 3 -> 2
        for _, row in pts("checks2").iterrows():
            for m in ["ORD1", "ORDhalf", "ORDquarter", "ORD2", "ORDauto", "REF2"]:
                add("A2", "checks2", row, m)
    elif stage == "A3":                   # remeshing noise: 40 points x 5 remeshes, same perturbations for all meshes
        for _, row in pts("noise40").iterrows():
            noise_meshes = list(dict.fromkeys(main + (["ORDquarter"] if cfg["ord_quarter_full"] else [])))
            for rep, dx in enumerate(perturbations(row["dp"], 5)):
                for m in noise_meshes:
                    add("A3", "noise40", row, m, "noise", rep, dx)
    elif stage == "A4":                   # full-model REF2 on three small-fillet points
        for _, row in pts("pilot6").iterrows():
            if int(row["dp"]) in (1, 4, 6):
                add("A4", "pilot6", row, "REF2_full")
    elif stage == "B1":
        for _, row in pts("test").iterrows():
            for m in allm:
                add("B1", "test", row, m)
    elif stage == "B2":
        for _, row in pts("pool").iterrows():
            for m in main:
                add("B2", "pool", row, m)
    elif stage == "C1":
        for _, row in pts("test").iterrows():
            for m in cfg["test_only_meshes"]:
                add("C1", "test", row, m)
    elif stage == "C2":
        for s in ["sweep_t3", "sweep_t6"]:
            for _, row in pts(s).iterrows():
                for m in main:
                    add("C2", s, row, m)
    elif stage == "C4":                   # control B: fixed geometry, load angle inputs, ORD-1 remeshed at every point
        g = cfg["control_geometry"]
        for _, row in pts("control_B").iterrows():
            th, ph = math.radians(row["theta_deg"]), math.radians(row["phi_deg"])
            load = [200 * math.sin(th) * math.cos(ph), -200 * math.cos(th) * math.cos(ph), 200 * math.sin(ph)]
            rr = dict(cp=row["cp"], t_mm=g[0], r_mm=g[1], d_mm=g[2], xh_mm=g[3])
            dx = perturbations(10000 + int(row["cp"]), 2)[1]
            add("C4", "control_B", rr, "ORD1", "remesh", 0, dx, load=load,
                extra=dict(theta_deg=float(row["theta_deg"]), phi_deg=float(row["phi_deg"])))
    else:
        raise ValueError("unknown stage " + stage)
    return J


STAGES = ["P", "R", "A1", "A2", "A3", "A4", "B1", "B2", "C1", "C2", "C4"]


MEM_EST_GB = {"REF2": 4.5, "REF2_full": 10.0, "default": 1.5}   # scheduler estimates (not part of the config hash)


def mem_est(cfg, job):
    e = MEM_EST_GB
    n = job["mesh"]["name"]
    if n == "REF2_full":
        return e["REF2_full"]
    if n == "REF2":
        return e["REF2"] * (1.6 if job["key"].split("|")[4] in ("filA", "globB") else 1.0)
    return e["default"]


def safe(key):
    return key.replace("|", "__")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage"); ap.add_argument("--root", default=os.path.join(HERE, "results"))
    ap.add_argument("--config", default=os.path.join(HERE, "config.json"))
    ap.add_argument("--workers", type=int, default=3, help="parallel solves (not part of the config hash)")
    ap.add_argument("--mem-gb", type=float, default=16.0, help="memory budget for concurrent solves (GB)")
    ap.add_argument("--dry-run", action="store_true"); ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--retry-failed", action="store_true"); ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    cfg = json.load(open(a.config))
    if a.list:
        for s in STAGES:
            print(s, len(jobs_for_stage(cfg, s)))
        return
    vers = versions(cfg)
    H = config_hash(cfg, vers)
    outdir = os.path.join(a.root, a.stage)
    os.makedirs(outdir, exist_ok=True)
    meta = dict(config_hash=H, versions=vers, config=cfg, started=time.strftime("%Y-%m-%d %H:%M:%S"))
    mp = os.path.join(a.root, "run_meta_%s.json" % H)
    if not os.path.exists(mp):
        json.dump(meta, open(mp, "w"), indent=1)
    jobs = jobs_for_stage(cfg, a.stage)
    todo, done, bad = [], 0, []
    for j in jobs:
        rp = os.path.join(outdir, safe(j["key"]) + ".json")
        if os.path.exists(rp):
            r = json.load(open(rp))
            if r.get("config_hash") != H:
                bad.append((j["key"], r.get("config_hash")))
                continue
            if a.retry_failed and r.get("status") in ("CRASH", "ERROR", "CCX_FAIL"):
                os.remove(rp); todo.append(j); continue
            done += 1
            continue
        todo.append(j)
    if bad:
        print("REFUSING TO RUN: %d existing results have a different config hash (current %s), e.g. %s"
              % (len(bad), H, bad[0]))
        print("Use a new --root for a new configuration; never mix results of different configurations.")
        sys.exit(2)
    if a.limit:
        todo = todo[:a.limit]
    print("stage %s: %d jobs, %d done, %d to run, config hash %s" % (a.stage, len(jobs), done, len(todo), H), flush=True)
    if a.dry_run or not todo:
        return
    workers, budget = a.workers, a.mem_gb
    # v25 (design v2.4 supplement): every solve is pinned to ONE CPU core with taskset. On the 24-core laptop, meshes
    # repaired by Gmsh's high-order optimiser were not bit-reproducible (1e-5 .. 1e-4) unless the solve process was
    # confined to a single core; limiting OpenBLAS/MKL/TBB threads was not enough (diagnosis 2026-11-21). Each worker
    # takes its own core from a pool, so two solves never share a core. Not part of the config hash.
    if not shutil.which("taskset"):
        sys.exit("REFUSING TO RUN: taskset (util-linux) not found; it is needed to pin each solve to one core")
    cores = sorted(os.sched_getaffinity(0))
    if workers > len(cores):
        print("note: --workers %d > %d available cores; using %d workers (one core each)" % (workers, len(cores), len(cores)), flush=True)
        workers = len(cores)
    free_cores = queue.Queue()
    for c in cores[:workers]:
        free_cores.put(c)
    # v25: the result of a repaired mesh also depended on whether the solve process found the bytecode caches
    # (__pycache__/*.pyc) of the modules it imports or had to compile them first (different heap layout -> different
    # element order in Gmsh's optimiser; found on the cloud 2026-11-21: fresh copy vs second run differed by 1.5e-5).
    # Warm-up: import exactly the modules bracket2.py imports once, in the same minimal environment, so every solve
    # starts from the same state (caches present).
    wenv = {k: os.environ[k] for k in ("PATH", "HOME", "LD_LIBRARY_PATH", "LANG") if k in os.environ}
    wenv["PYTHONHASHSEED"] = "0"
    w = subprocess.run([sys.executable, "-c", "import sys; sys.path.insert(0, %r); import numpy, gmsh, fecore, meshrules" % HERE],
                       env=wenv, capture_output=True, text=True)
    if w.returncode != 0:
        sys.exit("REFUSING TO RUN: warm-up import failed: " + w.stderr[-2000:])
    lock = threading.Condition(); used = [0.0]
    logf = open(os.path.join(a.root, "progress_%s.log" % a.stage), "a")

    def one(j):
        need = min(mem_est(cfg, j), budget)
        with lock:
            while used[0] + need > budget:
                lock.wait()
            used[0] += need
        core = free_cores.get()
        try:
            j = dict(j, config_hash=H)
            rp = os.path.join(outdir, safe(j["key"]) + ".json")
            # Each solve runs in a fixed-length scratch path with a fixed, minimal environment and without address
            # randomisation (setarch -R). Gmsh's high-order optimiser orders elements by memory address, so this is
            # what makes repaired meshes bit-identical from run to run on one machine (tested 2026-11-21).
            wdir = os.path.join(SCRATCH, hashlib.md5(j["key"].encode()).hexdigest()[:16])
            shutil.rmtree(wdir, ignore_errors=True); os.makedirs(wdir)
            with open(os.path.join(wdir, "job.json"), "w") as f:
                json.dump(j, f)
            env = {k: os.environ[k] for k in ("PATH", "HOME", "LD_LIBRARY_PATH", "LANG") if k in os.environ}
            env.update(OMP_NUM_THREADS=str(cfg["ccx_threads"]), MKL_CBWR=cfg.get("mkl_cbwr", "COMPATIBLE"),
                       MKL_THREADING_LAYER="GNU", MKL_INTERFACE_LAYER="LP64",
                       PYTHONHASHSEED="0")   # v25: fixed hash seed (less run-to-run jitter in repaired meshes)
            pre = ["taskset", "-c", str(core)] + (["setarch", platform.machine(), "-R"] if shutil.which("setarch") else [])
            t0 = time.time()
            p = subprocess.run(pre + [sys.executable, os.path.join(HERE, "bracket2.py"), "job.json", "out.json"],
                               cwd=wdir, env=env, capture_output=True, text=True, timeout=cfg.get("job_timeout_s", 10800))
            if os.path.exists(os.path.join(wdir, "out.npz")):
                shutil.copyfile(os.path.join(wdir, "out.npz"), rp[:-5] + ".npz.tmp"); os.replace(rp[:-5] + ".npz.tmp", rp[:-5] + ".npz")
            if os.path.exists(os.path.join(wdir, "out.json")):
                shutil.copyfile(os.path.join(wdir, "out.json"), rp + ".tmp"); os.replace(rp + ".tmp", rp)
            else:
                rec = dict(key=j["key"], config_hash=H, status="CRASH", returncode=p.returncode,
                           stderr=p.stderr[-3000:], wall_s=round(time.time() - t0, 1))
                with open(rp + ".tmp", "w") as f:
                    json.dump(rec, f)
                os.replace(rp + ".tmp", rp)
            shutil.rmtree(wdir, ignore_errors=True)
            rec = json.load(open(rp))
            msg = "%s %s %s nodes=%s total_s=%s vm=%s core=%d" % (time.strftime("%H:%M:%S"), j["key"], rec.get("status"),
                                                                  rec.get("nodes"), rec.get("total_s"), rec.get("vm_fil_avg"), core)
            print(msg, flush=True); logf.write(msg + "\n"); logf.flush()
        finally:
            free_cores.put(core)
            with lock:
                used[0] -= need
                lock.notify_all()

    with ThreadPoolExecutor(max_workers=workers) as ex:
        list(ex.map(one, todo))
    print("stage %s finished" % a.stage, flush=True)


if __name__ == "__main__":
    main()
