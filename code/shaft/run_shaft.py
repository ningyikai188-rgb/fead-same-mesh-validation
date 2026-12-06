"""run_shaft.py - full-run driver for the shaft (design v2.5, 2.3). Each mesh solve runs in a fresh process (shaft.py),
pinned to one core (taskset), fixed minimal environment, PYTHONHASHSEED=0, no address randomisation (setarch -R), after a
warm-up import - all exactly as the bracket's frozen run_full.py (v25/v26).

  python3 run_shaft.py --list
  python3 run_shaft.py --stage S1 [--root results] [--workers 8] [--mem-gb 18] [--limit N] [--first N] [--retry-failed] [--dry-run]

Stages
  P   platform check: 6 pilot points x {ORD1, ORDhalf, REF}               (compare with reference/cloud_stage_P.jsonl)
  S1  test set 200 x {ORD1, ORDhalf, REF}
  S2  candidate pool 400 x {ORD1, ORDhalf, REF}
  S3  reference-mesh error budget: 12 points x {base, filA (fillet only refined), globB (shoulder-zone size / sqrt2)};
      small-fillet layer (r_bin 0) remeshed twice (rep 0, 1)
  S4  half/full reference model: 3 smallest-r pool points x {REF (half), REF_full} x 3 remeshes
Remeshing = Lb + delta (fixed end moves by |delta| <= 0.001 mm), rep 0 = no perturbation.
CONFIG HASH = sha256(shaft_config.json, shaft.py, fecore.py, gmsh/numpy/mkl versions, ccx binary sha256 + version);
results with another hash under the same root -> refuse to run. Results: <root>/<stage>/<key>.json (+ .npz), tmp+rename.
"""
import os, sys, json, hashlib, argparse, subprocess, threading, time, platform, math, re, shutil, queue
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
CODE_FILES = ["shaft.py", "fecore.py"]
SCRATCH = "/tmp/shaft_scratch"
MESHES = ["ORD1", "ORDhalf", "REF"]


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
    path = shutil.which(exe) or ""
    v["ccx_bin"] = path
    v["ccx_sha256"] = sha256_file(path) if path else None
    out = subprocess.run([exe, "-v"], capture_output=True, text=True).stdout if path else ""
    m = re.search(r"Version\s+([\d.]+)", out)
    v["ccx_version"] = m.group(1) if m else None
    for f in CODE_FILES:
        v[f] = sha256_file(os.path.join(HERE, f))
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


def perturbations(dp, n, scale=0.001):
    """Deterministic remeshing perturbations (mm): rep 0 = 0, others U(-scale, scale) seeded by dp (as the bracket)."""
    rng = np.random.default_rng(20341 + int(dp))
    return [0.0] + list(np.round(rng.uniform(-scale, scale, n - 1), 7))


def mesh_spec(cfg, name, r, variant="base"):
    m = dict(name=name, growth=cfg["growth"], seed=cfg["gmsh_seed"], ho=cfg["ho"], alg2d=6, alg3d=1,
             node_cap=cfg["node_cap"])
    if name in ("ORD1", "ORDhalf"):
        c = cfg["meshes"][name]
        m.update(hg=c["hg"], hf=c["hf"], half=False)
        return m
    c = cfg["meshes"]["REF"]
    hf = min(math.pi * r / 32.0, 0.25)
    near = dict(c["near"])
    b = cfg["budget"]
    if variant == "filA":
        hf *= b["fil_mult_small"] if r < b["fil_small_r"] else b["fil_mult_large"]
    elif variant == "globB":
        near["size"] = near["size"] * b["near_mult"]
    m.update(hg=c["hg"], hf=hf, near=near, half=(name == "REF"))
    return m


def jobs_for_stage(cfg, stage):
    J = []
    opts0 = dict(nthreads=cfg["ccx_threads"], slab_x=cfg["opts"]["slab_x"], slab_tol=cfg["opts"]["slab_tol"])

    def add(st, setname, row, mesh, variant="base", rep=0, dlb=0.0):
        r = float(row["r"])
        key = "%s|%s|%d|%s|%s|%d" % (st, setname, int(row["dp"]), mesh, variant, rep)
        J.append(dict(key=key, stage=st, set=setname, variant=variant, rep=rep, mesh=mesh_spec(cfg, mesh, r, variant),
                      point=dict(dp=int(row["dp"]), sp=(int(row["sp"]) if "sp" in row else None), r=r,
                                 D=float(row["D"]), k=float(row["k"])),
                      opts=dict(opts0, lb_perturb=dlb)))

    if stage == "P":
        for _, row in pts("pilot6").iterrows():
            for m in MESHES:
                add("P", "pilot6", row, m)
    elif stage in ("S1", "S2"):
        setname = "test" if stage == "S1" else "pool"
        for _, row in pts(setname).iterrows():
            for m in MESHES:
                add(stage, setname, row, m)
    elif stage == "S3":
        for _, row in pts("budget12").iterrows():
            nrep = 2 if int(row["r_bin"]) == 0 else 1
            for rep, dx in enumerate(perturbations(row["dp"], nrep)):
                for v in ("base", "filA", "globB"):
                    add("S3", "budget12", row, "REF", v, rep, dx)
    elif stage == "S4":
        for _, row in pts("halffull3").iterrows():
            for rep, dx in enumerate(perturbations(row["dp"], 3)):
                for m in ("REF", "REF_full"):
                    add("S4", "halffull3", row, m, "base", rep, dx)
    else:
        raise ValueError("unknown stage " + stage)
    return J


STAGES = ["P", "S1", "S2", "S3", "S4"]
MEM_EST_GB = {"REF": 3.0, "REF_ref": 5.5, "REF_full": 7.5, "default": 1.2}   # scheduler only (not in the hash)


def mem_est(j):
    n = j["mesh"]["name"]
    if n == "REF_full":
        return MEM_EST_GB["REF_full"]
    if n == "REF":
        return MEM_EST_GB["REF_ref"] if j["variant"] in ("filA", "globB") else MEM_EST_GB["REF"]
    return MEM_EST_GB["default"]


def safe(key):
    return key.replace("|", "__")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage"); ap.add_argument("--root", default=os.path.join(HERE, "results"))
    ap.add_argument("--config", default=os.path.join(HERE, "shaft_config.json"))
    ap.add_argument("--workers", type=int, default=3); ap.add_argument("--mem-gb", type=float, default=16.0)
    ap.add_argument("--dry-run", action="store_true"); ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--retry-failed", action="store_true"); ap.add_argument("--list", action="store_true")
    ap.add_argument("--first", type=int, default=None, help="only the first N jobs of the stage (repeatability check)")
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
    mp = os.path.join(a.root, "run_meta_%s.json" % H)
    if not os.path.exists(mp):
        json.dump(dict(config_hash=H, versions=vers, config=cfg, started=time.strftime("%Y-%m-%d %H:%M:%S")),
                  open(mp, "w"), indent=1)
    jobs = jobs_for_stage(cfg, a.stage)
    if a.first:
        jobs = jobs[:a.first]
    todo, done, bad = [], 0, []
    for j in jobs:
        rp = os.path.join(outdir, safe(j["key"]) + ".json")
        if os.path.exists(rp):
            r = json.load(open(rp))
            if r.get("config_hash") != H:
                bad.append((j["key"], r.get("config_hash"))); continue
            if a.retry_failed and r.get("status") != "Done":
                os.remove(rp); todo.append(j); continue
            done += 1; continue
        todo.append(j)
    if bad:
        print("REFUSING TO RUN: %d existing results have a different config hash (current %s), e.g. %s" % (len(bad), H, bad[0]))
        sys.exit(2)
    if a.limit:
        todo = todo[:a.limit]
    # big jobs first (better packing of the memory budget)
    order = {"REF_full": 0, "REF": 1, "ORDhalf": 2, "ORD1": 3}
    todo.sort(key=lambda j: (order.get(j["mesh"]["name"], 9), -mem_est(j)))
    print("stage %s: %d jobs, %d done, %d to run, config hash %s" % (a.stage, len(jobs), done, len(todo), H), flush=True)
    if a.dry_run or not todo:
        return
    if not shutil.which("taskset"):
        sys.exit("REFUSING TO RUN: taskset (util-linux) not found")
    cores = sorted(os.sched_getaffinity(0))
    workers = min(a.workers, len(cores))
    free_cores = queue.Queue()
    for c in cores[:workers]:
        free_cores.put(c)
    wenv = {k: os.environ[k] for k in ("PATH", "HOME", "LD_LIBRARY_PATH", "LANG") if k in os.environ}
    wenv["PYTHONHASHSEED"] = "0"
    w = subprocess.run([sys.executable, "-c", "import sys; sys.path.insert(0, %r); import numpy, gmsh, fecore" % HERE],
                       env=wenv, capture_output=True, text=True)
    if w.returncode != 0:
        sys.exit("REFUSING TO RUN: warm-up import failed: " + w.stderr[-2000:])
    lock = threading.Condition(); used = [0.0]
    logf = open(os.path.join(a.root, "progress_%s.log" % a.stage), "a")
    budget = a.mem_gb

    def one(j):
        need = min(mem_est(j), budget)
        with lock:
            while used[0] + need > budget:
                lock.wait()
            used[0] += need
        core = free_cores.get()
        try:
            j = dict(j, config_hash=H)
            rp = os.path.join(outdir, safe(j["key"]) + ".json")
            wdir = os.path.join(SCRATCH, hashlib.md5(j["key"].encode()).hexdigest()[:16])
            shutil.rmtree(wdir, ignore_errors=True); os.makedirs(wdir)
            j["opts"] = dict(j["opts"], workdir=wdir)
            with open(os.path.join(wdir, "job.json"), "w") as f:
                json.dump(j, f)
            env = {k: os.environ[k] for k in ("PATH", "HOME", "LD_LIBRARY_PATH", "LANG") if k in os.environ}
            env.update(OMP_NUM_THREADS=str(cfg["ccx_threads"]), MKL_CBWR=cfg.get("mkl_cbwr", "COMPATIBLE"),
                       MKL_THREADING_LAYER="GNU", MKL_INTERFACE_LAYER="LP64", PYTHONHASHSEED="0",
                       CCX_BIN=cfg["ccx_bin"])
            pre = ["taskset", "-c", str(core)] + (["setarch", platform.machine(), "-R"] if shutil.which("setarch") else [])
            t0 = time.time()
            p = subprocess.run(pre + [sys.executable, os.path.join(HERE, "shaft.py"), "job.json", "out.json"],
                               cwd=wdir, env=env, capture_output=True, text=True, timeout=cfg.get("job_timeout_s", 10800))
            if os.path.exists(os.path.join(wdir, "out.npz")):
                shutil.copyfile(os.path.join(wdir, "out.npz"), rp[:-5] + ".npz.tmp"); os.replace(rp[:-5] + ".npz.tmp", rp[:-5] + ".npz")
            if os.path.exists(os.path.join(wdir, "out.json")):
                rec = json.load(open(os.path.join(wdir, "out.json")))
                rec.setdefault("wall_s", round(time.time() - t0, 1))
                with open(rp + ".tmp", "w") as f:
                    json.dump(rec, f)
                os.replace(rp + ".tmp", rp)
            else:
                rec = dict(key=j["key"], config_hash=H, status="CRASH", returncode=p.returncode,
                           stderr=p.stderr[-3000:], wall_s=round(time.time() - t0, 1))
                with open(rp + ".tmp", "w") as f:
                    json.dump(rec, f)
                os.replace(rp + ".tmp", rp)
            shutil.rmtree(wdir, ignore_errors=True)
            msg = "%s %s %s nodes=%s total_s=%s rss_mb=%s vm=%s core=%d" % (
                time.strftime("%H:%M:%S"), j["key"], rec.get("status"), rec.get("nodes"), rec.get("total_s"),
                rec.get("rss_mb"), rec.get("vm_fil_avg"), core)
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
