"""check_platform_shaft.py - compare stage P of the shaft (6 pilot points x ORD1, ORDhalf, REF) on this machine with
the cloud reference (same criteria as the bracket, design v2.2 6.1 / v2.4 supplement 2):
  1. same set of jobs; each with identical node AND element counts
  2. same set of jobs changed by Gmsh's high-order quality optimisation (ho_moved_nodes > 0)
  3. jobs not changed by it: every compared quantity, relative difference < 1e-6
  4. jobs changed by it: < 1e-4
Quantities: fillet von Mises (nodal-averaged, unaveraged, integration point) at the point's k and at k = 0, 0.25, 0.5,
0.75, 1, pure torsion, small-end rotation, bending max principal stress.
   python3 run_shaft.py --stage P --root results_platform --workers 6 --mem-gb 16
   python3 check_platform_shaft.py --root results_platform --ref reference/cloud_stage_P.jsonl
--same-machine: the reference is an earlier run on this machine (only the jobs present in --root are compared).
Exit code 0 = PASS, 1 = FAIL."""
import os, sys, json, glob, argparse
ap = argparse.ArgumentParser()
ap.add_argument("--root", default="results_platform"); ap.add_argument("--ref", required=True)
ap.add_argument("--stage", default="P"); ap.add_argument("--same-machine", action="store_true")
a = ap.parse_args()


def load_dir(d):
    out = {}
    for fn in glob.glob(os.path.join(d, a.stage, "*.json")):
        r = json.load(open(fn)); out[r["key"]] = r
    return out


def quantities(r):
    q = {x: r.get(x) for x in ("vm_fil_avg", "vm_fil_unavg", "vm_fil_ip", "rot_end", "bending_max_principal")}
    for k, v in (r.get("k_results") or {}).items():
        for x in ("vm_fil_avg", "vm_fil_unavg", "vm_fil_ip", "rot_end"):
            q["k%s_%s" % (k, x)] = v.get(x)
    for x, v in (r.get("torsion_only") or {}).items():
        if x != "loc_fil":
            q["T_" + x] = v
    return {k: v for k, v in q.items() if v is not None}


ref = load_dir(a.ref) if os.path.isdir(a.ref) else {json.loads(l)["key"]: json.loads(l) for l in open(a.ref)}
new = load_dir(a.root)
bad = []
if a.same_machine:
    if not new:
        bad.append(("no results in", a.root))
    if set(new) - set(ref):
        bad.append(("jobs missing in the reference", sorted(set(new) - set(ref))[:10]))
    ref = {k: v for k, v in ref.items() if k in new}
elif set(ref) != set(new):
    bad.append(("job sets differ", sorted(set(ref) ^ set(new))[:10]))
rep = lambda r: (r.get("ho_moved_nodes") or 0) > 0
rr, rn = sorted(k for k, r in ref.items() if rep(r)), sorted(k for k, r in new.items() if rep(r))
print("repaired by high-order optimisation - reference %d %s | this run %d %s" % (len(rr), rr, len(rn), rn))
if rr != rn:
    bad.append(("repaired-job sets differ", sorted(set(rr) ^ set(rn))))
worst = {"normal": 0.0, "repaired": 0.0}
for k in sorted(set(ref) & set(new)):
    r, c = new[k], ref[k]
    if r.get("status") != "Done" or c.get("status") != "Done":
        bad.append((k, "status %s / %s" % (r.get("status"), c.get("status")))); continue
    if r.get("nodes") != c.get("nodes") or r.get("elems") != c.get("elems"):
        bad.append((k, "node/element count %s/%s vs %s/%s" % (r.get("nodes"), r.get("elems"), c.get("nodes"), c.get("elems")))); continue
    g = "repaired" if rep(c) else "normal"; tol = 1e-4 if rep(c) else 1e-6
    qn, qc = quantities(r), quantities(c); wk = 0.0
    for q in qc:
        if q not in qn:
            bad.append((k, "missing " + q)); continue
        d = abs(qn[q] / qc[q] - 1) if qc[q] != 0 else abs(qn[q])
        wk = max(wk, d)
        if d > tol:
            bad.append((k, q, d))
    worst[g] = max(worst[g], wk)
    print("%-40s nodes %7s elems %7s  worst rel diff %.2e%s" % (k, r.get("nodes"), r.get("elems"), wk, "  [repaired]" if rep(c) else ""))
print("compared %d jobs; worst relative difference: not repaired %.2e (limit 1e-6), repaired %.2e (limit 1e-4)" % (
    len(set(ref) & set(new)), worst["normal"], worst["repaired"]))
print("PASS" if not bad else "FAIL")
for b in bad:
    print("  ", b)
sys.exit(0 if not bad else 1)
