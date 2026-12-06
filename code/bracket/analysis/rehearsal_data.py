"""rehearsal_data.py - convert cloud pilot / pre-run test results into the full-run record format (REHEARSAL ONLY).
  test (a) REF2 runs (base / filA / globB, 3 remeshes)  -> set refstudy24 (only the chosen REF2 version)
  pilot remeshing noise (ORD1, REF2; hole-position method) -> set noise40 (one point, dp 1)
  pilot 6 points (growth 1.85; ORD full models, REF2 half)  -> set checks2 (DP2 = nominal, DP1 = worst corner)
Usage: python3 rehearsal_data.py OUT.jsonl RES_A.jsonl VERSION(V1|V2) PILOT_RESULTS_DIR"""
import sys, json, glob, os

out, res_a, ver, pdir = sys.argv[1:5]
W = open(out, "w"); n = 0


def emit(r, st, setname, dp, mesh, variant, rep):
    global n
    r = dict(r); r.update(key="%s|%s|%d|%s|%s|%d" % (st, setname, dp, mesh, variant, rep), set=setname, case=str(dp),
                          rep=rep, mesh_name=mesh)
    W.write(json.dumps(r) + "\n"); n += 1


dpmap = {"DP1": 1, "DP2": 2, "DP3": 3, "DP4": 4, "P5": 5, "P6": 6}
for ln in open(res_a):
    r = json.loads(ln)
    _, v, variant, case, rep = r["key"].split("|")
    if v == ver and r.get("status") == "Done":
        emit(r, "A1", "refstudy24", dpmap[case], "REF2", variant, int(rep))
for fn, mesh in [("noise_ord_w0.jsonl", "ORD1"), ("noise_ref_w0.jsonl", "REF2")]:
    for ln in open(os.path.join(pdir, fn)):
        r = json.loads(ln)
        if r.get("method") == "xh" and r.get("status") == "Done":
            emit(r, "A3", "noise40", 1, mesh, "noise", int(r["rep"]))
for fn in ["g085_w0.jsonl", "pilot2_w0.jsonl"]:
    for ln in open(os.path.join(pdir, fn)):
        r = json.loads(ln)
        if r.get("status") != "Done" or abs(r.get("scale", 1) - 1) > 1e-6 or abs(r.get("growth", 0) - 0.85) > 1e-6:
            continue
        mesh = r["scheme"]
        if mesh == "REF2" and not r.get("half"):
            continue
        if mesh.startswith("REF2c"):
            continue
        if r["case"] in ("DP1", "DP2"):
            emit(r, "A2", "checks2", 9002 if r["case"] == "DP1" else 9001, mesh, "base", 0)
print("wrote", n, "records")
