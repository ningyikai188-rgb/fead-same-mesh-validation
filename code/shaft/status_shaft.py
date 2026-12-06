"""status_shaft.py - completion table: python3 status_shaft.py [results]"""
import os, sys, json, glob, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_shaft as R
root = sys.argv[1] if len(sys.argv) > 1 else "results"
cfg = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "shaft_config.json")))
for st in R.STAGES:
    n = len(R.jobs_for_stage(cfg, st)); c = collections.Counter()
    for fn in glob.glob(os.path.join(root, st, "*.json")):
        c[json.load(open(fn)).get("status")] += 1
    print("%-3s %5d jobs  %s" % (st, n, dict(c)))
