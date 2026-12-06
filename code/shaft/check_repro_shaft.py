"""check_repro_shaft.py - same-machine repeatability: the first N (default 6) jobs of stage P run twice in fresh roots,
then a kill-and-resume run; all must agree (criteria as check_platform_shaft.py --same-machine).
   python3 check_repro_shaft.py        (exit code 0 = PASS)"""
import os, sys, glob, json, subprocess, time, shutil, signal
N = int(os.environ.get("REPRO_N", "6")); HERE = os.path.dirname(os.path.abspath(__file__)); PY = sys.executable
roots = [os.path.join(HERE, x) for x in ("repro_run1", "repro_run2", "repro_killresume")]
for r in roots:
    shutil.rmtree(r, ignore_errors=True)
run = lambda root, n: subprocess.run([PY, os.path.join(HERE, "run_shaft.py"), "--stage", "P", "--root", root, "--first", str(n),
                                      "--workers", "3", "--mem-gb", "12"], capture_output=True, text=True)
cnt = lambda root: len(glob.glob(os.path.join(root, "P", "*.json")))
run(roots[0], N); run(roots[1], N)
c1 = subprocess.run([PY, os.path.join(HERE, "check_platform_shaft.py"), "--root", roots[1], "--ref", roots[0], "--same-machine"])
p = subprocess.Popen([PY, os.path.join(HERE, "run_shaft.py"), "--stage", "P", "--root", roots[2], "--first", str(N),
                      "--workers", "3", "--mem-gb", "12"])
while cnt(roots[2]) < 2:
    time.sleep(2)
p.send_signal(signal.SIGKILL); subprocess.run(["pkill", "-f", "shaft.py job.json"]); time.sleep(2)
n0 = cnt(roots[2]); run(roots[2], N)
dups = len(glob.glob(os.path.join(roots[2], "P", "*.tmp")))
print("kill-resume: %d results before kill, %d after resume, leftover tmp %d" % (n0, cnt(roots[2]), dups))
c2 = subprocess.run([PY, os.path.join(HERE, "check_platform_shaft.py"), "--root", roots[2], "--ref", roots[0], "--same-machine"])
ok = c1.returncode == 0 and c2.returncode == 0 and cnt(roots[2]) == N and dups == 0
print("OVERALL", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
