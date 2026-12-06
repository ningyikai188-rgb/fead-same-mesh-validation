#!/usr/bin/env bash
# run_all_shaft.sh - the whole shaft FE run on the laptop (design v2.5, 2.3 / step 7d), in order, stopping on any
# failed check. Usage (inside ~/shaft):  bash run_all_shaft.sh [WORKERS] [MEM_GB]      default 10 workers, 17 GB
# Writes everything to ~/shaft/results* and copies results to Windows after every stage:
#   /mnt/c/Users/ning/bracket_runs/opensource/shaft/full/
set -uo pipefail
W="${1:-10}"; M="${2:-17}"
WIN=/mnt/c/Users/ning/bracket_runs/opensource/shaft/full
cd "$(dirname "$0")"
LOG=run_all_shaft.log
say() { echo "$(date '+%F %T') $*" | tee -a "$LOG"; }
stop() { say "STOP: $*"; mkdir -p "$WIN"; cp -f "$LOG" "$WIN/" 2>/dev/null; exit 1; }
sync_win() { mkdir -p "$WIN"; cp -ru results* "$WIN/" 2>/dev/null; cp -f "$LOG" "$WIN/" 2>/dev/null; cp -f MANIFEST.sha256 "$WIN/" 2>/dev/null; }

say "== 0. manifest and environment"
sha256sum -c MANIFEST.sha256 --quiet || stop "MANIFEST check failed (package files changed)"
command -v ccx_pardiso >/dev/null || stop "ccx_pardiso not found (source ~/bracket_venv and the bracket environment first)"
python3 -c "import gmsh, numpy, scipy, pandas" || stop "Python environment missing (source ~/bracket_venv/bin/activate)"
python3 run_shaft.py --list | tee -a "$LOG"

say "== 1. platform check: 6 pilot points x 3 meshes vs the cloud reference"
python3 run_shaft.py --stage P --root results_platform --workers 6 --mem-gb 16 >> "$LOG" 2>&1
python3 check_platform_shaft.py --root results_platform --ref reference/cloud_stage_P.jsonl 2>&1 | tee -a "$LOG"
[ "${PIPESTATUS[0]}" -eq 0 ] || stop "platform check FAILED - do not start the full run; report to the shaft conversation"

say "== 2. same-machine repeatability + kill/resume"
python3 check_repro_shaft.py 2>&1 | tail -8 | tee -a "$LOG"
[ "${PIPESTATUS[0]}" -eq 0 ] || stop "repeatability check FAILED - report to the shaft conversation"
sync_win

for ST in S1 S2 S3 S4; do
  say "== stage $ST"
  python3 run_shaft.py --stage "$ST" --root results --workers "$W" --mem-gb "$M" >> "$LOG" 2>&1
  python3 run_shaft.py --stage "$ST" --root results --workers "$W" --mem-gb "$M" --retry-failed >> "$LOG" 2>&1
  python3 status_shaft.py results | tee -a "$LOG"
  sync_win
done
NOTDONE=$(python3 - <<'PY'
import glob, json
print(sum(json.load(open(f)).get("status") != "Done" for f in glob.glob("results/S*/*.json")))
PY
)
say "== finished; jobs not Done after one retry: $NOTDONE"
sync_win
