#!/usr/bin/env bash
# run_analysis.sh - shaft analysis on the laptop (design v2.5 7.4 + 7e), AFTER run_all_shaft.sh has finished.
# Usage (inside ~/shaft/analysis):  bash run_analysis.sh [JOBS]        default 12 parallel jobs
# 1) transfer test first (report_transfer.md, ~20-40 min), 2) then the full 7e analysis (report.md).
set -uo pipefail
J="${1:-12}"
cd "$(dirname "$0")"
WIN=/mnt/c/Users/ning/bracket_runs/opensource/shaft/full/analysis_out
OUT="$HOME/shaft/analysis_out"
LOG=run_analysis.log
say() { echo "$(date '+%F %T') $*" | tee -a "$LOG"; }
stop() { say "STOP: $*"; mkdir -p "$WIN"; cp -f "$LOG" "$WIN/" 2>/dev/null; exit 1; }
sync_win() { mkdir -p "$WIN"; cp -ru "$OUT"/. "$WIN/" 2>/dev/null; cp -f "$LOG" "$WIN/"; }
say "== 0. checks"
sha256sum -c MANIFEST.sha256 --quiet || stop "MANIFEST check failed"
grep -v '^#' FROZEN_SHAFT_SHA256.txt | sha256sum -c --quiet || stop "frozen shaft analysis files changed"
[ -f "$HOME/bracket/FROZEN_SHA256.txt" ] || stop "~/bracket/FROZEN_SHA256.txt not found"
[ -f "$HOME/bracket/final_report/tables/H2_confirmatory.csv" ] || stop "~/bracket/final_report/tables/H2_confirmatory.csv not found"
[ -d "$HOME/bracket/results/B1" ] || stop "~/bracket/results/B1 not found"
grep -q "== finished" "$HOME/shaft/run_all_shaft.log" || stop "the FE run (run_all_shaft.sh) has not finished"
cp FROZEN_SHAFT_SHA256.txt FROZEN_SHAFT_SHA256.verified_$(date +%m%d_%H%M).txt
say "== 1. transfer test (7.4)"
python3 analyze_shaft.py --root "$HOME/shaft/results" --pkg "$HOME/shaft" --bracket "$HOME/bracket" --out "$OUT" --part transfer --jobs "$J" >> "$LOG" 2>&1
RC=$?; say "transfer exit code $RC"; sync_win
[ $RC -eq 3 ] && stop "frozen-file check failed"
say "== 2. full analysis (7e: H1, H2, Holm 8, H4)"
python3 analyze_shaft.py --root "$HOME/shaft/results" --pkg "$HOME/shaft" --bracket "$HOME/bracket" --out "$OUT" --part all --jobs "$J" >> "$LOG" 2>&1
RC=$?; say "all exit code $RC"; sync_win
say "== finished (exit 0 = ok, 2 = a step raised an error: see $OUT/errors.log)"
