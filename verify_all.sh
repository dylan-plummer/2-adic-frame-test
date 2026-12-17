#!/usr/bin/env bash
# Checks for note/note.tex. Python 3.10+ with SymPy (NumPy is not needed). Every step exits nonzero on failure.
# Usage: ./verify_all.sh            recorded outputs of every program that works from the stored scan (about 5 minutes)
#        ./verify_all.sh --tables   also Section 5: downloads the archived Williford tables (network) and rechecks them
#        ./verify_all.sh --scan     also reruns the full scan of covers n <= 1300 into a temporary directory (about 25 minutes)
set -euo pipefail
PY=${PY:-python3}
ROOT=$(cd "$(dirname "$0")" && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
export PYTHONDONTWRITEBYTECODE=1
TABLES=0; SCAN=0
for a in "$@"; do
  case "$a" in --tables) TABLES=1 ;; --scan) SCAN=1 ;; *) echo "unknown option $a" >&2; exit 2 ;; esac
done
run_cmp() { local expected=$1; shift; "$@" > "$TMP/out.txt"; cmp "$TMP/out.txt" "$expected"; }
cd "$ROOT/verify"
echo "== Section 3: Table 1, further failing sums and side results"
run_cmp reproduce.txt $PY reproduce.py
echo "reproduce.py reproduces reproduce.txt"
echo "== Section 4: Table 2 and the counts from the stored scan (data/covers_a.tsv, data/covers_b.tsv)"
run_cmp cover_table.txt $PY cover_table.py
run_cmp "$ROOT/note/covers_rows.tex" $PY cover_table.py --tex
echo "cover_table.py reproduces cover_table.txt and note/covers_rows.tex"
run_cmp classical.txt $PY classical.py
run_cmp classical_kept.txt $PY classical.py --kept
run_cmp gh_original.txt $PY gh_original.py data
run_cmp thm42.txt $PY thm42.py data
echo "classical.py, gh_original.py and thm42.py reproduce their recorded outputs"
echo "== Section 4.5: the three families beyond n <= 1300"
run_cmp families_A.txt $PY families.py A 4 80
run_cmp families_B.txt $PY families.py B 1 64
run_cmp families_C.txt $PY families.py C 2 89
echo "families.py reproduces families_A.txt, families_B.txt and families_C.txt"
echo "== further families: incidence graphs of symmetric designs and antipodal covers of K_{n,n}"
run_cmp data/designs.tsv $PY family_scan.py designs 904
run_cmp data/knn.tsv $PY family_scan.py knn 169
echo "family_scan.py reproduces data/designs.tsv and data/knn.tsv"
echo "== Figures 1 and 2"
mkdir -p "$TMP/fig/note" "$TMP/fig/verify"; cp -r "$ROOT/note/figures" "$TMP/fig/note/"; cp cover_table.txt "$TMP/fig/verify/"
$PY "$TMP/fig/note/figures/mkfig.py" > /dev/null
for f in fig_scan.tikz fig_covers.tikz covers.tsv; do cmp "$TMP/fig/note/figures/$f" "$ROOT/note/figures/$f"; done
echo "mkfig.py reproduces fig_scan.tikz, fig_covers.tikz and covers.tsv"
if [ "$TABLES" = 1 ]; then
  echo "== Section 5: Williford's tables (Internet Archive copies of 29 April 2025)"
  sh fetch_tables.sh
  for T in qprim3table tableqbip4 tableqbip5; do run_cmp qpoly_$T.txt $PY qpoly_frame_exact.py "$ROOT/tables/wb25_$T.html"; done
  run_cmp galois_sums.txt $PY galois_sums_exact.py
  run_cmp projector_sums.txt $PY list_projector_sums_exact.py
  echo "qpoly_frame_exact.py, galois_sums_exact.py and list_projector_sums_exact.py reproduce their recorded outputs"
fi
if [ "$SCAN" = 1 ]; then
  echo "== Section 4.1: full rescan of the covers n <= 1300"
  $PY cover_scan.py 2 900 > "$TMP/covers_a.tsv"; cmp "$TMP/covers_a.tsv" data/covers_a.tsv
  $PY cover_scan.py 901 1300 > "$TMP/covers_b.tsv"; cmp "$TMP/covers_b.tsv" data/covers_b.tsv
  echo "cover_scan.py reproduces data/covers_a.tsv and data/covers_b.tsv"
fi
echo "ALL CHECKS PASS"
