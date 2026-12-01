#!/usr/bin/env bash
# Replay the computational parts of the proof that no [[16,5,5]] qubit stabilizer code exists.
#
#   ./replay.sh            the proof (about three minutes on an Apple M3): the five Farkas
#                          certificates, the parity congruence, and the label check with its
#                          positive control
#   ./replay.sh --census   also re-verify completeness of census/cells.json (needs pynauty;
#                          CENSUS_PYTHON=... selects a different interpreter for this step)
#   ./replay.sh --search   also run the second check: the direct search for the extension map
#                          (DFS and SAT over all classes with m <= 9, about 45 core-hours)
#   Environment: PYTHON (needs sympy; --search also needs numpy and python-sat), CENSUS_PYTHON, CC.
set -euo pipefail
cd "$(dirname "$0")"
PY=$(command -v "${PYTHON:-python3}" || echo "${PYTHON:-python3}"); case "$PY" in /*) ;; *) PY="$PWD/$PY";; esac
# the census step needs pynauty; set CENSUS_PYTHON if that lives in a different interpreter
PYC=$(command -v "${CENSUS_PYTHON:-$PY}" || echo "${CENSUS_PYTHON:-$PY}"); case "$PYC" in /*) ;; *) PYC="$PWD/$PYC";; esac
CC=${CC:-cc}
CENSUS=0; SEARCH=0
for a in "$@"; do case "$a" in --census) CENSUS=1;; --search) SEARCH=1;; *) echo "unknown option $a"; exit 2;; esac; done

echo "== 1. Farkas certificates (exact integers, standard library only)"
$PY certificates/check_certificates.py

echo "== 2. Parity congruence"
$PY parity_congruence.py | tail -1

echo "== 3. Labels: every label set and an anticommuting pair for each (standard library only)"
$PY labels/check_labels.py

if [ $CENSUS = 1 ]; then
  echo "== 4. Census: completeness of cells.json and empty cells"
  $PYC census/check_cells.py | tail -6
fi

if [ $SEARCH = 1 ]; then
  # every search below must end with "survivors []"; a node-limit stop counts as a survivor
  check_none() {
    local out; out=$(cat); echo "$out"
    if ! echo "$out" | grep -q survivors || echo "$out" | grep survivors | grep -vq 'survivors \[\]$'; then
      echo "FAILED: unresolved classes"; exit 1; fi
  }
  # a positive control must report that a map exists
  check_found() {
    local out; out=$(cat); echo "$out"
    echo "$out" | grep -Eq ': (FOUND|True) ' || { echo "FAILED: positive control"; exit 1; }
  }
  echo "== 5. Second check: direct search for the extension map"
  cd search
  for p in phisearch phisearch2 phisearch3; do $CC -O3 -o $p $p.c; done
  echo "-- positive controls on the [[16,4,5]] code (all must be FOUND/True)"
  for p in phisearch phisearch2 phisearch3; do PHIPROG=./$p $PY control_c.py | tail -1 | check_found; done
  $PY sat_control.py | tail -1 | check_found
  $PY sat_sym_control.py | tail -1 | check_found
  echo "-- m=6,7,8: DFS without symmetry reduction"
  PHIPROG=./phisearch2 $PY run_c.py 6 7 8 | grep survivors | check_none
  echo "-- m=6,7,8: SAT with symmetry breaking"
  $PY sat_sym.py 6:all 7:all 8:all | tail -1 | check_none
  echo "-- m=9: two separate depth-first searches"
  PHIPROG=./phisearch $PY run_c.py 9 | grep survivors | check_none
  $PY run_m9_alt.py all 7 | tail -1 | check_none
fi
echo "REPLAY OK"
