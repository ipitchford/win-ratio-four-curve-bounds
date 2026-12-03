#!/bin/sh
# Replay every check in order, from any directory:  sh code/replay.sh [--with-r]
# PYTHON may name the interpreter command (default python3). Stops at the first failure.
set -eu
cd "$(dirname "$0")/.."
PY=${PYTHON:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
run() {
    echo "=== $*"
    "$@"
}
for script in fetch_winkm_inputs prepare_curves reproduce verify colon_landmark \
              check_multiple_landmarks toy_example escort1st bands bootstrap; do
    # shellcheck disable=SC2086
    run $PY -O code/$script.py
done
if [ "${1:-}" = "--with-r" ]; then
    for script in audit_winkm test_winkm_patch escort1st_tutorial audit_ipcw audit_censor_ties audit_ipcw_grids; do
        run Rscript code/$script.R
    done
fi
echo "All requested checks passed."
