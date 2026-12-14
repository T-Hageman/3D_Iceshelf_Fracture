#!/usr/bin/env bash
# Run one simulation of the paper on 32 MPI processes.
# Usage: scripts/run_case.sh CASE, where CASE is a folder name in cases/.
# Optional environment variables: ICECODE (solver executable), MPI_LAUNCHER (default mpirun).
set -euo pipefail
cd -- "$(dirname -- "$0")/.."

if [[ $# != 1 || ! $1 =~ ^H_(100|200)_strainRate_(0[.]0|1e-10|1[.]5e-10)_Q_in0[.]1$ ]]; then
    echo "Usage: $0 CASE, with CASE one of:" >&2
    ls cases >&2
    exit 2
fi

case_id=$1
case_input="cases/$case_id/inputs.json"
results="Results_Sweep/$case_id/Results"
icecode=${ICECODE:-./build/icefem/IceCode}
mpi_launcher=${MPI_LAUNCHER:-mpirun}
mesh=$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["mesh"]["file"])' "$case_input")

if [[ ! -x $icecode || ! -f $mesh ]]; then
    printf 'Build the executable and generate the mesh before running %s.\nRequired: %s and %s\n' \
        "$case_id" "$icecode" "$mesh" >&2
    exit 2
fi

mkdir -p -- "$(dirname -- "$results")" Logs
# Create the run directory exclusively so simultaneous or repeated submissions cannot mix results.
if ! mkdir -- "$results"; then
    printf 'Move the existing run directory before starting a new run: %s\n' "$results" >&2
    exit 2
fi
"$mpi_launcher" -np 32 "$icecode" "$case_input" 2>&1 | tee -- "Logs/$case_id.log"
