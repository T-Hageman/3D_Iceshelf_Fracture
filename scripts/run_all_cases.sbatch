#!/usr/bin/env bash
# Run the six simulations of the paper as a Slurm job array, one simulation per task.
# Submit from the repository root: sbatch scripts/run_all_cases.sbatch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=200G
#SBATCH --time=1-23:59:00
#SBATCH --array=1-6
#SBATCH --job-name=iceshelf-fracture

set -euo pipefail
cd -- "${SLURM_SUBMIT_DIR:?Submit this script with sbatch from the repository root}"
case_ids=(
    H_100_strainRate_0.0_Q_in0.1
    H_100_strainRate_1e-10_Q_in0.1
    H_100_strainRate_1.5e-10_Q_in0.1
    H_200_strainRate_0.0_Q_in0.1
    H_200_strainRate_1e-10_Q_in0.1
    H_200_strainRate_1.5e-10_Q_in0.1
)
task_id=${SLURM_ARRAY_TASK_ID:?Submit this script with sbatch}
if (( task_id < 1 || task_id > ${#case_ids[@]} )); then
    echo "Invalid array index: $task_id" >&2
    exit 2
fi
exec ./scripts/run_case.sh "${case_ids[task_id - 1]}"
