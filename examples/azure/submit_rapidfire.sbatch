#!/bin/bash -l
# Run multiple Fireworks serially in one Slurm allocation.
#SBATCH --account=cae_cmri235_azure
#SBATCH --partition=debug_eus_D8s-v5_C4_M32_ONDEMAND
#SBATCH --job-name=d3-rapidfire
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/lustre2/scratch/%u/d3workflow/logs/%x-%j.out
#SBATCH --error=/lustre2/scratch/%u/d3workflow/logs/%x-%j.err

set -euo pipefail

module purge
module load ecc/Miniconda3/25.1.1
module load ecc/rclone/v1.74.4
module load ecc/gaussian/g16-A.03

conda activate fw_workflow

WORKROOT="/lustre2/scratch/$USER/d3workflow"
export PYTHONPATH="$WORKROOT/d3tales_api:${PYTHONPATH:-}"
export FW_CONFIG_FILE="$WORKROOT/config/FW_config.yaml"
export DB_INFO_FILE="$WORKROOT/config/db_infos.json"
export LP_FILE="$WORKROOT/config/my_launchpad.yaml"
export APPTAINER_BIND=/lustre2

# Needed for d3tales_web uploads.
UPLOAD_CREDENTIALS_FILE="${UPLOAD_CREDENTIALS_FILE:-$HOME/.config/d3tales/upload.env}"
if [[ -r "$UPLOAD_CREDENTIALS_FILE" ]]; then
    # shellcheck disable=SC1090
    source "$UPLOAD_CREDENTIALS_FILE"
fi

mkdir -p "$WORKROOT/launchdir" "$WORKROOT/logs" "$WORKROOT/calculations"
cd "$WORKROOT/launchdir"

# Override with: NLAUNCHES=20 sbatch submit_rapidfire.sbatch
NLAUNCHES="${NLAUNCHES:-10}"

echo "Host: $(hostname)"
echo "Start: $(date '+%F %T %Z')"
echo "Running rapidfire with nlaunches=$NLAUNCHES"
rlaunch rapidfire --nlaunches "$NLAUNCHES"
echo "End: $(date '+%F %T %Z')"

