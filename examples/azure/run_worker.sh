#!/bin/bash
set -euo pipefail

N="${1:-1}"

for i in $(seq 1 "$N"); do
  sbatch submit_singleshot.sbatch
done

