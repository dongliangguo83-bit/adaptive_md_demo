#!/usr/bin/env bash
# ============================================================================
# SLURM template: run N native AdaptiveMD workers on a compute node.
#
# Submit:  sbatch hpc/submit_slurm.sh
#
# The login node should run 3_run.py with
#     --dblocation <db-host>:27017
# pointing at the same MongoDB (shared or network mounted).
# ============================================================================
#SBATCH --job-name=admd-workers
#SBATCH --partition=normal
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=2
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --output=admd_workers_%j.out

module load anaconda            # or your environment modules
source /path/to/adaptive_md_demo/.venv/bin/activate

PROJECT=${PROJECT:-alanine-demo}
DB_HOST=${DB_HOST:-localhost}
N_WORKERS=${N_WORKERS:-2}       # workers per node

for ((i=0; i<N_WORKERS; i++)); do
    python worker_main.py \
        --project "$PROJECT" \
        --dblocation "${DB_HOST}:27017" \
        --sleep 2 --verbose &
done

wait
