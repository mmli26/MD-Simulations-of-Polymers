#!/bin/bash -login
#SBATCH -A ID#
#SBATCH -J msd
#SBATCH -o msd-job-%A_%a.out
#SBATCH -e msd-job-%A_%a.err
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH -c 32
#SBATCH -t 01:00:00
#SBATCH --array=0-31

# --- Load Required Modules ---
# Ensure you load a Python environment that has NumPy
module load python

# --- Set Parameters ---
# Directory where your 'dump.*.txt' files are located
COORD_DIR="../../simulation/langevin/coord/"

# Timestep range for analysis
START_STEP=00000000
END_STEP=10000000

# --- Run the 'calculate' step in parallel using the job array ---
echo "Starting MSD calculation for Job ID: ${SLURM_ARRAY_TASK_ID}"

srun python calculate_msd.py calculate \
    --directory ${COORD_DIR} \
    --init_step ${START_STEP} \
    --end_step ${END_STEP} \
    --job_id ${SLURM_ARRAY_TASK_ID} \
    --num_jobs ${SLURM_ARRAY_TASK_COUNT}

echo "Job ${SLURM_ARRAY_TASK_ID} has finished."
