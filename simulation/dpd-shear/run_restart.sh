#!/bin/bash
#SBATCH -A ID#
#SBATCH -J dpd-shear
#SBATCH -o %x-%j.out
#SBATCH -e %x-%j.err
#SBATCH -N 20
#SBATCH -t 36:00:00
#SBATCH -p batch
#SBATCH -q normal
#SBATCH --threads-per-core=1
##SBATCH --mail-user=<your-email>
##SBATCH --mail-type=ALL

# --- Diagnostic Information ---
# This is useful for making sure the job runs in the correct place.
echo "Job started on $(hostname) at $(date)"
echo "Current working directory is $(pwd)"
echo "Files in this directory:"
ls -l
echo ""

# --- Environment Setup ---
export OMP_NUM_THREADS=1

srun -n 640 --threads-per-core=1 ${LMP:-lmp} -in in.restart -v random $RANDOM -v data_file polymer.dat

echo "Done!"

