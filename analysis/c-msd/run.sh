#!/bin/bash
#SBATCH -A ID#
#SBATCH -J test
#SBATCH -o %x-%j.out
#SBATCH -e %x-%j.err
#SBATCH -N 1
#SBATCH -t 36:00:00
#SBATCH -p batch
#SBATCH -q normal
#SBATCH --threads-per-core=1
##SBATCH --mail-user=<your-email>
##SBATCH --mail-type=ALL

srun -n 32 ./msd_analyzer < in.msd
