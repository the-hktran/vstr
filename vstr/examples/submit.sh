#!/bin/bash
#SBATCH --job-name=vhci_h2o
#SBATCH --error=sbatch.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --account=chem
#SBATCH --partition=chem_shared

# --- Threading Setup (OpenMP / BLAS) ---
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK}

# Move to the submission directory and run
#python calc_ints.py water_dimer.xyz > stdout
python run_vhci.py water_dimer.xyz > stdout_vhci
