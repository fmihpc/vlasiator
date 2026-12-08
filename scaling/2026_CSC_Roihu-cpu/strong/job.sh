#!/bin/bash -l
#SBATCH --time=6:00:00
#SBATCH --job-name=vlasiator
#SBATCH --account=project_2001659
#SBATCH --partition=pilot
#SBATCH --ntasks-per-node=24
#SBATCH --cpus-per-task=16
#SBATCH --nodes=144
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH -o slurm-%j-%N.out

# set the number of threads based on --cpus-per-task
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
# Bind OpenMP threads to hardware threads
export OMP_PLACES=sockets

source /projappl/project_2001659/pfaukemp/CPU/vlasiator/modules/roihu_cpu.sh
ulimit -c unlimited

export PHIPROF_PRINTS=detailed


umask 007

base_dir=${PBS_O_WORKDIR:=$(pwd)}
cd  $base_dir

srun ./vlasiator --run_config IPshock.cfg

