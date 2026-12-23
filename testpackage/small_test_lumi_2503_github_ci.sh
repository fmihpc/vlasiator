#!/bin/bash
#SBATCH -t 01:30:00        # Run time (hh:mm:ss)
#SBATCH --job-name=ctestpackage
#SBATCH -A project_462001935
#SBATCH -p standard
#SBATCH --nodes=1
#SBATCH -c 16                 # CPU cores per task
#SBATCH -n 16                  # number of tasks
#SBATCH --mem=0
#SBATCH --hint=multithread


#If 1, the reference vlsv files are generated
# if 0 then we check the v1
create_verification_files=0

# folder for all reference data
reference_dir="/projappl/project_462001935/testpackage"
cd $SLURM_SUBMIT_DIR
#cd $reference_dir # don't run on /proj

bin="$SLURM_SUBMIT_DIR/../vlasiator"
diffbin="$SLURM_SUBMIT_DIR/../vlsvdiff_DP"

#compare agains which revision
reference_revision="current"

# threads per job (equal to -c )
t=16
module load LUMI/25.03
module load partition/C
module load papi/7.2.0.1


#--------------------------------------------------------------------
#---------------------DO NOT TOUCH-----------------------------------
nodes=$SLURM_NNODES
cores_per_node=128
# Hyperthreading
ht=2
#Change PBS parameters above + the ones here
total_units=$(echo $nodes $cores_per_node $ht | gawk '{print $1*$2*$3}')
units_per_node=$(echo $cores_per_node $ht | gawk '{print $1*$2}')
tasks=$(echo $total_units $t  | gawk '{print $1/$2}')
tasks_per_node=$(echo $units_per_node $t  | gawk '{print $1/$2}')
export OMP_NUM_THREADS=$t

# Setup DLB & Free Agent
export FA_DIR=/scratch/project_462001504/AndrewY/freeAgent
export LIBRARIES_HOME=$SLURM_SUBMIT_DIR/../libraries-lumi_2503
export DLB_HOME=$LIBRARIES_HOME
# Load env.sh first otherwise FA_DIR and DLB_HOME is not set
export LD_LIBRARY_PATH=$FA_DIR/runtime/lib:$DLB_HOME/lib:$LD_LIBRARY_PATH

# Pass to the application in the srun !the order matters!
export FA_PRELOAD=$DLB_HOME/lib/libdlb_mpi.so:$LIBRARIES_HOME/lib/libcce_libomp_shim.so:$FA_DIR/runtime/lib/libomp.so

export OMP_PLACES=cores
export OMP_PROC_BIND=close

# Free agents
export OMP_THREAD_LIMIT=64                  # one socket in lumi-c
export OMP_THREADS_RESERVE="structured(4)"  # Put here the same numbera as as OMP_NUM_THREADS
export KMP_FREE_AGENT_ALL_TASKS=1
export KMP_AFFINITY=machine-cgroup # or maybe machine, depends a bit

# Vlasiator
export VLASIATOR_NUM_TASKS=224 # provided a good granularit in MN5
export VLASIATOR_DLB_BARRIER=1

# DLB flags
export DLB_ARGS="--lewi --ompt --ompt-thread-manager=free-agents-rt --lewi-affinity=nearby-only --barrier --lewi-barrier --lewi-ompt=lend"
#export OMP_WAIT_POLICY="passive"

#command for running stuff
#run_command="mpirun -n $tasks -N $nodes "
run_command="srun --cpus-per-task=$OMP_NUM_THREADS --cpu-bind=cores env LD_PRELOAD=$LD_PRELOAD:$FA_PRELOAD "
small_run_command="srun -n 1 "
run_command_tools="srun -n 1"

umask 007
# Launch the OpenMP job to the allocated compute node
echo "Running $exec on $tasks mpi tasks, with $t threads per task on $nodes nodes ($ht threads per physical core)"

# Define test
source test_definitions_small.sh
wait
# Run tests
source run_tests.sh
wait 20

