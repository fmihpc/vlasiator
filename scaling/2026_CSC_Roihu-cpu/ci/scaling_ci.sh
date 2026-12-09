#!/bin/bash
#
# Run the Roihu-cpu scaling cases of this folder and compare them with the
# reference timings stored next to it. Called in CI by .github/workflows/slurm_run.sh
# (RUN_SCALING), which sets the Slurm account and partition per arch,
# but can be run by hand from the repository root as well.
#
#   scaling_ci.sh run       Set up one run directory per case, submit all cases
#                           at once, then submit "compare" as a job depending on
#                           all of them having ended (afterany) and block on it
#                           (sbatch -W). Exits with the exit code of "compare".
#                           Job ids go to $RUN_ROOT/jobs.txt.
#   scaling_ci.sh compare   Extract the timings of the finished runs, write them
#                           in the reference .dat format and compare them with
#                           the reference data. Exits 1 if a case is missing or
#                           its total run time exceeds the tolerance.
#
# Cases:
#   weak   RIB load balancing, domain expanded along both y and z by sqrt(nodes)
#          (reference: weak/RIB/along_yz.dat)
#   strong the strong/IPshock.cfg setup (reference: strong/timings.dat)
#
# Environment (defaults in brackets):
#   VLASIATOR_BIN        vlasiator binary                  [$PWD/vlasiator]
#   VLASIATOR_ROOT       repository root (for modules/)    [this checkout]
#   VLASIATOR_ARCH       modules/<arch>.sh to load in jobs [roihu_cpu]
#   RUN_ROOT             where the run directories go      [$PWD/scaling_runs]
#   WEAK_NODES           weak node counts, squares only    [1 4 9]
#   STRONG_NODES         strong node counts                [10 14 18]
#   SLURM_ACCOUNT_CI     Slurm account                     [project_2001659]
#   SLURM_PARTITION_CI   Slurm partition                   [medium]
#   SLURM_PARTITION_MAX_NODES_CI  node limit of SLURM_PARTITION_CI [6]
#   SLURM_PARTITION_LARGE_CI      partition for larger runs        [large]
#   SLURM_TIME_CI        Slurm time limit per case         [02:00:00]
#   COMPARE_SBATCH_FLAGS sbatch flags of the compare job   [--account=$SLURM_ACCOUNT_CI --partition=small -t 00:15:00]
#   TOLERANCE            allowed total run time slowdown, % [10]
#   GITHUB_STEP_SUMMARY  if set, the comparison table is appended to it
#   SCALING_RUN_TAG      unique tag in all job names, CI_scaling_<tag>_<case>, so that one
#                        campaign's jobs can be found/cancelled by name [<date>_<pid>]

set -u

SCALING_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
VLASIATOR_ROOT=${VLASIATOR_ROOT:-$(cd "$SCALING_DIR/../.." && pwd)}
VLASIATOR_ARCH=${VLASIATOR_ARCH:-roihu_cpu}
VLASIATOR_BIN=${VLASIATOR_BIN:-$PWD/vlasiator}
RUN_ROOT=${RUN_ROOT:-$PWD/scaling_runs}
WEAK_NODES=${WEAK_NODES-1 4 9}         # set but empty: no weak cases
STRONG_NODES=${STRONG_NODES-10 14 18}  # set but empty: no strong cases
SLURM_ACCOUNT_CI=${SLURM_ACCOUNT_CI:-project_2001659}
SLURM_PARTITION_CI=${SLURM_PARTITION_CI:-medium}
SLURM_PARTITION_MAX_NODES_CI=${SLURM_PARTITION_MAX_NODES_CI:-6}
SLURM_PARTITION_LARGE_CI=${SLURM_PARTITION_LARGE_CI:-large}
SLURM_TIME_CI=${SLURM_TIME_CI:-02:00:00}
COMPARE_SBATCH_FLAGS=${COMPARE_SBATCH_FLAGS:---account=$SLURM_ACCOUNT_CI --partition=small -t 00:15:00}
TOLERANCE=${TOLERANCE:-10}
SCALING_RUN_TAG=${SCALING_RUN_TAG:-$(date +%Y%m%d%H%M%S)_$$}
JOB_NAME_PREFIX=CI_scaling_${SCALING_RUN_TAG}_
# The compare job inherits the environment (sbatch --export=ALL default), so it sees the same settings.
export VLASIATOR_ROOT VLASIATOR_ARCH VLASIATOR_BIN RUN_ROOT WEAK_NODES STRONG_NODES TOLERANCE

WEAK_REFERENCE=$SCALING_DIR/weak/RIB/along_yz.dat
STRONG_REFERENCE=$SCALING_DIR/strong/timings.dat

# Base cell counts and half-extents (in units of 1e6 m) of the 1-node weak case along y and z.
WEAK_BASE_LENGTH=16
WEAK_BASE_HALF_EXTENT=8

summary() {
   if [[ -n ${GITHUB_STEP_SUMMARY:-} ]]; then
      echo -e "$*" >> "$GITHUB_STEP_SUMMARY"
   fi
}

case_list() {
   local n
   for n in $WEAK_NODES; do echo "weak $n"; done
   for n in $STRONG_NODES; do echo "strong $n"; done
}

# Write the job script for one case, following ../weak/job.sh and ../strong/job.sh.
write_job_script() {
   local dir=$1 nodes=$2 name=$3 partition=$SLURM_PARTITION_CI
   if (( nodes > SLURM_PARTITION_MAX_NODES_CI )); then
      partition=$SLURM_PARTITION_LARGE_CI
   fi
   cat > "$dir/job.sh" <<EOF
#!/bin/bash -l
#SBATCH --time=$SLURM_TIME_CI
#SBATCH --job-name=$name
#SBATCH --account=$SLURM_ACCOUNT_CI
#SBATCH --partition=$partition
#SBATCH --ntasks-per-node=24
#SBATCH --cpus-per-task=16
#SBATCH --nodes=$nodes
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH -o slurm-%j.out

export OMP_NUM_THREADS=\$SLURM_CPUS_PER_TASK
export OMP_PLACES=sockets
export PHIPROF_PRINTS=detailed

source $VLASIATOR_ROOT/modules/$VLASIATOR_ARCH.sh
module list

umask 007
srun $VLASIATOR_BIN --run_config IPshock.cfg
EOF
}

setup_weak() {
   local nodes=$1 dir=$2 m
   m=$(awk -v n="$nodes" 'BEGIN { m = int(sqrt(n) + 0.5); print (m * m == n) ? m : 0 }')
   if (( m == 0 )); then
      echo "Weak scaling node count $nodes is not a square, cannot expand along both y and z." >&2
      return 1
   fi
   local length=$(( WEAK_BASE_LENGTH * m )) extent=$(( WEAK_BASE_HALF_EXTENT * m ))
   sed -e "s/^y_length *=.*/y_length = $length/" \
       -e "s/^z_length *=.*/z_length = $length/" \
       -e "s/^y_min *=.*/y_min = -${extent}e6/" \
       -e "s/^y_max *=.*/y_max =  ${extent}e6/" \
       -e "s/^z_min *=.*/z_min = -${extent}e6/" \
       -e "s/^z_max *=.*/z_max =  ${extent}e6/" \
       "$SCALING_DIR/weak/IPshock.cfg" > "$dir/IPshock.cfg"
   cp "$SCALING_DIR/weak/upstream.dat" "$dir/"
}

setup_strong() {
   local dir=$2
   cp "$SCALING_DIR/strong/IPshock.cfg" "$SCALING_DIR/strong/upstream.dat" "$dir/"
}

do_run() {
   if [[ ! -x $VLASIATOR_BIN ]]; then
      echo "Vlasiator binary $VLASIATOR_BIN not found or not executable." >&2
      exit 1
   fi
   rm -rf "$RUN_ROOT"
   mkdir -p "$RUN_ROOT"

   local kind nodes dir name id ids=() cases=()
   while read -r kind nodes; do
      dir=$RUN_ROOT/${kind}_nodes_$nodes
      name=${JOB_NAME_PREFIX}${kind}_$nodes
      mkdir -p "$dir"
      "setup_$kind" "$nodes" "$dir" || { cancel_jobs "${ids[@]}"; exit 1; }
      write_job_script "$dir" "$nodes" "$name"
      echo "== $kind scaling, $nodes node(s): $dir"
      grep -E "^(x|y|z)_(length|min|max) *=|^algorithm *=" "$dir/IPshock.cfg"
      if ! id=$(cd "$dir" && sbatch --parsable job.sh); then
         echo "Submitting $kind scaling on $nodes nodes failed." >&2
         cancel_jobs "${ids[@]}"
         exit 1
      fi
      id=${id%%;*}   # --parsable prints "jobid[;cluster]"
      echo "Submitted job $id"
      ids+=("$id")
      cases+=("$kind $nodes $id")
   done < <(case_list)

   printf "%s\n" "${cases[@]}" > "$RUN_ROOT/jobs.txt"

   # Compare once all runs have ended, whatever their outcome (afterany), and block until then.
   # sbatch -W returns the exit code of the compare job.
   local rc=0
   echo "Submitting the comparison, depending on jobs ${ids[*]}"
   sbatch -W $COMPARE_SBATCH_FLAGS -n 1 -c 1 --mem-per-cpu=1G \
      --job-name=${JOB_NAME_PREFIX}compare --output="$RUN_ROOT/compare-%j.out" \
      --dependency=afterany:$(IFS=:; echo "${ids[*]}") \
      --wrap "$SCALING_DIR/ci/scaling_ci.sh compare" || rc=$?
   cat "$RUN_ROOT"/compare-*.out 2>/dev/null
   # If the compare job could not be submitted, the runs would be left behind; after a compare
   # job that ran they have all ended already, so this is a no-op then.
   (( rc != 0 )) && cancel_jobs "${ids[@]}"
   return $rc
}

cancel_jobs() {
   (( $# )) && scancel "$@" 2>/dev/null
   return 0
}

# Print "Total Propagate Spatial-space Velocity-space" of a finished run, same extraction as ../weak/extract.sh.
extract_timings() {
   local dir=$1
   [[ -f $dir/logfile.txt && -f $dir/phiprof_0.txt ]] || return 1
   local total propagate spatial velocity
   total=$(grep "total run" "$dir/logfile.txt" | tr "_" "|" | tr "/" "|" | tr " " "|" | cut --delimiter="|" -f 6)
   propagate=$(grep "Propagate  " "$dir/phiprof_0.txt" | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7 | tr -d "|")
   spatial=$(grep "Spatial-space  " "$dir/phiprof_0.txt" | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7)
   velocity=$(grep "Velocity-space  " "$dir/phiprof_0.txt" | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7)
   echo $total $propagate $spatial $velocity | awk '
      NF == 4 {
         ok = 1
         for (i = 1; i <= 4; i++) if ($i !~ /^[0-9]+(\.[0-9]*)?([eE][-+]?[0-9]+)?$/ || $i + 0 <= 0) ok = 0
         if (ok) print $1, $2, $3, $4
      }
      END { exit !ok }'
}

# Print columns 2-5 of the reference row for a node count.
reference_timings() {
   awk -v n="$2" '$1 == n { print $2, $3, $4, $5; found = 1; exit } END { exit !found }' "$1"
}

do_compare() {
   local kind nodes dir ref new fail=0
   if [[ -s $RUN_ROOT/jobs.txt ]]; then
      echo "Final job states:"
      sacct -X -o JobID,JobName%24,NNodes,State,Elapsed,ExitCode -j "$(awk '{ print $3 }' "$RUN_ROOT/jobs.txt" | paste -sd,)"
   fi
   local -A outfile=([weak]=$RUN_ROOT/weak_RIB_along_yz.dat [strong]=$RUN_ROOT/strong_timings.dat)
   for kind in weak strong; do
      echo "Nodes Total Propagate Spatial-space Velocity-space" > "${outfile[$kind]}"
   done

   summary "## Roihu-cpu scaling vs. reference\n"
   summary "Ratio = new / reference time, so values above 1 are slower. The check fails if a case is missing or its **total run time** ratio exceeds $(awk -v t="$TOLERANCE" 'BEGIN { printf "%.3f", 1 + t / 100 }') (tolerance ${TOLERANCE} %).\n"
   summary "| Case | Nodes | Total (s) new / ref | Total ratio | Propagate ratio | Spatial-space ratio | Velocity-space ratio | Status |"
   summary "|---|---:|---:|---:|---:|---:|---:|:---:|"

   printf "%-7s %5s %20s %8s %8s %8s %8s  %s\n" case nodes "total new/ref" total prop spatial velocity status
   while read -r kind nodes; do
      dir=$RUN_ROOT/${kind}_nodes_$nodes
      if [[ $kind == weak ]]; then reffile=$WEAK_REFERENCE; else reffile=$STRONG_REFERENCE; fi
      if ! ref=$(reference_timings "$reffile" "$nodes"); then
         echo "No reference for $kind scaling on $nodes nodes in $reffile." >&2
         summary "| $kind | $nodes | | | | | | :red_circle: no reference data |"
         fail=1
         continue
      fi
      local jobid state
      jobid=$(awk -v k="$kind" -v n="$nodes" '$1 == k && $2 == n { print $3 }' "$RUN_ROOT/jobs.txt" 2>/dev/null)
      state=$(sacct -n -X -P -o State -j "${jobid:-0}" 2>/dev/null | head -n 1)
      state=${state:-UNKNOWN}
      if [[ $state != COMPLETED ]] || ! new=$(extract_timings "$dir"); then
         echo "$kind scaling on $nodes nodes: job ${jobid:-?} state $state, no usable timings in $dir." >&2
         summary "| $kind | $nodes | – / ${ref%% *} | | | | | :red_circle: job ${jobid:-?} $state |"
         fail=1
         continue
      fi
      echo "$nodes $new" >> "${outfile[$kind]}"
      local line status
      line=$(echo "$new $ref" | awk -v tol="$TOLERANCE" '{
         limit = 1 + tol / 100
         for (i = 1; i <= 4; i++) r[i] = $i / $(i + 4)
         status = (r[1] > limit) ? "FAIL" : (r[1] < 2 - limit ? "FASTER" : "OK")
         printf "%s %s %.3f %.3f %.3f %.3f %s\n", $1, $5, r[1], r[2], r[3], r[4], status
      }')
      read -r tnew tref rtot rprop rspat rvel status <<< "$line"
      printf "%-7s %5s %20s %8s %8s %8s %8s  %s\n" "$kind" "$nodes" "$tnew/$tref" "$rtot" "$rprop" "$rspat" "$rvel" "$status"
      case $status in
         FAIL)   fail=1; icon=":red_circle: slower" ;;
         FASTER) icon=":green_circle: faster" ;;
         *)      icon=":white_check_mark:" ;;
      esac
      summary "| $kind | $nodes | $tnew / $tref | $rtot | $rprop | $rspat | $rvel | $icon |"
   done < <(case_list)

   # Scaling efficiencies relative to the smallest node count of each kind, as in the gnuplot scripts.
   summary "\n### Total run time scaling efficiency\n"
   summary "Relative to the smallest node count run. Weak: t(n0) / t(n). Strong: n0 t(n0) / (n t(n)).\n"
   summary "| Case | Nodes | Efficiency new | Efficiency ref |"
   summary "|---|---:|---:|---:|"
   for kind in weak strong; do
      if [[ $kind == weak ]]; then reffile=$WEAK_REFERENCE; else reffile=$STRONG_REFERENCE; fi
      local nodelist
      if [[ $kind == weak ]]; then nodelist=$WEAK_NODES; else nodelist=$STRONG_NODES; fi
      awk -v kind="$kind" -v nodes="$nodelist" '
         BEGIN { n = split(nodes, want, " ") }
         FNR == 1 { file++ }
         file == 1 && FNR > 1 { newt[$1] = $2 }
         file == 2 && FNR > 1 && !($1 in reft) { reft[$1] = $2 }
         END {
            n0 = want[1]
            for (i = 1; i <= n; i++) {
               k = want[i]
               en = (newt[k] > 0 && newt[n0] > 0) ? eff(kind, n0, newt[n0], k, newt[k]) : "–"
               er = (reft[k] > 0 && reft[n0] > 0) ? eff(kind, n0, reft[n0], k, reft[k]) : "–"
               printf "| %s | %s | %s | %s |\n", kind, k, en, er
            }
         }
         function eff(kind, n0, t0, k, t) {
            return sprintf("%.3f", kind == "weak" ? t0 / t : n0 * t0 / (k * t))
         }' "${outfile[$kind]}" "$reffile" | while read -r row; do summary "$row"; done
   done

   echo "New timings written to ${outfile[weak]} and ${outfile[strong]}."
   if (( fail )); then
      summary "\n:red_circle: At least one case failed or exceeded the tolerance."
      exit 1
   fi
   summary "\n:white_check_mark: All cases within tolerance."
}

case ${1:-} in
   run)     do_run ;;
   compare) do_compare ;;
   *)       echo "Usage: $0 run|compare" >&2; exit 2 ;;
esac
