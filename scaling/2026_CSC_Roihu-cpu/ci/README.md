# Roihu-cpu scaling CI check

On-demand regression check of Vlasiator performance on Roihu-cpu against the scaling reference data in `scaling/2026_CSC_Roihu-cpu`.

- Workflow: `.github/workflows/roihu-cpu-scaling.yml` (manual `workflow_dispatch`, matrix entry with runner label `roihu_cpu` and arch `roihu_cpu`)
- Slurm wrapper: `.github/workflows/slurm_run.sh`, the same one the HPC jobs of `github-ci.yml` (e.g. LUMI) use. The `roihu_cpu` entries in its per-arch tables set the build resources, and `scaling_dir` / `scaling_account` / `scaling_partition*` set the scaling runs.
- Driver script: `scaling_ci.sh` (this folder)

To add another machine, add its arch to the `slurm_run.sh` tables, give it a folder with a `ci/scaling_ci.sh`, and add a matrix entry.

## What it runs

| Case | Nodes | Setup | Reference |
|---|---|---|---|
| Weak, RIB | 1, 4, 9 | `weak/IPshock.cfg` with the domain expanded by √n along both *y* and *z* | `weak/RIB/along_yz.dat` |
| Strong | 10, 14, 18 | `strong/IPshock.cfg` unchanged | `strong/timings.dat` |

All runs use 24 tasks per node, 16 threads per task, and `--exclusive`, the same as the reference `job.sh` files. The 9-node weak config is identical to the strong config.

## Workflow steps

1. `slurm_run.sh CLEANUP`, `make clean`, `slurm_run.sh BUILD_LIBS` and `slurm_run.sh COMPILE_PROD false`, as in `github-ci.yml`. The libraries are fetched and built on a compute node.
2. `slurm_run.sh RUN_SCALING` → `scaling_ci.sh run`: create one directory per case under `scaling_runs/`, write its cfg and `job.sh` (account and partition from `slurm_run.sh`), and submit all cases at once with `sbatch --parsable`. Job ids are saved in `scaling_runs/jobs.txt`. All jobs of a campaign, including the compare job, are named `CI_scaling_<tag>_<case>` with `SCALING_RUN_TAG` = `<run id>_<run attempt>` in CI (`<date>_<pid>` by hand); on cancellation the workflow `scancel`s exactly the jobs with its own prefix, leaving other campaigns alone.
3. In the same step, `scaling_ci.sh compare` is submitted as a small job (shared `small` partition, `constraint_small` settings) with `--dependency=afterany:<all run ids>`, so it starts once all runs have ended, whether they succeeded or not. The step blocks on it with `sbatch -W` and takes its exit code; no polling. The compare job prints the final job states, checks that each case's job is `COMPLETED`, extracts timings the same way as `weak/extract.sh` (`logfile.txt` total run time; `Propagate`, `Spatial-space` and `Velocity-space` from `phiprof_0.txt`) and compares them with the reference row for that node count. Its output is in `scaling_runs/compare-<jobid>.out`.
4. Upload the new `.dat` files, cfgs, job scripts, Slurm output, logfiles, diagnostic and all phiprof files as the `scaling-results-<arch>` artifact.

## Pass/fail criterion

The check fails if a case's job did not complete, if a case has no reference row, or if its **total run time** is more than the tolerance (default 10 %) slower than the reference. Phiprof timer ratios are reported but do not affect the result. Cases faster than the reference by more than the tolerance are flagged but pass. The step summary also lists total-run-time scaling efficiency (new vs. reference) relative to the smallest node count of each kind.

## Inputs

| Input | Default | Notes |
|---|---|---|
| `tolerance` | `10` | percent |
| `weak_nodes` | `1 4 9` | must be squares |
| `strong_nodes` | `10 14 18` | must have a row in `strong/timings.dat` |
| `time_limit` | `02:00:00` | per case; the reference runs take about 45–75 min |

Builds run on the shared `small` partition. The scaling runs use `medium` for up to 6 nodes and `large` for more (Roihu partition limits; `large` needs access granted to the project). Account and partitions are set per arch in `slurm_run.sh` (`scaling_account`, `scaling_partition`, `scaling_partition_max_nodes`, `scaling_partition_large`).

## Running by hand

From any directory; the runs go to `./scaling_runs` and the binary defaults to `./vlasiator`, so from the repository root after a build:

```
scaling/2026_CSC_Roihu-cpu/ci/scaling_ci.sh run       # submits runs + dependent compare job, blocks until compare ends
scaling/2026_CSC_Roihu-cpu/ci/scaling_ci.sh compare   # optional: redo the comparison of finished runs (login node is fine)
```

Environment variables documented at the top of `scaling_ci.sh` override the defaults (binary path, run directory, node counts, account, partition, time limit, tolerance).
