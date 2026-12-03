# Triton scheduler-aware MD placement

## Findings (2026-12-03)

Triton has the mechanisms needed to isolate an MD job:

- `LSF_PROCESS_TRACKING=Y`, `LSF_LINUX_CGROUP_ACCT=Y`, and `LSB_RESOURCE_ENFORCE="memory cpu gpu"` are enabled.
- `LSB_GPU_NEW_SYNTAX=extend` is enabled.
- GPU nodes `t021` and `t025` each provide 40 physical cores, 160 logical CPUs, two NUMA nodes, and two V100 GPUs.
- LSF jobs `109832` and `109833` had no effective `affinity[]` request. Thus LSF had no job-specific CPU-core allocation to bind or protect, even though CPU cgroup enforcement is enabled.
- Both jobs were assigned GPU 1. Observed GPU utilization differed substantially (95% versus 28%), so GPU allocation alone does not explain the slow job.

The prior PyMACS template asked only for `-n 16` and `span[hosts=1]`. A slot request is not an exclusive-core request. PyMACS also selected a host-physical GPU and supplied a host-global GROMACS pin offset, which can conflict with LSF's GPU/CPU cgroup and NUMA placement.

## Permanent submission policy

The Triton MD template now requests:

```bash
#BSUB -n {threads}
#BSUB -gpu "num={gpus}:mode=exclusive_process"
#BSUB -R "span[hosts=1] affinity[core(1):cpubind=core:membind=localprefer:distribute=pack]"
```

This requests one scheduler-bound physical core for each slot, binds job processes to those cores, uses NUMA-local memory preferentially, and requests an exclusive GPU. Triton's default GPU policy is strict GPU/CPU locality (`aff=yes`), but its scheduler rejects `aff=yes` when explicitly included in a job-level GPU request. `LSB_RESOURCE_ENFORCE=cpu,gpu` makes the CPU and GPU assignments enforceable rather than advisory.

Triton's `normal`, `gpu4`, and `gpu_test` queues reject the stronger `exclusive=(core,alljobs)` request because they lack the LSF `EXCLUSIVE` queue setting. Therefore this template gives each job a cgroup-bound core set but cannot guarantee that unrelated non-affinity jobs will never be scheduled on the same physical core. Enable `EXCLUSIVE` on an approved GPU queue before adopting all-jobs core exclusivity.

Inside an LSF job, PyMACS now preserves LSF's `CUDA_VISIBLE_DEVICES`, uses GROMACS logical GPU `0`, and uses `-pin auto` instead of a host-global `-pinoffset`. Outside LSF, the existing local NUMA/GPU behavior is retained.

## Live-job audit

No running job is altered by this change. Run the following from Triton to collect the remaining evidence for jobs `109832` and `109833`:

```bash
bash /path/to/Pymacs/lab-tools/triton-md-placement-audit.sh 109832 109833
```

The audit is read-only. It reports LSF affinity, the actual GROMACS command, rank/thread placement, each process's cgroup CPU mask, and GPU processes. To establish overlap, compare `Cpus_allowed_list` values for GROMACS and all other active processes on the same host; overlapping lists prove shared CPU cores. `bjobs -l -aff JOBID` verifies that Triton accepted the new affinity request on a validation job.

## Controlled benchmark

Use one unchanged PROTAC system, the same `md_0_1.tpr`, one V100 model, the new template, and separate scratch copies. Do not alter force field, MDP, integrator, timestep, seeds, or target ensemble. Run 2–5 ns production-only checkpoint-resume benchmarks at 4, 8, and 16 OpenMP threads, one job at a time on the same node class.

For each run record GROMACS `Performance` (ns/day), the template's CPU/GPU preflight, `nvidia-smi dmon` mean GPU utilization, `ps` CPU utilization, and the GROMACS rank/thread line. Select the lowest thread count whose ns/day is within 2–3% of the best result; it is the most resource-efficient default. A 16-core request is retained only if it materially improves throughput.

## Checkpoint-resume migration

1. Leave each 500 ns job running until a current `md_0_1.cpt` exists and its checkpoint time is recorded with `gmx check -f md_0_1.cpt`.
2. Validate the new template on an independent 2–5 ns checkpoint-resume benchmark; inspect `bjobs -l -aff`, CPU masks, `CUDA_VISIBLE_DEVICES`, rank count, and GROMACS performance before adoption.
3. At an ordinary checkpoint boundary, stop the original job cleanly using its existing scheduler/checkpoint mechanism—never delete trajectory, checkpoint, log, TPR, or EDR files.
4. Copy the run directory to a dated migration directory, retain the original read-only, and submit `pymacs_run.py resume` from the copy. This invokes `mdrun -cpi md_0_1.cpt -append` and does not change scientific parameters.
5. Compare the resumed log's continuation time and output continuity to the prior log before accepting the replacement. Keep the original job artifacts until the replacement has completed and passed trajectory continuity checks.

## Sources

IBM documents that `affinity[]` controls CPU and memory placement, `exclusive=(core,alljobs)` requests core exclusivity, and `LSB_RESOURCE_ENFORCE=cpu` makes affinity cgroups restrictive. It also documents that `aff=yes` is the strict GPU/CPU locality mode and `exclusive_process` makes a GPU job-exclusive. See [LSF affinity strings](https://www.ibm.com/docs/en/spectrum-lsf/10.1.0?topic=strings-affinity-string), [CPU enforcement](https://www.ibm.com/support/pages/node/7284932), and [GPU requirements](https://www.ibm.com/docs/en/spectrum-lsf/10.1.0?topic=jobs-configuring-gpu-resource-requirements).
