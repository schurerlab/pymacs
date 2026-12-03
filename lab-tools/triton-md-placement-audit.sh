#!/usr/bin/env bash
# Read-only audit for live Triton MD jobs. Run on a Triton login host:
#   bash triton-md-placement-audit.sh 109832 109833
set -euo pipefail

if (( $# == 0 )); then
    echo "Usage: $0 JOBID [JOBID ...]" >&2
    exit 2
fi

for job_id in "$@"; do
    printf '\n===== LSF job %s =====\n' "$job_id"
    bjobs -l -aff "$job_id"
    host=$(bjobs -noheader -o exec_host "$job_id" | awk '{print $1}' | sed 's/\*//g; s/.*://')
    if [[ -z "$host" ]]; then
        echo "Job is not running; no execution host available."
        continue
    fi
    printf '\n===== %s: GROMACS processes and CPU masks =====\n' "$host"
    ssh "$host" "
        set -e
        pgrep -af 'gmx(_mpi)? mdrun' || true
        for pid in \$(pgrep -f 'gmx(_mpi)? mdrun' || true); do
            echo \"--- PID=\$pid ---\"
            tr '\\0' ' ' < /proc/\$pid/cmdline; echo
            grep -E '^(Cpus_allowed_list|Mems_allowed_list|Threads):' /proc/\$pid/status
            echo cgroup:; cat /proc/\$pid/cgroup
            ps -L -o pid,tid,psr,pcpu,stat,comm -p \$pid
        done
        echo '--- GPU process accounting ---'
        nvidia-smi --query-compute-apps=pid,process_name,used_memory,gpu_uuid --format=csv,noheader || true
    "
done

