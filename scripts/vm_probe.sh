#!/usr/bin/env bash
set -euo pipefail

mkdir -p logs
LOG_FILE="${1:-logs/vm_probe.log}"

{
  echo "=== Timestamp (UTC) ==="
  date -u +"%Y-%m-%dT%H:%M:%SZ"

  echo "=== Host & Kernel ==="
  uname -srmo

  echo "=== CPU (lscpu) ==="
  lscpu | grep -E 'Model name|CPU\(s\)|Thread|NUMA|Flags' || true
  echo "nproc: $(nproc)"

  echo "=== Memory ==="
  free -h

  echo "=== OpenMP & Cgroup Quota ==="
  echo "OMP_NUM_THREADS=${OMP_NUM_THREADS:-unset}"
  if [ -r /sys/fs/cgroup/cpu.max ]; then
    cat /sys/fs/cgroup/cpu.max
  elif [ -r /sys/fs/cgroup/cpu/cpu.cfs_quota_us ]; then
    cat /sys/fs/cgroup/cpu/cpu.cfs_quota_us
  else
    echo "cgroup cpu limit: unavailable"
  fi
} | tee "$LOG_FILE"
