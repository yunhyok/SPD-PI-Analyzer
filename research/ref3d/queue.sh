#!/usr/bin/env bash
# Runs the command lines of queue.txt one after another (one solver process at a time); stops at a line STOP.
# usage: nohup bash queue.sh > logs/queue.log 2>&1 &     append jobs with: echo "<command>" >> queue.txt
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/pylib" LD_LIBRARY_PATH="$PWD/pylib/lib:$PWD/opt/openems/lib"
idle=0
while [ $idle -lt 360 ]; do
  line="$(head -n 1 queue.txt 2>/dev/null)"
  if [ -z "$line" ]; then sleep 5; idle=$((idle + 1)); continue; fi
  sed -i 1d queue.txt
  [ "$line" = STOP ] && break
  idle=0
  echo "=== $(date -u +%H:%M:%S) START $line"
  timeout 2400 bash -c "$line"
  echo "=== $(date -u +%H:%M:%S) END($?) $line"
done
echo QUEUE_EXIT
