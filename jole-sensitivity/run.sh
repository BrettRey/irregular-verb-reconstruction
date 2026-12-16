#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for task in independent objections split simulation check_results crosscheck periods
do
  python3 "$task.py" > "$task.txt"
  echo "$task complete"
done
