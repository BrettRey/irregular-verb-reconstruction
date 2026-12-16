#!/bin/sh
set -eu
cd "$(dirname "$0")"
for task in split_check identity evidence period citation citation_check
do
  python3 "$task.py" > "$task.txt"
  echo "$task complete"
done
