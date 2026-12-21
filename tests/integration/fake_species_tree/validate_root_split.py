#!/usr/bin/env bash
# Stand-in for validate_root_split.py: records the check in the QC table.
set -euo pipefail
while (( $# > 0 )); do
    case $1 in --qc-output) qc=$2 ;; esac
    shift 2
done
printf 'root_split_validated\tstand-in\n' >> "$qc"
