#!/usr/bin/env bash
# The last attempt of a primary aligner with --immediate_fallback (ALIGN_FAMILY_REPORTING).
# Runs align_family.sh; if it fails, records why and finishes without an alignment, so the family
# can go to FAMSA without waiting for the rest of its tier. Postprocessing failures (exit 65) and
# killed postprocessing (exit 75) still fail the task, as they do without the setting.
#
# A separate script, because Nextflow's task cache key includes the bin/ scripts a task calls:
# editing align_family.sh would make runs started without the setting align every family again
# when resumed.
#
# Usage: align_family_reporting.sh <aligner name> <attempt> align_family.sh <its arguments...>
set -uo pipefail
aligner=$1 attempt=$2
shift 2
family=$3
work=$PWD
"$@"
status=$?
if (( status == 0 || status == 65 || status == 75 )); then exit "$status"; fi
cd "$work"
rm -rf alignments
mkdir -p alignments/fallback_events
printf '%s\t%s\tfailed after %s attempt(s), exit %s' "$family" "$aligner" "$attempt" "$status" \
    > "alignments/fallback_events/${family}.tsv"
exit 0
