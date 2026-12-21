#!/usr/bin/env bash
# Launch one benchmark run with a fresh, uniquely named location and a record
# of exactly what ran. See bench/README.md.
#
#   bench/run_bench.sh SET [--dry-run] [-- extra nextflow arguments]
#
# SET is one of: tiny, six-species, medium, giant-families, scaling.
#
# Environment:
#   BENCH_LOCAL_ROOT   local folder for tiny runs and run records (default: ./bench-runs)
#   BENCH_S3_ROOT      S3 prefix for AWS runs (default: s3://arcadia-noveltree/bench/runs)
#   BENCH_ALLOW_DIRTY  set to 1 to allow uncommitted changes (the record marks the run dirty)
#   NXF_VER            Nextflow version (default: 25.10.4, the version CI uses)
set -euo pipefail

usage() { sed -n '2,15p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

[[ $# -ge 1 ]] || usage 1
SET=$1; shift
DRY_RUN=0
EXTRA=()
while [[ $# -gt 0 ]]; do
  case $1 in
    --dry-run) DRY_RUN=1; shift ;;
    -h|--help) usage 0 ;;
    --) shift; EXTRA=("$@"); break ;;
    *) echo "Unknown option: $1 (pass Nextflow options after --)" >&2; exit 1 ;;
  esac
done

for arg in ${EXTRA[@]+"${EXTRA[@]}"}; do
  if [[ $arg == -resume ]]; then
    echo "Benchmarks never resume: every run starts from a fresh work directory." >&2
    exit 1
  fi
done

REPO=$(cd "$(dirname "$0")/.." && pwd)
cd "$REPO"
export NXF_VER=${NXF_VER:-25.10.4}

COMMIT=$(git rev-parse HEAD)
SHORT=$(git rev-parse --short=7 HEAD)
DIRTY=""
if [[ -n $(git status --porcelain --untracked-files=no) ]]; then
  if [[ ${BENCH_ALLOW_DIRTY:-0} != 1 ]]; then
    echo "Uncommitted changes: commit them, or set BENCH_ALLOW_DIRTY=1 to record a dirty run." >&2
    exit 1
  fi
  DIRTY="-dirty"
fi

RUN_ID="${SET}-${SHORT}${DIRTY}-$(date -u +%Y%m%dT%H%M%SZ)-$(printf '%04x' $((RANDOM % 65536)))"
LOCAL_ROOT=${BENCH_LOCAL_ROOT:-$REPO/bench-runs}
S3_ROOT=${BENCH_S3_ROOT:-s3://arcadia-noveltree/bench/runs}
RECORD_DIR="$LOCAL_ROOT/$RUN_ID"

case $SET in
  tiny)
    OUTDIR="$RECORD_DIR/results"; WORKDIR="$RECORD_DIR/work"
    CMD=(nextflow -log "$RECORD_DIR/nextflow.log" run . -profile test,docker,bench --bench_set "$SET") ;;
  six-species|medium)
    python3 bench/snapshot_inputs.py verify "bench/$SET/manifest.tsv"
    # A pinned reference time tree, so no run depends on a live NCBI or TimeTree lookup.
    REFERENCE=$(awk -F'\t' '$1 == "reference_chronogram" {print $2}' "bench/$SET/manifest.tsv")
    OUTDIR="$S3_ROOT/$RUN_ID/results"; WORKDIR="$S3_ROOT/$RUN_ID/work"
    CMD=(nextflow -log "$RECORD_DIR/nextflow.log" run . -profile arcadia,bench --bench_set "$SET"
         --input "bench/$SET/samplesheet.csv" --reference_time_tree "$REFERENCE"
         --cost_dataset "bench-$SET" --cost_run_id "$RUN_ID")
    if [[ $SET == medium ]]; then CMD+=(--ref_species Arabidopsis-thaliana); fi ;;
  giant-families)
    OUTDIR="$S3_ROOT/$RUN_ID/results"; WORKDIR="$S3_ROOT/$RUN_ID/work"
    CMD=(nextflow -log "$RECORD_DIR/nextflow.log" run bench/giant-families/zoogle_only.nf -profile arcadia,bench --bench_set "$SET"
         --families bench/giant-families/families.tsv
         --cost_dataset "bench-$SET" --cost_run_id "$RUN_ID") ;;
  scaling)
    OUTDIR="$S3_ROOT/$RUN_ID/results"; WORKDIR="$S3_ROOT/$RUN_ID/work"
    CMD=(nextflow -log "$RECORD_DIR/nextflow.log" run bench/scaling/submit_load.nf -profile arcadia,bench --bench_set "$SET"
         --cost_dataset "bench-$SET" --cost_run_id "$RUN_ID") ;;
  *) echo "Unknown benchmark set: $SET" >&2; usage 1 ;;
esac
CMD+=(--outdir "$OUTDIR" -work-dir "$WORKDIR")
# Whole-pipeline sets also claim their results folder and write pipeline_info/run_record.json.
case $SET in tiny|six-species|medium) CMD+=(--run_id "$RUN_ID") ;; esac
CMD+=(${EXTRA[@]+"${EXTRA[@]}"})

mkdir -p "$RECORD_DIR"
echo "Run ID:  $RUN_ID"
echo "Results: $OUTDIR"
printf 'Command:'; printf ' %q' "${CMD[@]}"; echo

write_record() {
  python3 - "$RECORD_DIR/record.json" "$@" <<'PY'
import json, sys
path, *pairs = sys.argv[1:]
try:
    with open(path) as handle:
        record = json.load(handle)
except FileNotFoundError:
    record = {}
record.update(dict(zip(pairs[::2], pairs[1::2])))
with open(path, "w") as handle:
    json.dump(record, handle, indent=2, sort_keys=True)
    handle.write("\n")
PY
}

NF_VERSION=$(nextflow -version 2>/dev/null | sed -n 's/.*version \([0-9][^ ]*\).*/\1/p' | head -1 || true)
JAVA_VERSION=$(java -version 2>&1 | head -1 || true)
write_record run_id "$RUN_ID" set "$SET" commit "$COMMIT" dirty "${DIRTY:+true}" \
  branch "$(git rev-parse --abbrev-ref HEAD)" nextflow_version "${NF_VERSION:-$NXF_VER}" \
  java_version "$JAVA_VERSION" outdir "$OUTDIR" workdir "$WORKDIR" \
  command "$(printf '%q ' "${CMD[@]}")" host "$(hostname)" \
  started_utc "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
if [[ -n $DIRTY ]]; then git diff > "$RECORD_DIR/uncommitted.diff"; fi

if [[ $DRY_RUN == 1 ]]; then
  echo "Dry run: not launching. Record written to $RECORD_DIR/record.json"
  exit 0
fi

set +e
"${CMD[@]}"
STATUS=$?
set -e
write_record finished_utc "$(date -u +%Y-%m-%dT%H:%M:%SZ)" exit_status "$STATUS"

if [[ $OUTDIR == s3://* ]]; then
  aws s3 cp "$RECORD_DIR/record.json" "$S3_ROOT/$RUN_ID/record.json" --only-show-errors || true
  aws s3 cp "$RECORD_DIR/nextflow.log" "$S3_ROOT/$RUN_ID/nextflow.log" --only-show-errors || true
fi
echo "Finished with exit status $STATUS. Record: $RECORD_DIR/record.json"
exit $STATUS
