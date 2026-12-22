#!/bin/bash
# Runs the Nextflow driver for one NovelTree run inside an AWS Batch job.
# noveltree-run sets the environment:
#   RUN_ID, RUN_PREFIX (s3://.../runs/<run-id>), REVISION, MODE (launch|recover),
#   SESSION_ID (recover only, may be empty), PIPELINE, PROFILE.
set -euo pipefail

: "${RUN_ID:?}" "${RUN_PREFIX:?}" "${REVISION:?}"
MODE=${MODE:-launch}
PIPELINE=${PIPELINE:-Arcadia-Science/noveltree}
PROFILE=${PROFILE:-arcadia}
SESSION_ID=${SESSION_ID:-}
job=${AWS_BATCH_JOB_ID:-local}

cd "$(mktemp -d)"
aws s3 cp --only-show-errors "$RUN_PREFIX/record/params.yaml" params.yaml

# Keep Nextflow's resume cache in S3 so a new driver on another host can
# pick up where this one stopped.
export NXF_CLOUDCACHE_PATH="$RUN_PREFIX/cache"
# conf/arcadia.config reads this for the RunId label on every task job.
export NOVELTREE_RUN_ID="$RUN_ID"

resume=()
if [ "$MODE" = recover ] && [ -n "$SESSION_ID" ]; then
  resume=(-resume "$SESSION_ID")
fi

status=0
nextflow -log nextflow.log run "$PIPELINE" -r "$REVISION" -profile "$PROFILE" \
  -params-file params.yaml \
  -work-dir "$RUN_PREFIX/work" \
  --outdir "$RUN_PREFIX/results" \
  --cost_run_id "$RUN_ID" \
  "${resume[@]}" || status=$?

# Keep the driver's record whatever happened.
dest="$RUN_PREFIX/record/driver/$job"
aws s3 cp --only-show-errors nextflow.log "$dest/nextflow.log" || true
echo "$status" | aws s3 cp --only-show-errors - "$dest/exit-code" || true
exit "$status"
