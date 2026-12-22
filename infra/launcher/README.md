# Launcher: runs that do not need a laptop

`noveltree-run` starts the Nextflow driver as an AWS Batch job instead of on a
laptop or the head node. Once launched, a run keeps going when the person who
started it closes their laptop. A driver that dies can be replaced, and it
picks up from Nextflow's resume cache in S3.

Nothing here has been run against AWS yet. The Terraform is off by default
and the image has not been built.

## Pieces

| File | What it is |
| --- | --- |
| `noveltree-run` | The CLI: `launch`, `status`, `recover`, `cancel`. Python 3.9+, AWS CLI v2, no other packages. |
| `driver-entrypoint.sh` | Runs inside the driver job: fetches the run's parameters, runs Nextflow, saves the log and exit code. |
| `Dockerfile` | Driver image: Amazon Corretto 17, Nextflow 25.10.4 (checksum checked), AWS CLI v2, git. |
| `test_noveltree_run.py` | Unit tests for the CLI's decisions, with AWS replaced by an in-memory fake. |
| `../aws/launcher.tf` | Batch job definition `noveltree-driver` and job role `noveltree-driver-job` (`launcher_enabled`), and an optional small On-Demand queue for drivers (`launcher_driver_ce_enabled`). |

## Where a run lives

```
s3://arcadia-noveltree/runs/<run-id>/
  work/      Nextflow work directory
  results/   --outdir
  cache/     Nextflow resume cache (NXF_CLOUDCACHE_PATH)
  record/    launch.json, params.yaml, recover-<n>.json, cancel.json,
             driver/<batch-job-id>/{nextflow.log,exit-code}
```

The run ID is also the `RunId` tag on every task job. The entrypoint passes it
as `--cost_run_id`, which `conf/arcadia.config` puts in `resourceLabels`. The
driver job itself carries `RunId` and `Role=driver`, and is named
`nt-driver-<run-id>`.

## Commands

```bash
infra/launcher/noveltree-run launch --run-id six-species-2026-12-22 \
  --revision v2.1.0 --params-file my-params.yaml
infra/launcher/noveltree-run status  --run-id six-species-2026-12-22
infra/launcher/noveltree-run recover --run-id six-species-2026-12-22
infra/launcher/noveltree-run cancel  --run-id six-species-2026-12-22
```

`launch` options: `--queue` (default `noveltree_weeping_willow_ondemand`, or
`NOVELTREE_DRIVER_QUEUE`), `--profile` (default `arcadia`), `--pipeline`
(default `Arcadia-Science/noveltree`). Paths inside the parameters file must be
S3 paths. `--outdir`, `-work-dir` and `--cost_run_id` are set from the run ID
and override the file.

A refused command prints `refused: <reason>`, exits with code 3 and changes
nothing.

## Rules the CLI enforces

- **One run per run ID.** `launch` refuses if a driver for the run ID is
  SUBMITTED, PENDING, RUNNABLE, STARTING or RUNNING. It then claims the ID by
  writing `record/launch.json` with an S3 conditional write (`If-None-Match:
  *`), which only one caller can win, even two clicks in the same second. A
  run ID that was launched before is refused for good; use `recover`.
- **Recover only a stopped driver.** `recover` refuses while any driver for
  the run is in an active state, and refuses if the last one succeeded. If
  Batch has no record of any driver, it waits until 10 minutes after the
  launch, so a just-submitted job is never mistaken for a dead one. Each
  recovery claims `record/recover-<n>.json` the same way as `launch`, so two
  recovers at once start one driver.
- **Resume, same place.** The new driver uses the same work, results and cache
  folders and runs `nextflow run ... -resume <session-id>`. The session ID is
  read from the one session folder under `cache/`. With no session yet it
  starts without `-resume`; with several it asks for `--session-id`.
- **Cancel reaches every job.** `cancel` asks you to type the run ID (or pass
  `--yes`), terminates the driver, waits up to 10 minutes for it to stop, then
  terminates every job tagged with the run ID that is not finished. The tag
  index (Resource Groups Tagging API) can lag behind new jobs, so it repeats
  until a pass finds nothing (at most 3 passes, 30 s apart).

`status` shows the latest driver's state, how many drivers the run has had,
and task jobs by state. Batch keeps finished jobs for about 7 days, so after
that the counts shrink; the `record/` folder stays.

## Before first use (a person, after review)

1. Build and push the image:

   ```bash
   docker build --platform linux/amd64 -t noveltree-driver:25.10.4 infra/launcher
   # create ECR repository arcadiascience/noveltree-driver, then tag and push
   ```

2. Apply the Terraform:

   ```bash
   cd infra/aws
   terraform apply -var launcher_enabled=true -var launcher_driver_ce_enabled=true
   ```

3. Use an AWS CLI v2 recent enough that `aws s3api put-object help` lists
   `--if-none-match`. The person launching needs `batch:SubmitJob`,
   `ListJobs`, `DescribeJobs`, `TerminateJob`, `tag:GetResources`, and read
   and write on `s3://arcadia-noveltree/runs/`.

### Which queue for the driver

The driver needs about 4 vCPU and 15 GiB. The On-Demand queue
`noveltree_weeping_willow_ondemand` only has r6a/r6i 16xlarge and larger, so a
driver alone there starts a 64-vCPU instance ($4.03/h for r6a.16xlarge, more
than the $2.69/h head node). `launcher_driver_ce_enabled` adds
`noveltree_driver_queue` with m6a/m6i xlarge–2xlarge On-Demand hosts ($0.20 to
$0.45/h). Pass `--queue noveltree_driver_queue` or set
`NOVELTREE_DRIVER_QUEUE` to use it. Drivers should not run on Spot: a reclaimed
driver stops the whole run.

## Recovery drill

Run on the tiny or six-species benchmark set, with a fresh run ID each time.
Write the result of each step in the run's notes.

1. **Duplicate launch gives one run.** Start the same `launch` twice at once
   (two terminals). One prints `launched`; the other prints `refused` and
   exits 3. `status` shows `attempt 1` and one driver job.
2. **Closed laptop, run continues.** Launch, then shut the laptop for at
   least 30 minutes. Reopen and run `status`: the driver is still RUNNING and
   the task counts have moved.
3. **Crashed driver is replaced only after it is confirmed stopped.**
   - While the driver runs, `recover` is refused.
   - Stop only the driver: `aws batch terminate-job --job-id <driver> --reason drill`.
     Until Batch shows it FAILED, `recover` is still refused.
   - Then `recover` starts a new driver. Its log
     (`record/driver/<job>/nextflow.log`) shows `-resume <session-id>` and
     cached tasks.
   - A second `recover` while the new driver runs is refused.
   - Confirm here that Nextflow 25.10.4 accepts `-resume <session-id>` in a
     fresh container with only the S3 cache. This could not be tested
     without running a job.
4. **Cancel reaches every job.** Run `cancel`. Afterwards `status` shows the
   driver FAILED and no task job in SUBMITTED, PENDING, RUNNABLE, STARTING or
   RUNNING. Check the Batch console for the task queue too.

## Tests

```bash
python -m pytest infra/launcher
```

The tests cover the rules above with AWS replaced by an in-memory fake: every
active driver state blocks `launch` and `recover`; a lost S3 claim starts
nothing; recovery reuses the run's folders and session; `cancel` stops the
driver before tasks, skips finished and other runs' jobs, and catches jobs
the tag index shows late. A few tests check how the AWS CLI calls are built.

## Rolling back

Nothing changes for runs launched the usual way. To remove the launcher:
`terraform apply` with `launcher_enabled=false` and
`launcher_driver_ce_enabled=false` (no drivers may be running). The `runs/`
folders in S3 stay.
