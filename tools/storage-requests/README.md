# Storage requests

`storage_requests.py` estimates how many S3 requests a NovelTree run on AWS Batch
makes, by step: what each task does to fetch its inputs and save its outputs, and
what the control computer (the machine running Nextflow) does to set up tasks, read
their results and publish files. It also prices them and counts the AWS CLI
processes the tasks start, because each one looks up credentials from the instance
metadata service.

```bash
python3 tools/storage-requests/storage_requests.py TRACE \
    --listing results.ls --wrappers samples/ --bin-objects 52 --report requests.md
```

Python 3.9 or newer, no other packages. Inputs:

- `TRACE`: the run's trace (`pipeline_info/execution_trace_*.txt`). While a run is
  still going, its `nextflow.log` works too; submitted and resubmitted tasks then
  count as run.
- `--listing`: `aws s3 ls --recursive s3://.../results/ > results.ls`. Nextflow
  publishes in the background and can still be copying files after the last task
  ends; `nextflow.log` then says `Waiting for file transfers to complete (N files)`.
  Files not yet copied are missing from the listing, and from the estimate.
- `--wrappers`: a folder with one or more task wrappers per process,
  `<name>.command.run` copied from a task's work folder, each optionally with
  `<name>.ls`, from `aws s3 ls --recursive` of that work folder. Processes with no
  sample get a small default and are named in the report.
- `--bin-objects`: objects in the run's uploaded `bin` folder
  (`work/tmp/*/*/bin`). Default: the files in this repository's `bin/`.

To collect the inputs for a run (a few hundred small requests; the results listing is
the large one, about one LIST per 1,000 files):

```bash
run=s3://arcadia-noveltree/bench/runs/<run>
aws s3 ls --recursive "$run/results/" > results.ls
aws s3 cp "$run/results/pipeline_info/execution_trace_<time>.txt" trace.txt
mkdir samples
# The first three finished tasks of each process (-profile bench adds the workdir column).
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["status"] == "COMPLETED" && n[$col["process"]]++ < 3 { print $col["process"] "\t" $col["workdir"] }' trace.txt |
while IFS=$'\t' read -r process dir; do
    name=samples/${process##*:}_$(basename "$dir")
    aws s3 cp --quiet "$dir/.command.run" "$name.command.run"
    aws s3 ls --recursive "$dir/" > "$name.ls"
done
```

S3 does not report requests per prefix unless request metrics or server access
logging are turned on for the bucket, so the requests themselves are estimated.
What is counted: tasks per process and status, published files and bytes, files
staged and output patterns per task (from the wrappers) and objects written per task
(from the work folder listings).

## Request pattern behind each step

From the wrapper Nextflow 25.10.4 (nf-amazon 3.4.4) writes for AWS Batch and from
its S3 file system:

| Step | Requests |
| --- | --- |
| Job command | `aws s3 cp .command.run -` (HEAD, GET) and the `.command.log` upload (PUT) |
| Start marker | `.command.begin` (PUT) |
| `bin` scripts | `aws s3 cp --recursive` of the uploaded `bin` folder: LIST, then a GET per file, in every task |
| Input staging | Per file, `.command.sh` and `.command.run` included: `aws s3 ls` to check for a folder (LIST), then `aws s3 cp` (HEAD, GET) |
| Outputs | `aws s3 cp` per file (PUT); files over 8 MiB use a multipart upload, not counted |
| Control files | `.command.out`, `.command.err`, `.command.trace`, `.command.env` (processes with `env` outputs) and `.exitcode` (PUT each) |
| Task setup | Does the work folder exist (LIST), folder marker, `.command.sh`, `.command.run` (PUT) |
| Completion checks | `.exitcode`, `.command.trace`, `.command.env` (GET each) and a LIST per declared output |
| storeDir checks | Before a storeDir task runs: the folder (LIST) and each output (LIST); an upper bound |
| publishDir copies | Per file: is the source a folder (LIST), does the target exist (LIST), then a copy (HEAD, COPY) |
| publishDir folder markers | Each task writes an empty marker for every folder it publishes into (PUT); estimated as one per family and folder |

Tasks with a `storeDir` upload their outputs straight to the results folder, so the
report counts those files as task uploads, not as copies.

## Ways of moving task files

The report compares three ways to move a task's files. Only the task side changes;
the control computer's requests stay the same.

- Today: Nextflow's helpers, two AWS CLI processes and three requests per staged file.
- `--aws_transfer_helpers`: one AWS CLI process and two requests (HEAD, GET) per
  staged file. See `docs/usage.md`.
- One transfer process per task: a projection of a client that moves all of a task's
  files in one process, with one GET per staged file. Not built.

Seqera Fusion is not modelled: it replaces the task side with its own client, whose
request pattern is not published.

## Prices

`--tier1-price` (default $0.0055 per 1,000 PUT, COPY and LIST requests) and
`--tier2-price` (default $0.00044 per 1,000 GET and HEAD requests) are the S3 Standard
prices in us-west-1 on 2026-12-21.
