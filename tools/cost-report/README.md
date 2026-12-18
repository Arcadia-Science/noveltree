# Cost and time report

`cost_report.py` turns a run's Nextflow trace into the numbers we track for every
change: estimated cost, cost per 1,000 families, time to first and last result,
retries, failures, out-of-memory kills, backup-aligner use, how much of the
reserved CPU and memory was used, and queue wait, for the whole run and per stage.

```bash
python3 tools/cost-report/cost_report.py results/pipeline_info/execution_trace_<time>.txt --report cost.md
python3 tools/cost-report/cost_report.py BASE_TRACE --compare HEAD_TRACE    # before and after
```

Python 3.9 or newer, no other packages. Run benchmarks with `-profile bench`
(or `bench/run_bench.sh`) so the trace has the CPU and memory columns; with
Nextflow's default columns the report still gives times, retries and failures but
cannot price tasks, and says so.

## How cost is estimated

Each task is charged for the CPUs and memory it reserved, for its own measured
run time (`realtime`):

- `--vcpu-hour` (default $0.0165) and `--gb-hour` (default $0.0007) fit the median
  us-west-1 Spot prices of c5, m5 and r5 4xlarge instances on 2026-12-18, the
  instance families of the `noveltree_weeping_willow` compute environment.
  On-demand is about 3.2 times higher.
- `--head-node-hour` (default $2.688, an on-demand m5.12xlarge) is charged for the
  run's wall time.
- Cached tasks cost nothing. Retries and failures are charged and also shown on
  their own.

This prices the work as scheduled. AWS also bills for instances that sit partly
empty and for time spent copying files, which the trace does not show. Pass the
billed cost of a run as `--actual-cost` to get that idle share. Billed cost per run
becomes easy to read once benchmark runs have their own tagged compute
environment.

"Time to first result" is when the stage that finished last first completed a
task; "time to last result" is first submission to last completion.

## Tests

```bash
python3 -m pytest tools/cost-report
```
