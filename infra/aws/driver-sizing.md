# Driver sizing

The NovelTree head node, `noveltree-headnode`, is an m5.12xlarge (48 vCPU,
192 GiB) that runs the Nextflow driver. It has been running without a stop
since 2026-04-21. This page collects the evidence for a smaller driver and
describes the optional one in `driver.tf`.

## Summary

- Over the last 30 days the head node used under 1 vCPU in 95% of hours.
- The busiest 5 minutes of a typical hour used about 4 vCPU (95th percentile).
- One 17-hour block on 2026-12-08 held 40 of 48 vCPU busy. That looks like a
  job started by hand on the head node, not the Nextflow driver.
- An 8-vCPU, 32-GiB On-Demand driver (m6i.2xlarge) costs $10.75 a day against
  $64.51 for the m5.12xlarge: $53.76 a day less, about $1,630 a month.
- The head node does not publish memory metrics, so the driver's own memory
  was measured during the six-species benchmark (section below): 2.5 to 3 GiB
  most of the time, 5.1 GiB at the busiest point, and well under one core on
  average. An 8-vCPU, 32-GiB driver has room for that.

## CPU on the head node, last 30 days

Source: CloudWatch `AWS/EC2 CPUUtilization` for the head node, 1-hour
periods, 2026-11-21 12:00 UTC to 2026-12-21 12:00 UTC (720 hours). The instance
has basic monitoring, so each hour's Maximum is the highest 5-minute average in
that hour. vCPU = percentage × 48.

| Measure | All 720 hours | Without the 2026-12-08 block (703 hours) |
| --- | --- | --- |
| Median of hourly averages | 1.0% (0.5 vCPU) | 1.0% (0.5 vCPU) |
| 95th percentile of hourly averages | 1.8% (0.9 vCPU) | 1.1% (0.5 vCPU) |
| 99th percentile of hourly averages | 67.9% (32.6 vCPU) | 6.1% (2.9 vCPU) |
| 95th percentile of hourly peaks | 8.7% (4.2 vCPU) | 2.9% (1.4 vCPU) |
| 99th percentile of hourly peaks | 83.3% (40.0 vCPU) | 20.5% (9.9 vCPU) |
| Highest 5-minute average | 85.1% (40.8 vCPU) | 63.9% (30.7 vCPU) |
| Hours with a 5-minute peak above 8 vCPU | 30 | 13 |

The 2026-12-08 block ran from 09:00 to 01:00 Pacific (17 hours) and sat at a
flat 83.3%, which is exactly 40 of 48 vCPU. Nothing else in the 30 days looks
like it. Shorter peaks of 20–64% (10–31 vCPU) appear on 2026-12-04, 12-07,
12-11 and 12-14, each for less than 2 hours. Without a login there is no way to
say what they were: Nextflow start-up, a results check or a script run by hand
would all look like this.

## What else is on the head node

Read from the EC2 API; nobody logged in.

| Item | Value |
| --- | --- |
| Instance | m5.12xlarge, On-Demand, us-west-1c, launched 2025-12-12, last started 2026-04-21 |
| Image | Ubuntu 24.04 (ami-0e6a50b0059fd2cc3, Canonical, 2025-10-22) |
| Disk | One 256-GiB gp3 root volume (3,000 IOPS, 125 MiB/s). No other volumes. |
| Credentials | No instance profile. The driver below has its own role. |
| Tags | `Name=noveltree-headnode` only. No `Project` tag, so its cost does not show under NovelTree in Cost Explorer. |
| Monitoring | Basic (5-minute). No CloudWatch agent, so no memory or disk-use metrics. |
| Stop protection | Termination protection off. Shutdown from inside stops the instance. |

## Cost per day

On-Demand Linux prices in us-west-1 from the AWS Pricing API (effective
2026-12-01). A month is 30.4 days.

| Instance | vCPU | Memory | $/h | $/day | $/month |
| --- | --- | --- | --- | --- | --- |
| m5.12xlarge (today) | 48 | 192 GiB | 2.688 | 64.51 | 1,961 |
| m6i.2xlarge (default here) | 8 | 32 GiB | 0.448 | 10.75 | 327 |
| m6a.2xlarge | 8 | 32 GiB | 0.4032 | 9.68 | 294 |
| m7i.2xlarge | 8 | 32 GiB | 0.4704 | 11.29 | 343 |
| m6i.xlarge | 4 | 16 GiB | 0.224 | 5.38 | 163 |

The 256-GiB gp3 root disk adds $0.81 a day ($0.096 per GiB-month) at either
size. Since 2026-04-21 the m5.12xlarge has cost about $15,700 in compute.

## The optional smaller driver

`driver.tf` and `driver_iam.tf` define it. With `small_driver_enabled = false`
(the default) they create nothing, and the plan is the same as without them:
`Plan: 34 to import, 4 to add, 0 to change, 0 to destroy.` With it on, the plan
adds 5 resources:

- launch template `noveltree-driver`: m6i.2xlarge, the same Ubuntu image and
  key pair as the head node, a 256-GiB encrypted gp3 root, IMDSv2;
- instance `noveltree-driver` from that template, tagged `Project=noveltree`
  and `Purpose=driver`;
- role and instance profile `noveltree-driver`, with the Batch, EC2, ECS and
  CloudWatch Logs calls Nextflow's AWS Batch executor uses, and read/write on
  `arcadia-noveltree` only. No stored keys.

User data installs Java 17, Nextflow 25.10.4, the AWS CLI and git, and caps the
JVM heap at 24 GiB (`NXF_OPTS=-Xms2g -Xmx24g`). The current head node is not
changed or stopped by any of this.

### Trying it

1. `terraform apply -var small_driver_enabled=true` (after review).
2. SSH in, clone the repository, and run a benchmark from there:
   `bench/run_bench.sh six-species -- --awsqueue noveltree_bench_queue`.
3. Compare wall time and the driver's peak memory against the same set run
   from the head node. The results check must pass.
4. Only after a full run succeeds, stop (not terminate) the m5.12xlarge and keep
   it stopped for a week before retiring it.

### Rolling back

`terraform apply -var small_driver_enabled=false` removes the smaller driver,
its template, role and profile. The head node is untouched throughout.

### Risks

- Bursts above 8 vCPU happen for a few hours a month. On the smaller driver
  they run slower; nothing fails. Work like the 2026-12-08 block (40 vCPU for
  17 hours) does not belong on the driver and should go to Batch or to a
  temporary instance.
- The six-species run peaked at 5.1 GiB with 38,658 tasks. The driver keeps
  state per task, so a 200-species run needs more; how much has not been
  measured. If a larger run comes close to the 24-GiB heap, use a 64-GiB size
  (m6i.4xlarge or r6i.2xlarge) instead.

## Driver use during the six-species benchmark

Sampled every 30 seconds with `ps` during the six-species runs of 2026-12-21
(commit 953d6f4). The drivers ran on a laptop (Apple M4 Max, 64 GiB), not on
the head node, so these are the driver's own needs, not the head node's. Memory
does not depend on the host. CPU is in percent of one core (100% is one core
busy) and would be somewhat higher on an m6i's slower cores. There are no
samples while the laptop slept.

| Run | Wall time | Driver peak RSS | Driver CPU, mean | Driver CPU, peak | Tasks |
| --- | --- | --- | --- | --- | --- |
| six-species run 1 | 45 min, stopped by a worker credential failure | 2.53 GiB | 7% | 88% | 1,043 finished |
| six-species run 1, resumed | 6 h 51 min, stopped when the laptop slept | 3.04 GiB | 9% | 109% | 21,434 finished, 1,012 cached |
| six-species run 2 | 6 h 58 min to the last task, then hours copying results | 5.09 GiB (median 2.49 GiB while tasks ran) | 8% while tasks ran, 2% while copying | 236% | 38,658 |

- Java's default heap on the laptop was 16 GiB, a quarter of its memory, so the
  5.09-GiB peak shows what the driver used with room to spare, not a floor.
  The smaller driver sets `-Xmx24g`.
- The peak came during dating and Zoogle, with about 7,700 tasks queued or
  running at once.
- After the last task, run 2's driver spent hours copying results into place
  at about 400 files a minute from the laptop (change 13, #148, has the
  numbers). That work is network-bound, not CPU-bound: 2% CPU on average. A
  driver in us-west-1 should do it much faster.
