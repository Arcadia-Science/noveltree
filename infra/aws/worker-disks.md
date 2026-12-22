# Worker disks

Every NovelTree worker boots with a 1,000-GiB gp3 root disk. That disk holds
Docker images and, inside each task's container, the task's staged inputs,
outputs and temporary files. This page sizes a smaller disk, describes an
NVMe-scratch variant, and says how to test both on the benchmark queue. Both
are off by default and apply only to benchmark compute environments.

## Summary

- The 1,000 GiB comes from the worker AMI's own snapshot, not from a launch
  template. A disk smaller than the snapshot cannot be made from it, so the
  smaller disk uses the stock ECS Amazon Linux 2023 AMI (30-GiB snapshot) and
  installs the AWS CLI at first boot, at the same path as today.
- In the six-species run the largest per-task I/O was 1.35 GiB (DIAMOND). The
  worst case per worker, counting every pipeline image and the largest
  giant-family Zoogle inputs, is about 54 GiB.
- 200 GiB gives about 3.7 times that. gp3 speed (3,000 IOPS, 125 MiB/s) does
  not depend on size, so nothing gets slower.
- A 1,000-GiB disk costs $0.13 per instance-hour. That is 3.8 times the Spot
  price of a c5.large and 45% of a c5.4xlarge. At 200 GiB it is $0.026.

## Evidence

### Per-task I/O in the six-species run

Sources, all from `s3://arcadia-noveltree/runs/six-euk-full-20261204T184144Z/`:

- `validated-checkpoints-v2/pipeline_info/execution_report_*.html`: per-process
  distributions of `rchar` and `wchar` (the report's "reads" and "writes";
  checked against the one report that still embeds its per-task table, 5,365
  tasks). The two later reports cover more than 10,000 tasks, so Nextflow
  left their per-task tables out.
- `reports/trace.tsv`: the early stages (preprocessing, DIAMOND, OrthoFinder
  prep), with `read_bytes` and `write_bytes`.

`rchar` and `wchar` count every byte a task read or wrote, including re-reads
and files it later deleted, so they are an upper bound on the scratch a task
needs.

| Process | Largest read | Largest write | Largest read + write |
| --- | --- | --- | --- |
| DIAMOND_BLASTP (16 vCPU) | – | 1.35 GiB (`write_bytes`) | 1.35 GiB |
| ORTHOFINDER_PREP_ALL | – | 0.38 GiB (`write_bytes`) | 0.38 GiB |
| NT_MAGUS_EMMA | 0.126 GiB | 0.042 GiB | 0.17 GiB |
| PREPROCESS_PROTEOME | – | 0.07 GiB (`write_bytes`) | 0.07 GiB |
| ASTRAL_PRO3 | 0.053 GiB | 0.009 GiB | 0.06 GiB |
| MAFFT_TIER1 | 0.035 GiB | 0.018 GiB | 0.05 GiB |
| FAMSA_FALLBACK | 0.026 GiB | 0.012 GiB | 0.04 GiB |
| DATE_GENE_FAMILY_TREES | 0.038 GiB | < 0.001 GiB | 0.04 GiB |
| RECONCILE_FAMILY | 0.024 GiB | 0.004 GiB | 0.03 GiB |
| ZOOGLE_ANALYSIS | 0.023 GiB | 0.001 GiB | 0.02 GiB |
| 10 other processes | | | < 0.04 GiB each |

The largest six-species family has 329 proteins (`orthofinder/og_fasta_metadata.tsv`;
7,719 families with sequences). Stages that were cached in these reports, such
as OrthoFinder MCL and SpeciesRax, have no I/O numbers here. MCL reads the
BLAST bundles, which total 0.08 GiB for this run.

### Larger families

The giant-families benchmark set runs Zoogle on families of 4,187, 6,314 and
9,348 proteins. Their pinned inputs (`bench/giant-families/manifest.tsv`) are
0.76, 1.72 and 3.77 GiB, almost all of it the paralogs table, which grows with
the square of family size. Counting output as large as input, the largest
Zoogle task needs about 7.6 GiB of scratch.

### Docker images

The pipeline uses 16 images from the account's ECR (5.36 GiB compressed, from
`ecr describe-images`), 4 from Docker Hub (1.07 GiB compressed) and 5 small
BioContainers images from quay.io (not measured; about 1.5 GiB allowed). That
is about 8 GiB compressed, or 16–24 GiB unpacked. A worker only holds the
images of tasks that ran on it, and ECS deletes unused images after 10 minutes
(Batch's settings in the worker user data).

### Tasks per worker

From CloudTrail, Batch launched 330 Spot workers for `noveltree_weeping_willow`
between 2026-12-04 and 2026-12-10:

| vCPU per worker | 2 | 4 | 8 | 16 | 32–36 | 48 | 64 | 96 | 128 | 192 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Workers | 10 | 17 | 11 | 33 | 10 | 47 | 52 | 90 | 28 | 32 |

Most workers are large. On a 192-vCPU worker the densest packings are 192
one-vCPU tasks, 96 two-vCPU tasks or 12 DIAMOND tasks (16 vCPU each).

### Budget for one worker

| Item | Worst case |
| --- | --- |
| Operating system, ECS agent, AWS CLI | 6 GiB |
| Every pipeline image, unpacked | 25 GiB |
| Task scratch, six-species: 12 DIAMOND tasks × 1.35 GiB (192 one-vCPU tasks × 0.03 GiB or 96 MAFFT tasks × 0.05 GiB is less) | 16 GiB |
| Task scratch, giant families: all 3 Zoogle tasks on one worker × 7.6 GiB | 23 GiB |
| **Total (larger of the two scratch cases)** | **54 GiB** |

ECS removes a finished task's container 2 minutes after it stops, so scratch
does not pile up across tasks. 200 GiB leaves 146 GiB, or 3.7 times the worst
case, for what these numbers miss.

Not covered: 200-species production runs. Families above 10,000 proteins
would have Zoogle inputs of roughly 17 GiB (20,000 proteins) to 39 GiB (30,000
proteins) if the paralogs table keeps growing with the square of size. That is
why production keeps its 1,000-GiB disk until benchmark runs show real use.

## Cost

gp3 is $0.096 per GiB-month in us-west-1 (AWS Pricing API).

| Root disk | $/instance-hour |
| --- | --- |
| 1,000 GiB (today) | 0.1315 |
| 200 GiB | 0.0263 |
| 30 GiB (NVMe variant; scratch on instance store) | 0.0039 |

Spot prices on 2026-12-21 (us-west-1b/c): c5.large $0.035/h, c5.4xlarge
$0.28–0.30/h, c5a.24xlarge $1.32–1.44/h, c6a.48xlarge $2.61–2.93/h,
c5d.4xlarge $0.34–0.38/h.

Over the last 30 days the account ran 3,150 Spot instance-hours in us-west-1
for $1,346 (Cost Explorer, all projects). If all of those were NovelTree
workers, their 1,000-GiB disks cost about $414, and 200-GiB disks would have
cost $83.

## Switches

All in `variables.tf`. The defaults keep today's setup, and the plan at the
defaults is the same as without this change:
`Plan: 34 to import, 4 to add, 0 to change, 0 to destroy.`

| Variable | Default | Effect |
| --- | --- | --- |
| `bench_worker_ami` | `weeping_willow` | `ecs_al2023` puts benchmark workers on the stock ECS AMI (`stock_ecs_ami_id`, pinned) and adds first-boot user data that installs the AWS CLI under `/home/ec2-user/miniconda` (`userdata/install-aws-cli.sh`: Miniforge 24.11.3-0, checksum verified, then `awscli` from conda-forge). |
| `bench_root_volume_gib` | `1000` | Root disk size for benchmark workers. Below the AMI's snapshot size the plan stops with an error. |
| `bench_nvme_enabled` | `false` | Adds compute environment `noveltree_bench_nvme` and queue `noveltree_bench_nvme_queue`. |

### NVMe variant

Workers in the NVMe compute environment use instance-store families offered
in us-west-1: c5d, m5d, m5ad, r5d, r5ad and m6id, 2xlarge and up, so each
has 200–7,600 GB of NVMe (25–59 GB per vCPU). c6id and r6id are not offered
in us-west-1. A cloud-boothook (`userdata/nvme-docker-root.sh`) formats the
NVMe disks (RAID 0 when there are several and `mdadm` is present, otherwise the
first disk) and mounts them at `/var/lib/docker` before Docker starts, so
images and task scratch live there. The root disk is 30 GiB.

No NVMe type has more than 128 vCPU, so the NVMe queue lists the plain
benchmark compute environment second. OrthoFinder (192 vCPU) is expected to run
there. Instances are tagged `Purpose=benchmark-nvme` so their spend can be read
apart from the plain benchmark.

## How to test (on the benchmark queue only)

1. Smaller disk:

   ```bash
   terraform apply -var bench_worker_ami=ecs_al2023 -var bench_root_volume_gib=200
   bench/run_bench.sh six-species -- --awsqueue noveltree_bench_queue
   bench/run_bench.sh giant-families -- --awsqueue noveltree_bench_queue
   ```

2. Check, for each run:
   - the run finishes and the results check against a run on today's disks
     passes (`tools/compare-runs`);
   - no task log contains `No space left on device`;
   - the time from submit to start (`tools/cost-report`) is no more than about
     2 minutes longer than on today's AMI. The first-boot install adds that
     much at most;
   - on one large worker mid-run (SSH with the usual key), `df -h /` shows the
     real peak. Record it here.

3. NVMe:

   ```bash
   terraform apply -var bench_worker_ami=ecs_al2023 -var bench_root_volume_gib=200 \
     -var bench_nvme_enabled=true
   bench/run_bench.sh six-species -- --awsqueue noveltree_bench_nvme_queue
   ```

   On a worker, `findmnt /var/lib/docker` should show `/dev/md0` or an NVMe
   disk. Compare per-stage times with the 200-GiB run, mainly DIAMOND and
   alignment, and check that OrthoFinder ran on the plain benchmark compute
   environment (the `queue` and `hostname` trace columns).

4. Things to confirm on the first worker, because they could not be checked
   without launching one: the ECS agent starts only after the AWS CLI
   install finishes; the boothook runs before Docker starts; and Batch sends
   a job that fits no NVMe type to the second compute environment.

If the 200-GiB run hits a full disk, raise `bench_root_volume_gib` to 300 and
rerun before anything else.

## Rolling back

`terraform apply` with the defaults puts the benchmark workers back on the
weeping_willow AMI with its 1,000-GiB disk and removes the NVMe compute
environment and queue. Batch replaces benchmark workers as their jobs finish
(`terminate_jobs_on_update = false`). The production compute environments are
never touched by these variables.

## Next step for production

After the benchmark runs pass, the cleanest path is a new worker AMI with a
small root and the AWS CLI baked in, so production workers skip the first-boot
install. That AMI build is a separate change.
