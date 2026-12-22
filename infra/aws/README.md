# NovelTree AWS setup as code

This folder describes the AWS resources NovelTree runs on at Arcadia, in
us-west-1. The code matches what is live today: a plan
imports the existing resources and changes none of them. The only new things
are a benchmark compute environment and job queue.

Nothing here has been applied. Apply only after review, by a person.

## What is described

| Code | Live resource | How |
| --- | --- | --- |
| `batch.tf` | Compute environments `noveltree_weeping_willow` (Spot, 64,000 vCPU) and `noveltree_weeping_willow_ondemand_ce` (r6a/r6i 16xl–48xl, 192 vCPU), and their job queues | Imported |
| `iam.tf` | `ecsInstanceRole` (role, instance profile, 2 managed policies, 1 inline policy) and the Batch service-linked role | Imported |
| `ecr.tf` | The 17 private ECR repositories the pipeline pulls through `docker_registry` | Imported |
| `s3.tf` | Bucket `arcadia-noveltree`: versioning, default encryption, public access block, object ownership. Not objects. | Imported |
| `head_node.tf` | Head node `noveltree-headnode` (m5.12xlarge) and its security group | Imported |
| `network.tf` | Default-VPC subnets, the worker security group, the worker AMI | Read only |
| `bench.tf` | Compute environment `noveltree_bench`, queue `noveltree_bench_queue`, launch template `noveltree-bench-worker`, Purpose cost allocation tag | New |
| `driver.tf`, `driver_iam.tf` | Optional 8-vCPU driver, off by default. See `driver-sizing.md`. | New, switched off |
| `worker_disks.tf`, `userdata/` | Smaller root disk and NVMe scratch for benchmark workers, off by default. See `worker-disks.md`. | New, switched off |
| `launcher.tf` | Batch job definition and role for running the Nextflow driver as a Batch job, and an optional small driver queue, off by default. See `../launcher/README.md`. | New, switched off |

### Not described, and why

- The VPC, subnets and the default security group. They are shared with other
  work in the account, so they are read as data sources only.
- The worker AMI `weeping_willow_batch`. It is read as a
  data source. How it was built is not recorded.
- The launch templates named `Batch-lt-*`. Batch creates and owns them.
- The pipeline's Batch job definitions (`nf-*`). Nextflow creates them per run.
- Other compute environments and queues in the account (Tower, METL and others).

## What reading the account showed

These are facts about the live setup, recorded here so nobody has to look
again. This change does not alter any of them.

- The live compute environments use no launch template. The 1,000-GiB gp3
  root disk comes from the AMI's own snapshot (1,000 GiB). A smaller worker
  disk therefore needs a different AMI, not only a launch template.
- There are no ECR pull-through cache rules. `docker_registry` points at the
  account's private ECR, where images are pushed. Images written as
  `docker.io/...` or `quay.io/...` in the pipeline are pulled from those
  registries directly.
- The pipeline sets no Batch job role. Task containers use `ecsInstanceRole`,
  which other compute environments in the account share.
- Notes on access rules, roles and credentials for these shared resources are
  kept in Arcadia's internal NovelTree notes, not in this public repository.
- The bucket has versioning on and no lifecycle rules, so deleted and
  overwritten work files are kept as old versions indefinitely.
- Cost allocation tag `Project` is active. `Purpose` was not, so it is
  activated here (see below).

## Settings

Values that identify Arcadia's account, network, key pair, worker AMI and head
node have no defaults in `variables.tf`. Copy `example.tfvars` to
`terraform.tfvars` (gitignored) and fill it in from the console or the AWS CLI,
for example `aws ec2 describe-instances --filters Name=tag:Name,Values=noveltree-headnode`.
Set `head_node_ssh_cidr_blocks` to the head node group's current rule, so the
plan shows no change.

## How to plan

You need Terraform 1.6 or later and read access to the account.

```bash
cd infra/aws
export AWS_PROFILE=arcadia
terraform init
terraform plan
```

Expected result (see `PLAN.md`):

```
Plan: 34 to import, 4 to add, 0 to change, 0 to destroy.
```

Any "to change" or "to destroy" means the live setup has drifted from this
code. Stop and find out why before applying. The provider refuses to run
against any account other than `account_id`.

## How to apply (a person, after review)

1. Decide where the state file lives. It stays local and is gitignored. It
   holds resource attributes, not secrets, but keep it off shared drives. Moving
   it to an S3 backend with locking is a separate decision.
2. Run `terraform plan -out=tfplan` and check the summary matches the line
   above.
3. Run `terraform apply tfplan`. This adopts the 34 live resources into state
   without changing them, and creates the 4 new ones.
4. Check the new queue: `aws batch describe-job-queues --job-queues noveltree_bench_queue`.

### Using the benchmark queue

```bash
bench/run_bench.sh six-species -- --awsqueue noveltree_bench_queue
```

The benchmark compute environment has the same AMI, instance families, network
and roles as the live Spot one, and a ceiling of 710 vCPU. Batch tags every
instance with `Project=noveltree`, `Purpose=benchmark` and
`Name=noveltree-bench-worker`; the launch template adds the same cost tags to
each instance's disk. After the first benchmark instance starts, confirm the
disk tags arrived:

```bash
aws ec2 describe-volumes --filters Name=tag:Purpose,Values=benchmark \
  --query 'length(Volumes)'
```

### Reading benchmark spend

In Cost Explorer, filter on tag `Purpose = benchmark`. Tags count only from
the day they are activated, and take up to 24 hours to appear.

The instance tags are fixed per compute environment, so they cannot carry a
run ID. Run one benchmark at a time on the benchmark queue; the spend in that
window is the run's spend. Hourly granularity in Cost Explorer narrows the
window. The pipeline's own `RunId` label is on Batch jobs, not on instances; to
split shared-instance cost by `RunId` the account would need AWS split cost
allocation data for ECS, which is a billing setting outside this change.

## How to roll back

- Remove only the new resources (no jobs may be running on the benchmark queue):

  ```bash
  terraform apply -var bench_enabled=false -var manage_purpose_cost_tag=false
  ```

  The plan for this shows `0 to add`, and after an apply it destroys only the
  benchmark queue, compute environment, launch template and the tag
  activation. Batch needs the queue disabled before deletion; Terraform does
  this in order.

- Stop managing an imported resource without touching it in AWS:
  `terraform state rm '<address>'`.
- Every imported resource has `prevent_destroy`, so `terraform destroy` fails
  instead of deleting live infrastructure. Do not remove those guards.
- Deleting this folder and its state changes nothing in AWS.

## Guards in the code

- `allowed_account_ids` pins the account.
- No provider `default_tags`, which would retag the imported resources.
- `desired_vcpus` is ignored on compute environments, because Batch changes it
  as jobs come and go.
