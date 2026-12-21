# Plan output

`terraform plan` against the live account on 2026-12-21 with Terraform 1.15.8
and hashicorp/aws 6.75.0, all variables at their defaults.

```
Plan: 34 to import, 4 to add, 0 to change, 0 to destroy.
```

With `-var bench_enabled=false -var manage_purpose_cost_tag=false`:

```
Plan: 34 to import, 0 to add, 0 to change, 0 to destroy.
```

## Per resource

| Address | Action |
| --- | --- |
| `aws_batch_compute_environment.bench[0]` | create |
| `aws_batch_compute_environment.ondemand` | import, no change |
| `aws_batch_compute_environment.spot` | import, no change |
| `aws_batch_job_queue.bench[0]` | create |
| `aws_batch_job_queue.ondemand` | import, no change |
| `aws_batch_job_queue.spot` | import, no change |
| `aws_ce_cost_allocation_tag.purpose[0]` | create |
| `aws_ecr_repository.pipeline["arcadiascience/asteroid_3aae117d-disco_20e10c33"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/bioservices_1.10.0"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/build_reference_chronogram"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/cialign_1.1.0"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/clipkit_2.1.1-seqmagick_0.8.4"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/cogeqc_1.2.1"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/famsa_2.0.0"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/fasttree_2.1.11"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/generax_56f3ed0"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/orthofinder_2.5.4"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/phylo_profiles"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/preprocess_proteomes"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/protein_properties"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/python_3.9"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/select_mcl_inflation_params_08302023"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/witch_1.0.10"]` | import, no change |
| `aws_ecr_repository.pipeline["arcadiascience/zoogle"]` | import, no change |
| `aws_iam_instance_profile.ecs_instance` | import, no change |
| `aws_iam_role.ecs_instance` | import, no change |
| `aws_iam_role_policy.ecs_instance_tower` | import, no change |
| `aws_iam_role_policy_attachment.ecs_instance["arn:aws:iam::aws:policy/AmazonS3FullAccess"]` | import, no change |
| `aws_iam_role_policy_attachment.ecs_instance["arn:aws:iam::aws:policy/service-role/AmazonEC2ContainerServiceforEC2Role"]` | import, no change |
| `aws_iam_service_linked_role.batch` | import, no change |
| `aws_instance.head_node` | import, no change |
| `aws_launch_template.bench[0]` | create |
| `aws_s3_bucket.noveltree` | import, no change |
| `aws_s3_bucket_ownership_controls.noveltree` | import, no change |
| `aws_s3_bucket_public_access_block.noveltree` | import, no change |
| `aws_s3_bucket_server_side_encryption_configuration.noveltree` | import, no change |
| `aws_s3_bucket_versioning.noveltree` | import, no change |
| `aws_security_group.head_node` | import, no change |

## New resources

| Resource | Key settings |
| --- | --- |
| `noveltree_bench` compute environment | Spot, SPOT_PRICE_CAPACITY_OPTIMIZED, 0–710 vCPU, same 13 instance families, AMI, subnets, security group and instance role as `noveltree_weeping_willow`; instance tags Project=noveltree, Purpose=benchmark, Name=noveltree-bench-worker |
| `noveltree_bench_queue` job queue | Priority 1, only `noveltree_bench` |
| `noveltree-bench-worker` launch template | Tag specifications only (instance and volume: Project, Purpose) |
| Cost allocation tag `Purpose` | Active |
