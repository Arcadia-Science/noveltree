# Benchmark compute environment and job queue (new).
#
# Same AMI, instance families, network and roles as the live Spot compute
# environment, with a lower vCPU ceiling and cost tags on every instance and
# disk. Send a run here with `--awsqueue noveltree_bench_queue`.

resource "aws_launch_template" "bench" {
  count       = var.bench_enabled ? 1 : 0
  name        = "noveltree-bench-worker"
  description = "NovelTree benchmark workers: cost tags on instances and disks."

  # Batch sets the AMI, instance type, key pair and security groups. At the
  # defaults this template only adds tags. worker_disks.tf can add a root
  # disk size and first-boot user data.
  user_data = local.mime["bench"]

  dynamic "block_device_mappings" {
    for_each = local.bench_set_root_size ? [var.bench_root_volume_gib] : []
    content {
      device_name = "/dev/xvda"
      ebs {
        volume_type           = "gp3"
        volume_size           = block_device_mappings.value
        iops                  = 3000
        throughput            = 125
        encrypted             = false
        delete_on_termination = true
      }
    }
  }

  tag_specifications {
    resource_type = "instance"
    tags          = local.bench_tags
  }

  tag_specifications {
    resource_type = "volume"
    tags          = local.bench_tags
  }

  tags = local.bench_tags

  lifecycle {
    precondition {
      condition     = var.bench_root_volume_gib >= local.bench_ami_root_gib
      error_message = "bench_root_volume_gib is smaller than the AMI's root snapshot (${local.bench_ami_root_gib} GiB). Use bench_worker_ami = \"ecs_al2023\" for a smaller disk."
    }
  }
}

resource "aws_batch_compute_environment" "bench" {
  count        = var.bench_enabled ? 1 : 0
  name         = "noveltree_bench"
  type         = "MANAGED"
  state        = "ENABLED"
  service_role = aws_iam_service_linked_role.batch.arn

  compute_resources {
    type                = "SPOT"
    allocation_strategy = "SPOT_PRICE_CAPACITY_OPTIMIZED"
    min_vcpus           = 0
    max_vcpus           = var.bench_max_vcpus
    instance_type       = local.spot_instance_families
    subnets             = var.worker_subnet_ids
    security_group_ids  = [data.aws_security_group.worker.id]
    ec2_key_pair        = var.worker_key_pair
    instance_role       = aws_iam_instance_profile.ecs_instance.arn

    # Batch copies these to every instance it launches.
    tags = merge(local.bench_tags, { Name = "noveltree-bench-worker" })

    ec2_configuration {
      image_type        = "ECS_AL2023"
      image_id_override = local.bench_ami_id
    }

    launch_template {
      launch_template_id = aws_launch_template.bench[0].id
      version            = aws_launch_template.bench[0].latest_version
    }
  }

  update_policy {
    terminate_jobs_on_update      = false
    job_execution_timeout_minutes = 30
  }

  tags = local.bench_tags

  lifecycle {
    ignore_changes = [compute_resources[0].desired_vcpus]
  }
}

resource "aws_batch_job_queue" "bench" {
  count    = var.bench_enabled ? 1 : 0
  name     = "noveltree_bench_queue"
  state    = "ENABLED"
  priority = 1

  compute_environment_order {
    order               = 1
    compute_environment = aws_batch_compute_environment.bench[0].arn
  }

  tags = local.bench_tags
}

# Cost Explorer only filters on tags that are activated. Project is already
# active; Purpose is not.
resource "aws_ce_cost_allocation_tag" "purpose" {
  count   = var.manage_purpose_cost_tag ? 1 : 0
  tag_key = "Purpose"
  status  = "Active"
}
