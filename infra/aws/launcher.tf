# The Nextflow driver as an AWS Batch job, so a run does not depend on a
# laptop or the head node. Off by default (launcher_enabled = false). The
# image comes from infra/launcher/Dockerfile; the CLI is
# infra/launcher/noveltree-run. See infra/launcher/README.md.

locals {
  launcher_tags = {
    Project = "noveltree"
    Purpose = "driver"
  }
}

data "aws_iam_policy_document" "ecs_tasks_assume" {
  statement {
    actions = ["sts:AssumeRole"]
    principals {
      type        = "Service"
      identifiers = ["ecs-tasks.amazonaws.com"]
    }
  }
}

# Same permissions as the EC2 driver (driver_iam.tf).
resource "aws_iam_role" "launcher_job" {
  count              = var.launcher_enabled ? 1 : 0
  name               = "noveltree-driver-job"
  description        = "NovelTree Nextflow driver running as a Batch job."
  assume_role_policy = data.aws_iam_policy_document.ecs_tasks_assume.json
  tags               = local.launcher_tags
}

resource "aws_iam_role_policy" "launcher_job" {
  count  = var.launcher_enabled ? 1 : 0
  name   = "nextflow-driver"
  role   = aws_iam_role.launcher_job[0].name
  policy = data.aws_iam_policy_document.driver.json
}

resource "aws_batch_job_definition" "driver" {
  count                 = var.launcher_enabled ? 1 : 0
  name                  = "noveltree-driver"
  type                  = "container"
  platform_capabilities = ["EC2"]
  propagate_tags        = true

  # One attempt. A driver that dies is replaced on purpose with
  # `noveltree-run recover`, never automatically.
  retry_strategy {
    attempts = 1
  }

  container_properties = jsonencode({
    image      = coalesce(var.launcher_image, "${var.account_id}.dkr.ecr.${var.region}.amazonaws.com/arcadiascience/noveltree-driver:${var.nextflow_version}")
    jobRoleArn = aws_iam_role.launcher_job[0].arn
    resourceRequirements = [
      { type = "VCPU", value = tostring(var.launcher_vcpus) },
      { type = "MEMORY", value = tostring(var.launcher_memory_mib) },
    ]
    environment = [
      { name = "NXF_OPTS", value = "-Xms1g -Xmx12g" },
      { name = "AWS_DEFAULT_REGION", value = var.region },
    ]
  })

  tags = local.launcher_tags
}

# Optional: a small On-Demand compute environment for drivers. Without it,
# a 4-vCPU driver on the r6a/r6i On-Demand queue starts an instance of at
# least 64 vCPU ($4.03/h for r6a.16xlarge) when nothing else is running.
resource "aws_batch_compute_environment" "driver" {
  count        = var.launcher_driver_ce_enabled ? 1 : 0
  name         = "noveltree_driver"
  type         = "MANAGED"
  state        = "ENABLED"
  service_role = aws_iam_service_linked_role.batch.arn

  compute_resources {
    type                = "EC2"
    allocation_strategy = "BEST_FIT_PROGRESSIVE"
    min_vcpus           = 0
    max_vcpus           = 32
    instance_type       = ["m6a.xlarge", "m6a.2xlarge", "m6i.xlarge", "m6i.2xlarge"]
    subnets             = var.worker_subnet_ids
    security_group_ids  = [data.aws_security_group.worker.id]
    ec2_key_pair        = var.worker_key_pair
    instance_role       = aws_iam_instance_profile.ecs_instance.arn
    tags                = merge(local.launcher_tags, { Name = "noveltree-driver-host" })

    # The driver needs nothing from the host, so the stock ECS AMI and its
    # 30-GiB disk are enough.
    ec2_configuration {
      image_type        = "ECS_AL2023"
      image_id_override = var.stock_ecs_ami_id
    }
  }

  tags = local.launcher_tags

  lifecycle {
    ignore_changes = [compute_resources[0].desired_vcpus]
  }
}

resource "aws_batch_job_queue" "driver" {
  count    = var.launcher_driver_ce_enabled ? 1 : 0
  name     = "noveltree_driver_queue"
  state    = "ENABLED"
  priority = 1

  compute_environment_order {
    order               = 1
    compute_environment = aws_batch_compute_environment.driver[0].arn
  }

  tags = local.launcher_tags
}
