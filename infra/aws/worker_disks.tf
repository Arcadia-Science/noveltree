# Smaller worker disks and NVMe scratch, for the benchmark compute
# environments only. At the defaults nothing here changes: the benchmark
# workers keep the weeping_willow AMI and its 1,000-GiB root disk, and the
# NVMe compute environment is not created. See worker-disks.md.

data "aws_ami" "stock_ecs" {
  count  = var.bench_worker_ami == "ecs_al2023" || var.bench_nvme_enabled ? 1 : 0
  owners = ["amazon"]

  filter {
    name   = "image-id"
    values = [var.stock_ecs_ami_id]
  }
}

locals {
  worker_ami_root_gib = one([
    for b in data.aws_ami.worker.block_device_mappings : b.ebs.volume_size
    if b.device_name == data.aws_ami.worker.root_device_name
  ])
  stock_ecs_ami_root_gib = length(data.aws_ami.stock_ecs) == 0 ? null : one([
    for b in data.aws_ami.stock_ecs[0].block_device_mappings : b.ebs.volume_size
    if b.device_name == data.aws_ami.stock_ecs[0].root_device_name
  ])

  bench_on_stock_ami  = var.bench_worker_ami == "ecs_al2023"
  bench_ami_id        = local.bench_on_stock_ami ? var.stock_ecs_ami_id : var.worker_ami_id
  bench_ami_root_gib  = local.bench_on_stock_ami ? local.stock_ecs_ami_root_gib : local.worker_ami_root_gib
  bench_set_root_size = local.bench_on_stock_ami || var.bench_root_volume_gib != local.worker_ami_root_gib

  # Batch only accepts MIME multi-part user data.
  user_data_parts = {
    aws_cli = { type = "text/x-shellscript", body = file("${path.module}/userdata/install-aws-cli.sh") }
    nvme    = { type = "text/cloud-boothook", body = file("${path.module}/userdata/nvme-docker-root.sh") }
  }
  mime_boundary = "==NOVELTREE=="
  mime = { for name, parts in {
    bench = local.bench_on_stock_ami ? ["aws_cli"] : []
    nvme  = ["nvme", "aws_cli"]
    } : name => length(parts) == 0 ? null : base64encode(join("", concat(
      ["MIME-Version: 1.0\nContent-Type: multipart/mixed; boundary=\"${local.mime_boundary}\"\n\n"],
      [for p in parts : "--${local.mime_boundary}\nContent-Type: ${local.user_data_parts[p].type}; charset=\"us-ascii\"\n\n${local.user_data_parts[p].body}\n"],
      ["--${local.mime_boundary}--\n"],
  ))) }

  # Instance-store families offered in us-west-1 (c6id and r6id are not),
  # 2xlarge and up so every worker has at least 200 GB of NVMe.
  nvme_instance_types = [
    "c5d.2xlarge", "c5d.4xlarge", "c5d.9xlarge", "c5d.12xlarge", "c5d.18xlarge", "c5d.24xlarge",
    "m5d.2xlarge", "m5d.4xlarge", "m5d.8xlarge", "m5d.12xlarge", "m5d.16xlarge", "m5d.24xlarge",
    "m5ad.2xlarge", "m5ad.4xlarge", "m5ad.8xlarge", "m5ad.12xlarge", "m5ad.16xlarge", "m5ad.24xlarge",
    "m6id.2xlarge", "m6id.4xlarge", "m6id.8xlarge", "m6id.12xlarge", "m6id.16xlarge", "m6id.24xlarge", "m6id.32xlarge",
    "r5d.2xlarge", "r5d.4xlarge", "r5d.8xlarge", "r5d.12xlarge", "r5d.16xlarge", "r5d.24xlarge",
    "r5ad.2xlarge", "r5ad.4xlarge", "r5ad.8xlarge", "r5ad.12xlarge", "r5ad.16xlarge", "r5ad.24xlarge",
  ]

  bench_nvme_tags = {
    Project = "noveltree"
    Purpose = "benchmark-nvme"
  }
}

resource "aws_launch_template" "bench_nvme" {
  count       = var.bench_nvme_enabled ? 1 : 0
  name        = "noveltree-bench-nvme-worker"
  description = "NovelTree benchmark workers: Docker and task scratch on instance-store NVMe."
  user_data   = local.mime["nvme"]

  # The root disk only holds the OS and the AWS CLI.
  block_device_mappings {
    device_name = "/dev/xvda"
    ebs {
      volume_type           = "gp3"
      volume_size           = local.stock_ecs_ami_root_gib
      iops                  = 3000
      throughput            = 125
      encrypted             = false
      delete_on_termination = true
    }
  }

  tag_specifications {
    resource_type = "instance"
    tags          = local.bench_nvme_tags
  }

  tag_specifications {
    resource_type = "volume"
    tags          = local.bench_nvme_tags
  }

  tags = local.bench_nvme_tags
}

resource "aws_batch_compute_environment" "bench_nvme" {
  count        = var.bench_nvme_enabled ? 1 : 0
  name         = "noveltree_bench_nvme"
  type         = "MANAGED"
  state        = "ENABLED"
  service_role = aws_iam_service_linked_role.batch.arn

  compute_resources {
    type                = "SPOT"
    allocation_strategy = "SPOT_PRICE_CAPACITY_OPTIMIZED"
    min_vcpus           = 0
    max_vcpus           = var.bench_nvme_max_vcpus
    instance_type       = local.nvme_instance_types
    subnets             = var.worker_subnet_ids
    security_group_ids  = [data.aws_security_group.worker.id]
    ec2_key_pair        = var.worker_key_pair
    instance_role       = aws_iam_instance_profile.ecs_instance.arn
    tags                = merge(local.bench_nvme_tags, { Name = "noveltree-bench-nvme-worker" })

    ec2_configuration {
      image_type        = "ECS_AL2023"
      image_id_override = var.stock_ecs_ami_id
    }

    launch_template {
      launch_template_id = aws_launch_template.bench_nvme[0].id
      version            = aws_launch_template.bench_nvme[0].latest_version
    }
  }

  update_policy {
    terminate_jobs_on_update      = false
    job_execution_timeout_minutes = 30
  }

  tags = local.bench_nvme_tags

  lifecycle {
    ignore_changes = [compute_resources[0].desired_vcpus]
  }
}

# Jobs too large for every NVMe type (above 128 vCPU or 768 GiB, such as
# OrthoFinder at 192 vCPU) fall through to the plain benchmark compute
# environment.
resource "aws_batch_job_queue" "bench_nvme" {
  count    = var.bench_nvme_enabled ? 1 : 0
  name     = "noveltree_bench_nvme_queue"
  state    = "ENABLED"
  priority = 1

  compute_environment_order {
    order               = 1
    compute_environment = aws_batch_compute_environment.bench_nvme[0].arn
  }

  dynamic "compute_environment_order" {
    for_each = var.bench_enabled ? [aws_batch_compute_environment.bench[0].arn] : []
    content {
      order               = 2
      compute_environment = compute_environment_order.value
    }
  }

  tags = local.bench_nvme_tags
}
