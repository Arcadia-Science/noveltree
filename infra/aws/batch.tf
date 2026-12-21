# The two live NovelTree compute environments and job queues, as they are.
# Workers use no launch template: the 1,000-GiB root disk comes from the AMI.

resource "aws_batch_compute_environment" "spot" {
  name         = "noveltree_weeping_willow"
  type         = "MANAGED"
  state        = "ENABLED"
  service_role = aws_iam_service_linked_role.batch.arn

  compute_resources {
    type                = "SPOT"
    allocation_strategy = "SPOT_PRICE_CAPACITY_OPTIMIZED"
    min_vcpus           = 0
    max_vcpus           = 64000
    instance_type       = local.spot_instance_families
    subnets             = var.worker_subnet_ids
    security_group_ids  = [data.aws_security_group.worker.id]
    ec2_key_pair        = var.worker_key_pair
    instance_role       = aws_iam_instance_profile.ecs_instance.arn

    ec2_configuration {
      image_type        = "ECS_AL2023"
      image_id_override = var.worker_ami_id
    }
  }

  update_policy {
    terminate_jobs_on_update      = false
    job_execution_timeout_minutes = 30
  }

  lifecycle {
    prevent_destroy = true
    ignore_changes  = [compute_resources[0].desired_vcpus]
  }
}

resource "aws_batch_compute_environment" "ondemand" {
  name         = "noveltree_weeping_willow_ondemand_ce"
  type         = "MANAGED"
  state        = "ENABLED"
  service_role = aws_iam_service_linked_role.batch.arn

  compute_resources {
    type                = "EC2"
    allocation_strategy = "BEST_FIT_PROGRESSIVE"
    min_vcpus           = 0
    max_vcpus           = 192
    instance_type       = local.ondemand_instance_types
    subnets             = var.worker_subnet_ids
    security_group_ids  = [data.aws_security_group.worker.id]
    ec2_key_pair        = var.worker_key_pair
    instance_role       = aws_iam_instance_profile.ecs_instance.arn

    ec2_configuration {
      image_type        = "ECS_AL2023"
      image_id_override = var.worker_ami_id
    }
  }

  lifecycle {
    prevent_destroy = true
    ignore_changes  = [compute_resources[0].desired_vcpus]
  }
}

resource "aws_batch_job_queue" "spot" {
  name     = "noveltree_weeping_willow"
  state    = "ENABLED"
  priority = 1

  compute_environment_order {
    order               = 1
    compute_environment = aws_batch_compute_environment.spot.arn
  }

  lifecycle {
    prevent_destroy = true
  }
}

resource "aws_batch_job_queue" "ondemand" {
  name     = "noveltree_weeping_willow_ondemand"
  state    = "ENABLED"
  priority = 100

  compute_environment_order {
    order               = 1
    compute_environment = aws_batch_compute_environment.ondemand.arn
  }

  lifecycle {
    prevent_destroy = true
  }
}
