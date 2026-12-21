# Adopt the live resources into state without changing them. After a plan
# with these blocks shows "0 to change, 0 to destroy", the code matches AWS.

import {
  to = aws_iam_service_linked_role.batch
  id = "arn:aws:iam::${var.account_id}:role/aws-service-role/batch.amazonaws.com/AWSServiceRoleForBatch"
}

import {
  to = aws_iam_role.ecs_instance
  id = "ecsInstanceRole"
}

import {
  to = aws_iam_instance_profile.ecs_instance
  id = "ecsInstanceRole"
}

import {
  for_each = local.ecs_instance_managed_policies
  to       = aws_iam_role_policy_attachment.ecs_instance[each.key]
  id       = "ecsInstanceRole/${each.key}"
}

import {
  to = aws_iam_role_policy.ecs_instance_tower
  id = "ecsInstanceRole:IAMandSecretsManagerRWAccess"
}

import {
  to = aws_batch_compute_environment.spot
  id = "noveltree_weeping_willow"
}

import {
  to = aws_batch_compute_environment.ondemand
  id = "noveltree_weeping_willow_ondemand_ce"
}

import {
  to = aws_batch_job_queue.spot
  id = "arn:aws:batch:${var.region}:${var.account_id}:job-queue/noveltree_weeping_willow"
}

import {
  to = aws_batch_job_queue.ondemand
  id = "arn:aws:batch:${var.region}:${var.account_id}:job-queue/noveltree_weeping_willow_ondemand"
}

import {
  for_each = local.pipeline_ecr_repositories
  to       = aws_ecr_repository.pipeline[each.value]
  id       = each.value
}

import {
  to = aws_s3_bucket.noveltree
  id = "arcadia-noveltree"
}

import {
  to = aws_s3_bucket_versioning.noveltree
  id = "arcadia-noveltree"
}

import {
  to = aws_s3_bucket_server_side_encryption_configuration.noveltree
  id = "arcadia-noveltree"
}

import {
  to = aws_s3_bucket_public_access_block.noveltree
  id = "arcadia-noveltree"
}

import {
  to = aws_s3_bucket_ownership_controls.noveltree
  id = "arcadia-noveltree"
}

import {
  to = aws_security_group.head_node
  id = var.head_node_security_group_id
}

import {
  to = aws_instance.head_node
  id = var.head_node_instance_id
}
