# Permissions a Nextflow driver needs to run the pipeline on AWS Batch, from
# the Nextflow AWS Batch documentation, scoped to the NovelTree bucket. Used by
# the optional smaller driver (driver.tf). Nothing is created unless a switch
# that uses it is on.

data "aws_iam_policy_document" "driver" {
  statement {
    sid = "Batch"
    actions = [
      "batch:CancelJob",
      "batch:DescribeComputeEnvironments",
      "batch:DescribeJobDefinitions",
      "batch:DescribeJobQueues",
      "batch:DescribeJobs",
      "batch:ListJobs",
      "batch:RegisterJobDefinition",
      "batch:SubmitJob",
      "batch:TagResource",
      "batch:TerminateJob",
    ]
    resources = ["*"]
  }

  statement {
    sid = "TaskHosts"
    actions = [
      "ec2:DescribeInstanceAttribute",
      "ec2:DescribeInstanceStatus",
      "ec2:DescribeInstanceTypes",
      "ec2:DescribeInstances",
      "ecs:DescribeContainerInstances",
      "ecs:DescribeTasks",
      "logs:GetLogEvents",
    ]
    resources = ["*"]
  }

  statement {
    sid       = "Bucket"
    actions   = ["s3:ListBucket", "s3:GetBucketLocation"]
    resources = [aws_s3_bucket.noveltree.arn]
  }

  statement {
    sid = "Objects"
    actions = [
      "s3:AbortMultipartUpload",
      "s3:DeleteObject",
      "s3:GetObject",
      "s3:GetObjectTagging",
      "s3:PutObject",
      "s3:PutObjectTagging",
    ]
    resources = ["${aws_s3_bucket.noveltree.arn}/*"]
  }
}

data "aws_iam_policy_document" "ec2_assume" {
  statement {
    actions = ["sts:AssumeRole"]
    principals {
      type        = "Service"
      identifiers = ["ec2.amazonaws.com"]
    }
  }
}

resource "aws_iam_role" "small_driver" {
  count              = var.small_driver_enabled ? 1 : 0
  name               = "noveltree-driver"
  description        = "NovelTree Nextflow driver on EC2."
  assume_role_policy = data.aws_iam_policy_document.ec2_assume.json
  tags               = local.driver_tags
}

resource "aws_iam_role_policy" "small_driver" {
  count  = var.small_driver_enabled ? 1 : 0
  name   = "nextflow-driver"
  role   = aws_iam_role.small_driver[0].name
  policy = data.aws_iam_policy_document.driver.json
}

resource "aws_iam_instance_profile" "small_driver" {
  count = var.small_driver_enabled ? 1 : 0
  name  = "noveltree-driver"
  role  = aws_iam_role.small_driver[0].name
  tags  = local.driver_tags
}
