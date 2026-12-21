# Roles used by the NovelTree compute environments. The pipeline sets no Batch
# job role, so task containers use the instance role's credentials.
#
# ecsInstanceRole is shared with other compute environments in the account
# (an ElasticBLAST one at least). Changes here affect them too.

resource "aws_iam_service_linked_role" "batch" {
  aws_service_name = "batch.amazonaws.com"

  lifecycle {
    prevent_destroy = true
  }
}

resource "aws_iam_role" "ecs_instance" {
  name = "ecsInstanceRole"
  assume_role_policy = jsonencode({
    Version = "2012-10-17"
    Statement = [{
      Effect    = "Allow"
      Principal = { Service = "ec2.amazonaws.com" }
      Action    = "sts:AssumeRole"
    }]
  })

  lifecycle {
    prevent_destroy = true
  }
}

resource "aws_iam_instance_profile" "ecs_instance" {
  name = "ecsInstanceRole"
  role = aws_iam_role.ecs_instance.name

  lifecycle {
    prevent_destroy = true
  }
}

locals {
  ecs_instance_managed_policies = toset([
    "arn:aws:iam::aws:policy/service-role/AmazonEC2ContainerServiceforEC2Role",
    "arn:aws:iam::aws:policy/AmazonS3FullAccess",
  ])
}

resource "aws_iam_role_policy_attachment" "ecs_instance" {
  for_each   = local.ecs_instance_managed_policies
  role       = aws_iam_role.ecs_instance.name
  policy_arn = each.value
}

# Inline policy as found. It serves Seqera Tower compute environments, not
# NovelTree, but it lives on the shared role so it is described here.
resource "aws_iam_role_policy" "ecs_instance_tower" {
  name = "IAMandSecretsManagerRWAccess"
  role = aws_iam_role.ecs_instance.name
  policy = jsonencode({
    Version = "2012-10-17"
    Statement = [
      {
        Sid      = "VisualEditor1"
        Effect   = "Allow"
        Action   = "secretsmanager:GetSecretValue"
        Resource = "arn:aws:secretsmanager:*:*:secret:tower-*"
      },
      {
        Sid      = "VisualEditor2"
        Effect   = "Allow"
        Action   = "secretsmanager:ListSecrets"
        Resource = "*"
      },
      {
        Effect   = "Allow"
        Action   = ["iam:GetRole", "iam:PassRole"]
        Resource = "arn:aws:iam::${var.account_id}:role/ecsTaskExecutionRole"
      },
    ]
  })
}
