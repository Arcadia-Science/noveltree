# Shared default-VPC networking. Read only; Terraform does not manage it.

data "aws_subnet" "worker" {
  for_each = toset(var.worker_subnet_ids)
  id       = each.value
}

data "aws_security_group" "worker" {
  id = var.worker_security_group_id
}

data "aws_ami" "worker" {
  owners = [var.account_id]

  filter {
    name   = "image-id"
    values = [var.worker_ami_id]
  }
}
