# Optional smaller driver: 8 vCPU, 32 GiB, On-Demand. Off by default
# (small_driver_enabled = false). It runs next to the current head node; the
# head node stays as it is until someone retires it by hand. See
# driver-sizing.md for the evidence and the switch-over steps.

locals {
  driver_tags = {
    Project = "noveltree"
    Purpose = "driver"
  }

  # Java 17, a pinned Nextflow, the AWS CLI and git. Nextflow lives in
  # /usr/local/bin. The JVM heap is capped at 24 GiB of the 32 GiB.
  small_driver_user_data = <<-EOT
    #!/bin/bash
    set -euo pipefail
    apt-get update
    apt-get install -y openjdk-17-jre-headless git unzip curl
    curl -fsSL -o /tmp/awscliv2.zip https://awscli.amazonaws.com/awscli-exe-linux-x86_64.zip
    unzip -q /tmp/awscliv2.zip -d /tmp && /tmp/aws/install
    curl -fsSL -o /usr/local/bin/nextflow \
      https://github.com/nextflow-io/nextflow/releases/download/v${var.nextflow_version}/nextflow-${var.nextflow_version}-dist
    chmod 755 /usr/local/bin/nextflow
    echo 'export NXF_OPTS="-Xms2g -Xmx24g"' > /etc/profile.d/nextflow.sh
  EOT
}

resource "aws_launch_template" "small_driver" {
  count         = var.small_driver_enabled ? 1 : 0
  name          = "noveltree-driver"
  description   = "NovelTree Nextflow driver: 8 vCPU, 32 GiB, On-Demand."
  image_id      = var.small_driver_ami_id
  instance_type = var.small_driver_instance_type
  key_name      = var.worker_key_pair
  ebs_optimized = true
  user_data     = base64encode(local.small_driver_user_data)

  vpc_security_group_ids = [aws_security_group.head_node.id]

  iam_instance_profile {
    arn = aws_iam_instance_profile.small_driver[0].arn
  }

  block_device_mappings {
    device_name = "/dev/sda1"
    ebs {
      volume_type           = "gp3"
      volume_size           = var.small_driver_root_gib
      encrypted             = true
      delete_on_termination = true
    }
  }

  metadata_options {
    http_endpoint               = "enabled"
    http_tokens                 = "required"
    http_put_response_hop_limit = 2
  }

  tag_specifications {
    resource_type = "instance"
    tags          = merge(local.driver_tags, { Name = "noveltree-driver" })
  }

  tag_specifications {
    resource_type = "volume"
    tags          = merge(local.driver_tags, { Name = "noveltree-driver" })
  }

  tags = local.driver_tags
}

resource "aws_instance" "small_driver" {
  count     = var.small_driver_enabled ? 1 : 0
  subnet_id = var.worker_subnet_ids[0]

  launch_template {
    id      = aws_launch_template.small_driver[0].id
    version = aws_launch_template.small_driver[0].latest_version
  }

  lifecycle {
    # A new template version should not replace a running driver mid-run.
    ignore_changes = [launch_template]
  }
}
