# The persistent head node that runs the Nextflow driver. It has no instance
# profile, so Nextflow there uses credentials stored on the machine.

resource "aws_security_group" "head_node" {
  name        = var.head_node_security_group_name
  description = var.head_node_security_group_description
  vpc_id      = data.aws_subnet.worker[var.head_node_subnet_id].vpc_id

  ingress {
    description = ""
    from_port   = 22
    to_port     = 22
    protocol    = "tcp"
    cidr_blocks = var.head_node_ssh_cidr_blocks
  }

  egress {
    from_port   = 0
    to_port     = 0
    protocol    = "-1"
    cidr_blocks = ["0.0.0.0/0"]
  }

  lifecycle {
    prevent_destroy = true
  }
}

resource "aws_instance" "head_node" {
  ami                    = "ami-0e6a50b0059fd2cc3" # Ubuntu 24.04, 2025-10-22
  instance_type          = "m5.12xlarge"
  subnet_id              = var.head_node_subnet_id
  vpc_security_group_ids = [aws_security_group.head_node.id]
  key_name               = var.worker_key_pair
  ebs_optimized          = true

  root_block_device {
    volume_type           = "gp3"
    volume_size           = 256
    iops                  = 3000
    throughput            = 125
    encrypted             = false
    delete_on_termination = true
  }

  metadata_options {
    http_endpoint               = "enabled"
    http_tokens                 = "required"
    http_put_response_hop_limit = 2
    instance_metadata_tags      = "disabled"
  }

  tags = {
    Name = "noveltree-headnode"
  }

  lifecycle {
    prevent_destroy = true
  }
}
