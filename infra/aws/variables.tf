# Values that identify the account, network, key pair, worker AMI and head node
# have no default: they come from terraform.tfvars, which is gitignored (start
# from example.tfvars). Other defaults describe the live setup as read on
# 2026-12-21; change one only when the live resource changes.

variable "region" {
  type    = string
  default = "us-west-1"
}

variable "account_id" {
  description = "AWS account that holds NovelTree. Terraform refuses to plan against any other account."
  type        = string
}

variable "worker_ami_id" {
  description = "Worker AMI (weeping_willow_batch: ECS AL2023 with the AWS CLI under /home/ec2-user/miniconda and a 1,000-GiB gp3 root)."
  type        = string
}

variable "worker_key_pair" {
  description = "EC2 key pair on workers and the head node."
  type        = string
}

variable "worker_subnet_ids" {
  description = "Default-VPC public subnets in us-west-1b and us-west-1c."
  type        = list(string)
}

variable "worker_security_group_id" {
  description = "Default-VPC security group used by the worker compute environments."
  type        = string
}

variable "head_node_instance_id" {
  description = "The existing head node, adopted into state as found."
  type        = string
}

variable "head_node_subnet_id" {
  description = "The head node's subnet. Must be one of worker_subnet_ids."
  type        = string
}

variable "head_node_security_group_id" {
  description = "The head node's existing security group."
  type        = string
}

variable "head_node_security_group_name" {
  description = "Name of that group, as found."
  type        = string
}

variable "head_node_security_group_description" {
  description = "Description of that group, as found."
  type        = string
}

variable "head_node_ssh_cidr_blocks" {
  description = "Addresses allowed to reach the head node on port 22. Set them to the group's current rule so the plan shows no change."
  type        = list(string)
}

# ---- Benchmark compute environment (new) ----

variable "bench_enabled" {
  description = "Create the benchmark compute environment and job queue."
  type        = bool
  default     = true
}

variable "bench_max_vcpus" {
  description = "Ceiling for the benchmark compute environment."
  type        = number
  default     = 710
}

variable "manage_purpose_cost_tag" {
  description = "Activate the Purpose tag as a cost allocation tag so benchmark spend shows in Cost Explorer."
  type        = bool
  default     = true
}
