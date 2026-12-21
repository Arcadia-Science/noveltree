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

# ---- Smaller driver (optional, off by default) ----

variable "small_driver_enabled" {
  description = "Create an 8-vCPU, 32-GiB On-Demand driver next to the current head node. The head node itself is not touched."
  type        = bool
  default     = false
}

variable "small_driver_instance_type" {
  description = "8 vCPU and 32 GiB. m6i.2xlarge is $0.448/h in us-west-1; m6a.2xlarge is $0.4032/h."
  type        = string
  default     = "m6i.2xlarge"
}

variable "small_driver_ami_id" {
  description = "Same Ubuntu 24.04 image as the current head node, so setup steps carry over."
  type        = string
  default     = "ami-0e6a50b0059fd2cc3"
}

variable "small_driver_root_gib" {
  description = "Root disk. Matches the current head node (256 GiB gp3)."
  type        = number
  default     = 256
}

variable "nextflow_version" {
  description = "Nextflow release installed on drivers."
  type        = string
  default     = "25.10.4"
}

# ---- Worker disks (benchmark compute environments only) ----

variable "bench_worker_ami" {
  description = "Benchmark worker AMI: \"weeping_willow\" (today; 1,000-GiB root baked in) or \"ecs_al2023\" (stock ECS AMI, 30-GiB root, AWS CLI installed at first boot)."
  type        = string
  default     = "weeping_willow"

  validation {
    condition     = contains(["weeping_willow", "ecs_al2023"], var.bench_worker_ami)
    error_message = "bench_worker_ami must be \"weeping_willow\" or \"ecs_al2023\"."
  }
}

variable "bench_root_volume_gib" {
  description = "Root disk of benchmark workers, which holds Docker images and task scratch. 1000 is today's size. Smaller sizes need bench_worker_ami = \"ecs_al2023\"."
  type        = number
  default     = 1000
}

variable "stock_ecs_ami_id" {
  description = "Stock ECS-optimized Amazon Linux 2023 AMI, pinned (al2023-ami-ecs-hvm-2023.0.20261216, 30-GiB root)."
  type        = string
  default     = "ami-0086edab543cf971e"
}

variable "bench_nvme_enabled" {
  description = "Create a second benchmark compute environment and queue whose workers keep Docker and task scratch on instance-store NVMe."
  type        = bool
  default     = false
}

variable "bench_nvme_max_vcpus" {
  description = "Ceiling for the NVMe benchmark compute environment."
  type        = number
  default     = 710
}

# ---- Launcher: the Nextflow driver as a Batch job (off by default) ----

variable "launcher_enabled" {
  description = "Create the Batch job definition and job role that run the Nextflow driver as a Batch job (infra/launcher)."
  type        = bool
  default     = false
}

variable "launcher_image" {
  description = "Driver image built from infra/launcher/Dockerfile and pushed by a person. Unset: arcadiascience/noveltree-driver:<nextflow_version> in the account's ECR registry."
  type        = string
  default     = null
}

variable "launcher_vcpus" {
  type    = number
  default = 4
}

variable "launcher_memory_mib" {
  description = "Container memory. The JVM heap is capped at 12 GiB inside it."
  type        = number
  default     = 15360
}

variable "launcher_driver_ce_enabled" {
  description = "Create a small On-Demand compute environment and queue just for drivers (m6i/m6a xlarge-2xlarge) instead of using the r6a/r6i On-Demand queue."
  type        = bool
  default     = false
}
