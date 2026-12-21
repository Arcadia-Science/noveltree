output "bench_job_queue" {
  description = "Pass to the pipeline as --awsqueue to run on the benchmark compute environment."
  value       = var.bench_enabled ? aws_batch_job_queue.bench[0].name : null
}

output "worker_ami_root_gib" {
  description = "Root disk size baked into the worker AMI."
  value       = local.worker_ami_root_gib
}

output "bench_nvme_job_queue" {
  description = "Pass to the pipeline as --awsqueue to run on NVMe-scratch workers."
  value       = var.bench_nvme_enabled ? aws_batch_job_queue.bench_nvme[0].name : null
}

output "small_driver_instance_id" {
  description = "The optional smaller driver, when enabled."
  value       = var.small_driver_enabled ? aws_instance.small_driver[0].id : null
}
