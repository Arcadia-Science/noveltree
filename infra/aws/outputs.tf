output "bench_job_queue" {
  description = "Pass to the pipeline as --awsqueue to run on the benchmark compute environment."
  value       = var.bench_enabled ? aws_batch_job_queue.bench[0].name : null
}

output "worker_ami_root_gib" {
  description = "Root disk size baked into the worker AMI."
  value       = one([for b in data.aws_ami.worker.block_device_mappings : b.ebs.volume_size if b.device_name == data.aws_ami.worker.root_device_name])
}
