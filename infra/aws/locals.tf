locals {
  # Instance families of the live Spot compute environment. The benchmark
  # compute environment uses the same list.
  spot_instance_families = [
    "c5", "c5a", "c5n", "c6a",
    "m5", "m5a", "m5zn", "m6a", "m6i",
    "r5", "r5a", "r6a", "r6i",
  ]

  ondemand_instance_types = [
    "r6a.16xlarge", "r6a.24xlarge", "r6a.32xlarge", "r6a.48xlarge",
    "r6i.16xlarge", "r6i.24xlarge", "r6i.32xlarge",
  ]

  bench_tags = {
    Project = "noveltree"
    Purpose = "benchmark"
  }
}
