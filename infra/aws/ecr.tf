# Private ECR repositories the pipeline pulls through `docker.registry`
# (the account's registry in us-west-1). There are no pull-through
# cache rules in the account: images are pushed here. Images referenced as
# docker.io/... or quay.io/... are pulled from those registries directly.

locals {
  pipeline_ecr_repositories = toset([
    "arcadiascience/asteroid_3aae117d-disco_20e10c33",
    "arcadiascience/bioservices_1.10.0",
    "arcadiascience/build_reference_chronogram",
    "arcadiascience/cialign_1.1.0",
    "arcadiascience/clipkit_2.1.1-seqmagick_0.8.4",
    "arcadiascience/cogeqc_1.2.1",
    "arcadiascience/famsa_2.0.0",
    "arcadiascience/fasttree_2.1.11",
    "arcadiascience/generax_56f3ed0",
    "arcadiascience/orthofinder_2.5.4",
    "arcadiascience/phylo_profiles",
    "arcadiascience/preprocess_proteomes",
    "arcadiascience/protein_properties",
    "arcadiascience/python_3.9",
    "arcadiascience/select_mcl_inflation_params_08302023",
    "arcadiascience/witch_1.0.10",
    "arcadiascience/zoogle",
  ])
}

resource "aws_ecr_repository" "pipeline" {
  for_each             = local.pipeline_ecr_repositories
  name                 = each.value
  image_tag_mutability = "MUTABLE"

  image_scanning_configuration {
    scan_on_push = false
  }

  encryption_configuration {
    encryption_type = "AES256"
  }

  lifecycle {
    prevent_destroy = true
  }
}
