group "default" {
  targets = ["parse", "emma", "generax", "busco"]
}

target "parse" {
  platforms = ["linux/amd64"]
  args = { BASE_IMAGE = "arcadiascience/phylo_profiles@sha256:d6903856daab24831f5de1ee3e3d4fc79d527dc08c461a7cfe3e2bf6cd0501ea" }
  tags = ["arcadiascience/phylo_profiles:1.0.1"]
}

target "emma" {
  platforms = ["linux/amd64"]
  args = { BASE_IMAGE = "arcadiascience/nt_magus_emma@sha256:9d4d50708ee665d9ebe991290879960db22f38617ff97a6915e934cda2e35eba" }
  tags = ["arcadiascience/nt_magus_emma:1.0.3"]
}

target "generax" {
  platforms = ["linux/amd64"]
  args = { BASE_IMAGE = "arcadiascience/generax_56f3ed0@sha256:825f801dbb642d3fbad6019802a4349d980673b74833219737f9af1cc3c43318" }
  tags = ["arcadiascience/generax_56f3ed0:1.1.3-pigz2.8"]
}

target "busco" {
  platforms = ["linux/amd64"]
  args = { BASE_IMAGE = "quay.io/biocontainers/busco@sha256:b431b3c85a98787c60ffd2be6bbd2869dfdbbfbd5bc74ad02f156651ea357e80" }
  tags = ["arcadiascience/noveltree_busco:5.4.3-pigz2.8"]
}
