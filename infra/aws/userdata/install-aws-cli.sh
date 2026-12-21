#!/bin/bash
# Install the AWS CLI where the pipeline expects it
# (conf/awsbatch.config: aws.batch.cliPath = /home/ec2-user/miniconda/bin/aws,
# and species_tree_s3_python = /home/ec2-user/miniconda/bin/python).
# The weeping_willow AMI has this baked in. The stock ECS AMI does not, so
# workers on it run this once at first boot, before the ECS agent starts.
set -euo pipefail

prefix=/home/ec2-user/miniconda
[ -x "$prefix/bin/aws" ] && exit 0

version=24.11.3-0
sha256=2e1ad2188fe69fcdd522c2b20c08c800a5c7411b775eca768318b1540ed32e53
installer=/tmp/Miniforge3-$version-Linux-x86_64.sh

curl -fsSL --retry 5 -o "$installer" \
  "https://github.com/conda-forge/miniforge/releases/download/$version/Miniforge3-$version-Linux-x86_64.sh"
echo "$sha256  $installer" | sha256sum -c -
bash "$installer" -b -p "$prefix"
"$prefix/bin/conda" install -y -q awscli
"$prefix/bin/conda" clean -a -y -q
rm -f "$installer"
chown -R ec2-user:ec2-user "$prefix"
