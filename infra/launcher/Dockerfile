# NovelTree driver image: Java 17, Nextflow 25.10.4, AWS CLI v2 and git.
# Runs one Nextflow driver per AWS Batch job (see README.md). Build and push
# by a person after review:
#
#   docker build --platform linux/amd64 -t noveltree-driver:25.10.4 infra/launcher
#
# Amazon Corretto 17 on Amazon Linux 2023, headless, pinned by digest
# (tag 17-al2023-headless, 2026-12-17).
FROM amazoncorretto:17-al2023-headless@sha256:125c6992b9e3a8cfb1ce51a0c8aef174d04376f2cf85b969caef7db354c649a6

ARG NXF_VER=25.10.4
ARG NXF_SHA256=60db869a7618783e3ee60183a2b0c6c50ffc67221eabec60800b904991786aaa

RUN dnf install -y awscli-2 curl-minimal git-core procps-ng findutils tar gzip which \
 && dnf clean all

# The -dist build is self-contained, so nothing is downloaded at run time
# except the pipeline and plugins not installed below.
RUN curl -fsSL -o /usr/local/bin/nextflow \
      "https://github.com/nextflow-io/nextflow/releases/download/v${NXF_VER}/nextflow-${NXF_VER}-dist" \
 && echo "${NXF_SHA256}  /usr/local/bin/nextflow" | sha256sum -c - \
 && chmod 755 /usr/local/bin/nextflow

ENV NXF_HOME=/opt/nextflow \
    NXF_VER=${NXF_VER} \
    NXF_ANSI_LOG=false

RUN nextflow plugin install nf-amazon \
 && nextflow plugin install nf-cloudcache \
 && nextflow -version

COPY driver-entrypoint.sh /usr/local/bin/driver-entrypoint
ENTRYPOINT ["/usr/local/bin/driver-entrypoint"]
