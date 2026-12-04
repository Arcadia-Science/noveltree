FROM quay.io/biocontainers/treerecs:1.2--h9f5acd7_3@sha256:5124bfda9d4b484ad41ba826d4edd985899ca4a2b3b9629de81d83edbbaaad29 AS treerecs
FROM quay.io/biocontainers/raxml-ng:2.0.4--h870a6a7_0@sha256:dc216765d5a314eaee8be32c34d325f54deb009965e6b1dc87c4509985a2329c AS raxml
FROM arcadiascience/reconciliation_products@sha256:4aaa583a97c179179044572ba01be42606669eca27bc9cd2861853699cdff1c1
COPY --from=treerecs /usr/local/bin/treerecs /usr/local/bin/
COPY --from=raxml /usr/local/bin/raxml-ng /usr/local/bin/
RUN treerecs --version && raxml-ng --version
