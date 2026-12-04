FROM quay.io/biocontainers/iqtree:3.1.4--h8471819_0@sha256:6e5792be5219238604dcf8b7b8ba6677c49b7764e410475dd00cbc691594fc63 AS iqtree
FROM quay.io/biocontainers/biopython:1.84@sha256:3d7918f3263e7ee3f379ce926c09b9e569d21109c342db59def27c4be6e06904
COPY --from=iqtree /usr/local/bin/iqtree3 /usr/local/bin/
RUN iqtree3 --version && python3 --version
