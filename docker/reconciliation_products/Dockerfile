FROM arcadiascience/phylo_profiles:1.0.1@sha256:bf3c14210c635d8cd18308b8d2b9b3d6705b2107eb70b5d5fa23621964dc45d4 AS compressor
FROM quay.io/biocontainers/biopython:1.84@sha256:3d7918f3263e7ee3f379ce926c09b9e569d21109c342db59def27c4be6e06904
COPY --from=compressor /usr/local/bin/pigz /usr/local/bin/pigz
RUN pigz --version
