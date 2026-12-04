FROM ghcr.io/astral-sh/uv:0.8.22 AS uv
FROM arcadiascience/famsa_2.0.0@sha256:7258bf2f33234697ee3b060c73931264944f87d68dff2a73e184e196af05901b AS famsa
FROM quay.io/biocontainers/mafft:7.490--h779adbc_0 AS mafft
FROM arcadiascience/nt_magus_emma@sha256:f35f1b64e9de2e54b6021150a7d90749841a95a2559fd1829b211c7d42f9b72c AS emma
COPY --from=uv /uv /usr/local/bin/uv
ENV UV_PYTHON_INSTALL_DIR=/opt/python
RUN uv python install 3.9 && uv venv --python 3.9 /opt/properties \
 && uv pip install --python /opt/properties/bin/python numpy==1.24.3 pandas==2.0.0 biopython==1.81 \
 && uv venv --python 3.9 /opt/trim && uv pip install --python /opt/trim/bin/python numpy==2.0.2 biopython==1.85 clipkit==2.1.1 seqmagick==0.8.4 \
 && uv venv --python 3.9 /opt/cialign && uv pip install --python /opt/cialign/bin/python CIAlign==1.1.0 matplotlib==3.7.5 numpy==1.24.3 pandas==2.0.0 scipy==1.10.1 configargparse==1.4 \
 && chmod -R a+rX /opt/python && uv cache clean

# Small-family MAFFT and fallback FAMSA retain their released binaries.
FROM famsa AS small
COPY --from=mafft /usr/local/bin/mafft /usr/local/bin/mafft
COPY --from=mafft /usr/local/libexec/mafft /usr/local/libexec/mafft
COPY --from=emma /opt/python /opt/python
COPY --from=emma /opt/trim /opt/trim
COPY --from=emma /opt/properties /opt/properties
COPY --from=emma /opt/cialign /opt/cialign
RUN ln -s /opt/properties/bin/python /usr/local/bin/python3 && mafft --version
