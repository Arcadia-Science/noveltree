# Light EMMA container: MAGUS (as bundled with WITCH 1.0.10), EMMA (commit 68be952), FAMSA2 2.5.2, and FastTree 2.2.0 built
# in double precision. The same FastTree binary replaces every bundled copy, so one build is used throughout.
FROM arcadiascience/witch_1.0.10:1.0.0

ARG EMMA_COMMIT=68be952e2e22
ARG FAMSA_URL=https://github.com/refresh-bio/FAMSA/releases/download/v2.5.2/famsa-v2.5.2-x64_linux.tar.gz
ARG FASTTREE_COMMIT=a780aa4f6a18791ea76c04afaf37aafe43e51d59
ARG MMSEQS_VERSION=17-b804f
USER root

RUN apt-get update -qq && apt-get install -y -qq --no-install-recommends gcc git ca-certificates wget libgomp1 && rm -rf /var/lib/apt/lists/*

# FAMSA2 2.5.2
RUN cd /tmp && wget -q "$FAMSA_URL" -O famsa.tgz && mkdir fam && tar xzf famsa.tgz -C fam \
 && cp "$(find /tmp/fam -type f -name 'famsa*' -perm -u+x | head -1)" /usr/local/bin/famsa && rm -rf /tmp/fam /tmp/famsa.tgz

# Pinned MMseqs2 release; SSE4.1 build also runs on x86 hosts without AVX2.
RUN cd /tmp && wget -q "https://github.com/soedinglab/MMseqs2/releases/download/${MMSEQS_VERSION}/mmseqs-linux-sse41.tar.gz" -O mmseqs.tgz \
 && tar xzf mmseqs.tgz && cp mmseqs/bin/mmseqs /usr/local/bin/mmseqs \
 && rm -rf /tmp/mmseqs /tmp/mmseqs.tgz && mmseqs version

# FastTree 2.2.0, double precision, multithreaded
RUN wget -q "https://raw.githubusercontent.com/morgannprice/fasttree/${FASTTREE_COMMIT}/FastTree.c" -O /tmp/FastTree.c \
 && gcc -DUSE_DOUBLE -DOPENMP -fopenmp -O3 -finline-functions -funroll-loops -o /usr/local/bin/FastTreeMP /tmp/FastTree.c -lm \
 && rm /tmp/FastTree.c && FastTreeMP -expert 2>&1 | head -1

# MAFFT 7.490, the version EMMA expects. EMMA's bundled wrapper hard-codes a path on its author's machine, and EMMA prefers a
# MAFFT on PATH, so a proper install is required for query addition (and for the 1-3 sequence L-INS-i route).
RUN cd /tmp && wget -q https://mafft.cbrc.jp/alignment/software/mafft-7.490-without-extensions-src.tgz -O mafft.tgz \
 && tar xzf mafft.tgz && cd mafft-7.490-without-extensions/core && make -s clean && make -s -j4 && make -s install \
 && cd /tmp && rm -rf mafft.tgz mafft-7.490-without-extensions && mafft --version

# EMMA at a fixed commit
RUN git clone -q https://github.com/c5shen/EMMA /opt/EMMA && cd /opt/EMMA && git checkout -q "$EMMA_COMMIT" \
 && python3 -m pip install --no-cache-dir 'DendroPy>=4.4.0,<4.6.0' 'numpy<2' scipy psutil tqdm configparser

# Optional concurrent scheduling of EMMA's MAFFT --add sub-problems (off unless EMMA_MAFFT_WORKERS > 1)
COPY container/patch_emma_parallel_add.py /tmp/patch_emma_parallel_add.py
RUN python3 /tmp/patch_emma_parallel_add.py /opt/EMMA/src/aligner.py && python3 -m py_compile /opt/EMMA/src/aligner.py
# resumed runs give the same alignment as uninterrupted ones (seeded query split, merge in sub-problem order)
COPY container/patch_emma_resume_consistent.py /tmp/patch_emma_resume_consistent.py
RUN python3 /tmp/patch_emma_resume_consistent.py /opt/EMMA && python3 -m py_compile /opt/EMMA/src/aligner.py /opt/EMMA/src/writer.py

# Profile prefilter retains EMMA's exact HMM scoring for candidate query/profile pairs.
COPY container/patch_emma_profile_prefilter.py /tmp/patch_emma_profile_prefilter.py
RUN python3 /tmp/patch_emma_profile_prefilter.py /opt/EMMA && python3 -m py_compile /opt/EMMA/src/algorithm.py

# MAGUS from the WITCH install; replace every bundled FastTree with the one build above
ARG MAGUS_PY=/usr/local/lib/python3.8/dist-packages/witch_msa/tools/magus/magus.py
RUN test -f "$MAGUS_PY" \
 && for f in $(find / -xdev -type f \( -name FastTreeMP -o -name FastTree \) ! -path /usr/local/bin/FastTreeMP 2>/dev/null); do cp /usr/local/bin/FastTreeMP "$f"; done

COPY light_emma.py /usr/local/bin/light_emma.py
RUN chmod +x /usr/local/bin/light_emma.py
ENV LIGHT_EMMA_PYTHON=/usr/bin/python3 LIGHT_EMMA_MAGUS=/usr/local/lib/python3.8/dist-packages/witch_msa/tools/magus/magus.py LIGHT_EMMA_EMMA=/opt/EMMA/emma.py LIGHT_EMMA_FASTTREE=/usr/local/bin/FastTreeMP \
    OPENBLAS_CORETYPE=Haswell
# EMMA uses main.config on every invocation, including in read-only containers.
RUN cd /opt/EMMA && /usr/bin/python3 -c "from setup import setup; setup(True, 'linux')"
CMD ["/bin/bash"]
