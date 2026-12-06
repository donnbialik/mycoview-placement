# MycoView placement pipeline, every program pinned (spec: Architecture).
# Build from the repository root:  docker build -f docker/Dockerfile -t mycoview-placement .
FROM ubuntu:24.04

ARG DEBIAN_FRONTEND=noninteractive
# mPTP 0.2.4 is the Ubuntu 24.04 package we used; gcc builds ASAP.
RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates curl bzip2 gcc libc6-dev mptp=0.2.4-3build1 \
    && rm -rf /var/lib/apt/lists/*

# micromamba, then the pinned bioinformatics programs
ENV MAMBA_ROOT_PREFIX=/opt/mm
RUN curl -fsSL https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.0.5-0.tar.bz2 \
        | tar -xj -C /usr/local bin/micromamba
COPY docker/environment.yml /tmp/environment.yml
RUN micromamba create -y -f /tmp/environment.yml && micromamba clean -a -y
ENV PATH=/opt/mm/envs/mycoview/bin:$PATH

# ASAP: command-line C source from iTaxoTools ASAPy, commit 7cd38ba422513ee4ab0f4b4672a661edee89dd45,
# directory src/asap/. wrapio.h sends output to Python; it is replaced with an empty file for the
# command-line build (no other change). See reference-data/clitocybula/placement/README.md.
ARG ASAP_COMMIT=7cd38ba422513ee4ab0f4b4672a661edee89dd45
RUN mkdir -p /opt/asap && cd /opt/asap \
    && for f in oldfns.c oldfns.h asap.c asap.h asap_common.c asap_core.c asap_core.h gdtosvg.c gdtosvg.h draw.c LICENSE.txt; do \
         curl -fsSL -o $f https://raw.githubusercontent.com/iTaxoTools/ASAPy/$ASAP_COMMIT/src/asap/$f; done \
    && : > wrapio.h \
    && gcc -O3 -o asap oldfns.c asap.c asap_common.c asap_core.c gdtosvg.c draw.c -lm \
    && ln -s /opt/asap/asap /usr/local/bin/asap

WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
COPY scripts ./scripts
COPY reference-data ./reference-data
RUN pip install --no-cache-dir .

# Default: show versions. Examples:
#   docker run --rm mycoview-placement mycoview-placement identity q.fasta refs.fasta
#   docker run --rm mycoview-placement python scripts/place_clitocybula_queries.py --asap /usr/local/bin/asap
CMD ["mycoview-placement", "version"]
