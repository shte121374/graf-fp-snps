FROM ubuntu:22.04 AS base

ENV SOFT=/soft
ENV LIBDEFLATE_HOME=${SOFT}/libdeflate-1.27 \
    HTSLIB_HOME=${SOFT}/htslib-1.25 \
    SAMTOOLS_HOME=${SOFT}/samtools-1.25 \
    BCFTOOLS_HOME=${SOFT}/bcftools-1.25 \
    VCFTOOLS_HOME=${SOFT}/vcftools-0.1.17

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        ca-certificates libbz2-1.0 libcurl4 liblzma5 libncursesw6 \
        liblz4-1 libssl3 libstdc++6 perl python3 zlib1g \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

FROM base AS build

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        autoconf automake build-essential bzip2 cmake curl libbz2-dev \
        libcurl4-openssl-dev liblz4-dev liblzma-dev libncurses-dev \
        libssl-dev pkg-config zlib1g-dev \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

ENV LD_LIBRARY_PATH=${HTSLIB_HOME}/lib:${LIBDEFLATE_HOME}/lib

# libdeflate 1.27 — 2026-12-01
RUN set -eu; \
    src="$(mktemp -d)"; \
    trap 'rm -rf "$src"' EXIT; \
    curl -fsSL --retry 3 -o "$src/source.tar.gz" \
        https://github.com/ebiggers/libdeflate/releases/download/v1.27/libdeflate-1.27.tar.gz; \
    tar -xzf "$src/source.tar.gz" -C "$src" --strip-components=1; \
    cmake -S "$src" -B "$src/build" \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX="$LIBDEFLATE_HOME" \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DLIBDEFLATE_USE_SHARED_LIB=ON; \
    cmake --build "$src/build" --parallel "$(nproc)"; \
    cmake --install "$src/build"

# HTSlib 1.25 — 2026-10-27
RUN set -eu; \
    src="$(mktemp -d)"; \
    trap 'rm -rf "$src"' EXIT; \
    curl -fsSL --retry 3 -o "$src/source.tar.bz2" \
        https://github.com/samtools/htslib/releases/download/1.25/htslib-1.25.tar.bz2; \
    tar -xjf "$src/source.tar.bz2" -C "$src" --strip-components=1; \
    cd "$src"; \
    ./configure --prefix="$HTSLIB_HOME" --with-libdeflate \
        CPPFLAGS="-I$LIBDEFLATE_HOME/include" LDFLAGS="-L$LIBDEFLATE_HOME/lib"; \
    make -j"$(nproc)" install

# SAMtools 1.25 — 2026-10-27
RUN set -eu; \
    src="$(mktemp -d)"; \
    trap 'rm -rf "$src"' EXIT; \
    curl -fsSL --retry 3 -o "$src/source.tar.bz2" \
        https://github.com/samtools/samtools/releases/download/1.25/samtools-1.25.tar.bz2; \
    tar -xjf "$src/source.tar.bz2" -C "$src" --strip-components=1; \
    cd "$src"; \
    ./configure --prefix="$SAMTOOLS_HOME" --with-htslib="$HTSLIB_HOME"; \
    make -j"$(nproc)" install

# BCFtools 1.25 — 2026-10-27
RUN set -eu; \
    src="$(mktemp -d)"; \
    trap 'rm -rf "$src"' EXIT; \
    curl -fsSL --retry 3 -o "$src/source.tar.bz2" \
        https://github.com/samtools/bcftools/releases/download/1.25/bcftools-1.25.tar.bz2; \
    tar -xjf "$src/source.tar.bz2" -C "$src" --strip-components=1; \
    cd "$src"; \
    ./configure --prefix="$BCFTOOLS_HOME" --with-htslib="$HTSLIB_HOME"; \
    make -j"$(nproc)" install

# VCFtools 0.1.17 — 2025-05-15
RUN set -eu; \
    src="$(mktemp -d)"; \
    trap 'rm -rf "$src"' EXIT; \
    curl -fsSL --retry 3 -o "$src/source.tar.gz" \
        https://codeload.github.com/vcftools/vcftools/tar.gz/refs/tags/v0.1.17; \
    tar -xzf "$src/source.tar.gz" -C "$src" --strip-components=1; \
    cd "$src"; \
    printf '%s\n' 0.1.17 > .tarball-version; \
    autoreconf -fi; \
    ./configure --prefix="$VCFTOOLS_HOME" --with-pmdir=share/perl5; \
    make -j"$(nproc)"; \
    make -j"$(nproc)" install

FROM base AS runtime

COPY --from=build ${LIBDEFLATE_HOME}/ ${LIBDEFLATE_HOME}/
COPY --from=build ${HTSLIB_HOME}/ ${HTSLIB_HOME}/
COPY --from=build ${SAMTOOLS_HOME}/ ${SAMTOOLS_HOME}/
COPY --from=build ${BCFTOOLS_HOME}/ ${BCFTOOLS_HOME}/
COPY --from=build ${VCFTOOLS_HOME}/ ${VCFTOOLS_HOME}/

ENV PATH=${SAMTOOLS_HOME}/bin:${HTSLIB_HOME}/bin:${LIBDEFLATE_HOME}/bin:${BCFTOOLS_HOME}/bin:${VCFTOOLS_HOME}/bin:${PATH} \
    LD_LIBRARY_PATH=${HTSLIB_HOME}/lib:${LIBDEFLATE_HOME}/lib \
    PKG_CONFIG_PATH=${HTSLIB_HOME}/lib/pkgconfig:${LIBDEFLATE_HOME}/lib/pkgconfig \
    BCFTOOLS_PLUGINS=${BCFTOOLS_HOME}/libexec/bcftools \
    PERL5LIB=${VCFTOOLS_HOME}/share/perl5 \
    SAMTOOLS=${SAMTOOLS_HOME}/bin/samtools \
    BCFTOOLS=${BCFTOOLS_HOME}/bin/bcftools \
    VCFTOOLS=${VCFTOOLS_HOME}/bin/vcftools \
    ANNOTTSV=${HTSLIB_HOME}/bin/annot-tsv \
    BGZIP=${HTSLIB_HOME}/bin/bgzip \
    HTSFILE=${HTSLIB_HOME}/bin/htsfile \
    REFCACHE=${HTSLIB_HOME}/bin/ref-cache \
    TABIX=${HTSLIB_HOME}/bin/tabix \
    LIBDEFLATEGZIP=${LIBDEFLATE_HOME}/bin/libdeflate-gzip

RUN set -eu; \
    "$SAMTOOLS" --version; \
    "$BCFTOOLS" --version; \
    "$VCFTOOLS" --version; \
    "$BGZIP" --version; \
    "$HTSFILE" --version; \
    "$TABIX" --version; \
    test -x "$ANNOTTSV"; \
    test -x "$REFCACHE"; \
    test -x "$LIBDEFLATEGZIP"; \
    perl -MVcf -e 1; \
    ldd "$SAMTOOLS" | grep -F "$HTSLIB_HOME/lib/libhts.so"; \
    ldd "$BCFTOOLS" | grep -F "$HTSLIB_HOME/lib/libhts.so"; \
    ldd "$BGZIP" | grep -F "$LIBDEFLATE_HOME/lib/libdeflate.so"

RUN apt-get update \
    && apt-get install -y --no-install-recommends python3-pip \
    && python3 -m pip install --no-cache-dir --only-binary=:all: pysam==0.24.1 \
    && rm -rf /var/lib/apt/lists/*

COPY assign_ref_alt.py /usr/local/bin/assign_ref_alt.py
RUN python3 -c 'from pysam import FastaFile' \
    && python3 /usr/local/bin/assign_ref_alt.py --help

WORKDIR /data
CMD ["/bin/bash"]
