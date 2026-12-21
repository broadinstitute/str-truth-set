# TRGT v6.0.0-rc1 (a binary-only pre-release) on top of the TRGT v5.0.0 image that the TRGTv5 runs used
# (DOCKER_IMAGE in trgt_pipeline.py), so TRGTv5 and TRGTv6 results differ only in the trgt binary.
FROM weisburd/str-analysis-with-trgt@sha256:fadc6fb6cedbf6e64036a4807786ec323834eed3d2f8ad0450b21729f628cdd2

ENV TRGT_VERSION="6.0.0-rc1"
# SHA-256 of the release tarball, as published for the GitHub release asset
ENV TRGT_TARBALL_SHA256="c303f101fb4fab5f13a2b40a40062e0465d2276b018e5abc0ed9fd0ffab54ef7"
RUN wget -q https://github.com/PacificBiosciences/trgt/releases/download/v${TRGT_VERSION}/trgt-v${TRGT_VERSION}-x86_64-unknown-linux-gnu.tar.gz \
    && echo "${TRGT_TARBALL_SHA256}  trgt-v${TRGT_VERSION}-x86_64-unknown-linux-gnu.tar.gz" | sha256sum -c - \
    && tar xzf trgt-v${TRGT_VERSION}-x86_64-unknown-linux-gnu.tar.gz \
    && install -m 755 trgt-v${TRGT_VERSION}-x86_64-unknown-linux-gnu/trgt "$(command -v trgt)" \
    && rm -rf trgt-v${TRGT_VERSION}-x86_64-unknown-linux-gnu* \
    && trgt --version \
    && trgt genotype --help
