# TRGT v6.0.0-rc2 (a binary-only pre-release) on top of the TRGT v5.0.0 image that the TRGTv5 runs used
# (DOCKER_IMAGE in trgt_pipeline.py), with the trgt binary swapped and str-analysis updated to a commit whose TRGT
# converter keeps alleles that TRGT v6 supports only with flanking reads (their ALLR is ".").
FROM weisburd/str-analysis-with-trgt@sha256:fadc6fb6cedbf6e64036a4807786ec323834eed3d2f8ad0450b21729f628cdd2

ENV TRGT_VERSION="6.0.0-rc2"
# SHA-256 of the release tarball, as published for the GitHub release asset
ENV TRGT_TARBALL_SHA256="a9160c15dafaee328b0ac8b5b9e5a3f29f6118aa2c21b3d8b4f61df9159919a5"
RUN wget -q https://github.com/PacificBiosciences/trgt/releases/download/v${TRGT_VERSION}/trgt-v${TRGT_VERSION}-x86_64-unknown-linux-gnu.tar.gz \
    && echo "${TRGT_TARBALL_SHA256}  trgt-v${TRGT_VERSION}-x86_64-unknown-linux-gnu.tar.gz" | sha256sum -c - \
    && tar xzf trgt-v${TRGT_VERSION}-x86_64-unknown-linux-gnu.tar.gz \
    && install -m 755 trgt-v${TRGT_VERSION}-x86_64-unknown-linux-gnu/trgt "$(command -v trgt)" \
    && rm -rf trgt-v${TRGT_VERSION}-x86_64-unknown-linux-gnu* \
    && trgt --version \
    && trgt genotype --help

# --no-deps keeps the base image's dependency versions; only the str_analysis code changes
ENV STR_ANALYSIS_COMMIT="9c09f7b4b7690b68446e10884beaaf7d57b778bc"
RUN python3 -m pip install --no-cache-dir --no-deps --force-reinstall \
        https://github.com/broadinstitute/str-analysis/archive/${STR_ANALYSIS_COMMIT}.tar.gz \
    && python3 -m str_analysis.convert_trgt_vcf_to_expansion_hunter_json --help > /dev/null \
    && python3 -m str_analysis.combine_str_json_to_tsv --help > /dev/null
