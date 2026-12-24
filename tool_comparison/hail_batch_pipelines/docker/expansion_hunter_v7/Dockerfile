# ExpansionHunter v7 (the Rust rewrite of bw2/ExpansionHunter) on top of the str-analysis-with-expansion-hunter image
# that the pipeline used before (C++ ExpansionHunter c1013dc), with only the ExpansionHunter binary swapped, so
# str-analysis, samtools, gcloud and IlluminaExpansionHunter stay the same. The Makefile puts the ExpansionHunter
# sources (a git archive of EH_COMMIT) in the build context. The builder matches the Rust version in the sources'
# rust-toolchain.toml.
FROM rust:1.87.0-bookworm AS builder

# cmake builds zlib-ng (libz-ng-sys) and libclang-dev lets bindgen generate the htslib bindings (hts-sys)
RUN apt-get update && apt-get install --no-install-recommends -y cmake libclang-dev && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY ExpansionHunter/ /src/
RUN cargo build --release --locked --bin ExpansionHunter


FROM weisburd/str-analysis-with-expansion-hunter@sha256:8961550565a67ea2b17dc781686bc21bc1b38eadc08f469bd237d8c85855e9a0

COPY --from=builder /src/target/release/ExpansionHunter /usr/local/bin/ExpansionHunter
RUN test "$(command -v ExpansionHunter)" = /usr/local/bin/ExpansionHunter \
    && ! ldd /usr/local/bin/ExpansionHunter | grep "not found" \
    && ExpansionHunter --version 2>&1 | grep "ExpansionHunter v7"
