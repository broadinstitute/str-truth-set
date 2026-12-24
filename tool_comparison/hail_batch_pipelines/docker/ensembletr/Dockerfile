# EnsembleTR from bw2/EnsembleTR a1b3fe9, whose output is deterministic, on top of the str-analysis-with-ensembletr
# image that the pipeline used before (EnsembleTR 361f55f), whose str-analysis, htslib, bcftools and Python packages it
# keeps. The Makefile puts the EnsembleTR sources (a git archive of ENSEMBLETR_COMMIT) in the build context.
FROM weisburd/str-analysis-with-ensembletr@sha256:390a0f3952422060b18fa23165ac28396fbf3a9ca5ccdabcc7258a6a2cce26e5

COPY EnsembleTR/ /EnsembleTR/
# --no-deps keeps the base image's dependency versions; only the EnsembleTR code changes
RUN python3 -m pip install --no-cache-dir --no-deps --force-reinstall /EnsembleTR \
    && rm -r /EnsembleTR \
    && python3 -c "import inspect, ensembletr.vcfio as v; assert 'if chrom not in self.chroms' in inspect.getsource(v)" \
    && EnsembleTR --help > /dev/null
