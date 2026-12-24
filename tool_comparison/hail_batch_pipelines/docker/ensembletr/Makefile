ENSEMBLETR_REPO ?= $(HOME)/code/EnsembleTR
ENSEMBLETR_COMMIT = a1b3fe9fe4fea9778ac8c3c1769cd5c862f740f1

ARTIFACT_REGISTRY_BASE = us-central1-docker.pkg.dev/cmg-analysis/docker-repo/str-analysis-with-ensembletr
ARTIFACT_REGISTRY_TAG = ${ARTIFACT_REGISTRY_BASE}:$(shell echo $(ENSEMBLETR_COMMIT) | cut -c1-7)

# Builds on Google Cloud Build from a git archive of ENSEMBLETR_COMMIT in ENSEMBLETR_REPO (so the commit doesn't need to
# be pushed), pushes the image to Artifact Registry, and writes its digest to sha256_artifact_registry.txt (copy that
# into DOCKER_IMAGE in ensembletr_pipeline.py).
build:
	CONTEXT_DIR=$$(mktemp -d) \
	&& mkdir $$CONTEXT_DIR/EnsembleTR \
	&& git -C $(ENSEMBLETR_REPO) archive $(ENSEMBLETR_COMMIT) | tar -x -C $$CONTEXT_DIR/EnsembleTR \
	&& cp Dockerfile $$CONTEXT_DIR/ \
	&& gcloud builds submit --project cmg-analysis --tag $(ARTIFACT_REGISTRY_TAG) $$CONTEXT_DIR \
	&& rm -r $$CONTEXT_DIR
	gcloud artifacts docker images describe $(ARTIFACT_REGISTRY_TAG) --format 'value(image_summary.fully_qualified_digest)' > sha256_artifact_registry.txt
	cat sha256_artifact_registry.txt
