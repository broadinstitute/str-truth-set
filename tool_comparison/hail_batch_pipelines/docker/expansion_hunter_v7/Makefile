EH_REPO ?= $(HOME)/code/ExpansionHunter
EH_COMMIT = 45421e323b3b9616f2d9720709090981ecfb6b14

ARTIFACT_REGISTRY_BASE = us-central1-docker.pkg.dev/cmg-analysis/docker-repo/str-analysis-with-expansion-hunter-v7
ARTIFACT_REGISTRY_TAG = ${ARTIFACT_REGISTRY_BASE}:$(shell echo $(EH_COMMIT) | cut -c1-7)

# Builds on Google Cloud Build from a git archive of EH_COMMIT in EH_REPO (so the commit doesn't need to be pushed, and
# GitArchiveVersion.txt gives the binary its version), pushes the image to Artifact Registry, and writes its digest to
# sha256_artifact_registry.txt (copy that into DOCKER_IMAGE in expansion_hunter_pipeline.py).
build:
	CONTEXT_DIR=$$(mktemp -d) \
	&& mkdir $$CONTEXT_DIR/ExpansionHunter \
	&& git -C $(EH_REPO) archive $(EH_COMMIT) Cargo.toml Cargo.lock rust-toolchain.toml crates | tar -x -C $$CONTEXT_DIR/ExpansionHunter \
	&& cp Dockerfile $$CONTEXT_DIR/ \
	&& gcloud builds submit --project cmg-analysis --machine-type e2-highcpu-8 --tag $(ARTIFACT_REGISTRY_TAG) $$CONTEXT_DIR \
	&& rm -r $$CONTEXT_DIR
	gcloud artifacts docker images describe $(ARTIFACT_REGISTRY_TAG) --format 'value(image_summary.fully_qualified_digest)' > sha256_artifact_registry.txt
	cat sha256_artifact_registry.txt
