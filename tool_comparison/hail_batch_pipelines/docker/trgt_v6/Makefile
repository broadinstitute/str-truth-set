ARTIFACT_REGISTRY_BASE = us-central1-docker.pkg.dev/cmg-analysis/docker-repo/str-analysis-with-trgt-v6
ARTIFACT_REGISTRY_TAG = ${ARTIFACT_REGISTRY_BASE}:6.0.0-rc1

# Builds on Google Cloud Build, since the TRGT release is an x86_64 Linux binary, pushes the image to Artifact
# Registry, and writes its digest to sha256_artifact_registry.txt (copy that into TRGT_V6_DOCKER_IMAGE in
# trgt_pipeline.py).
build:
	gcloud builds submit --project cmg-analysis --tag $(ARTIFACT_REGISTRY_TAG) .
	gcloud artifacts docker images describe $(ARTIFACT_REGISTRY_TAG) --format 'value(image_summary.fully_qualified_digest)' > sha256_artifact_registry.txt
	cat sha256_artifact_registry.txt
