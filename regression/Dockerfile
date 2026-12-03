# An image that runs the regression tests: Go plus the conda environment of
# reference tools in environment.yml, created with micromamba.
#
# Build and run from the repository root:
#
#   docker build -f regression/Dockerfile -t bio-regression .
#   docker run --rm -v "$PWD:/src" -w /src bio-regression \
#       go test ./regression/...
#
# The self-hosted CI runner images install the same environment with
# github-runners/scripts/bio-tools.sh in cloudengio/citools, which keeps a
# copy of environment.yml that must be updated when the pins here change.
# Setting BIO_REGRESSION_PREFIX makes the regression tests fail, rather
# than skip, if a tool is missing or not at its pinned version.
# The environment only depends on environment.yml, so it is cached until
# the pins change.

FROM mambaorg/micromamba:2.3.3 AS micromamba

FROM golang:1.27.4-bookworm

# --- reference tools -------------------------------------------------------
COPY --from=micromamba /bin/micromamba /usr/local/bin/micromamba
COPY regression/environment.yml /tmp/bio-regression-environment.yml
RUN micromamba create --yes --prefix /opt/bio-regression \
        --file /tmp/bio-regression-environment.yml --channel-priority strict \
    && micromamba clean --all --yes \
    && rm -rf /root/.cache /tmp/bio-regression-environment.yml
ENV BIO_REGRESSION_PREFIX=/opt/bio-regression
# ---------------------------------------------------------------------------
