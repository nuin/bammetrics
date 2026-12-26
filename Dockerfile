# BAMmetrics image from the musl release binary. Built by scripts/build-image.sh,
# whose build context is the unpacked tarball, never the repository.
ARG IMAGE_BASE
FROM ${IMAGE_BASE}
ARG IMAGE_PACKAGES
ARG TARBALL
ARG VERSION
ARG REVISION
LABEL org.opencontainers.image.version="${VERSION}" \
      org.opencontainers.image.revision="${REVISION}" \
      org.opencontainers.image.licenses="MIT OR Apache-2.0" \
      org.opencontainers.image.source="https://github.com/nuin/bammetrics"
# IMAGE_PACKAGES (scripts/release.env) pins each package to one version.
RUN apk add --no-cache ${IMAGE_PACKAGES}
COPY ${TARBALL}/bammetrics /usr/local/bin/bammetrics
COPY ${TARBALL}/LICENSE-MIT ${TARBALL}/LICENSE-APACHE /usr/share/licenses/bammetrics/
CMD ["bammetrics", "--help"]
