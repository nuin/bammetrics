#!/bin/bash
set -euo pipefail

# Licences of every crate in the build, for license_file.
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml

# ED3: the pdf feature (parquet is a default feature) in the conda package too.
cargo install --locked --no-track --root "$PREFIX" --path crates/cli --features pdf
