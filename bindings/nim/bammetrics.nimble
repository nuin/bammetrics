# Package
version       = "0.48.0"
author        = "BAMmetrics"
description   = "Nim binding of the BAMmetrics C library (libbammetrics, ABI 1), static link"
license       = "MIT"
srcDir        = "src"

requires "nim >= 2.0.0"

# nimble test compiles and runs tests/t*.nim.
# BAMMETRICS_LIB: full path of the static archive (compile time).
