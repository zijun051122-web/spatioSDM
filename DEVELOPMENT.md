# Package development

NAMESPACE and Rd files are maintained manually. Update both with any public-interface change;
run the full testthat suite and R CMD build followed by R CMD check on the built source tarball.
Do not regenerate NAMESPACE with roxygen without first reconciling all existing exports and imports.

Build with vignettes enabled. Checking a raw source directory or building with --no-build-vignettes
does not test the release artifact's prebuilt documentation. The real-data vignette intentionally
keeps network-dependent chunks unevaluated; the main synthetic tutorial is evaluated offline.
Release Candidate v3 is a local snapshot of version 0.1.0, not a published version or Git tag.
