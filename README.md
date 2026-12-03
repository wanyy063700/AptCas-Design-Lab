# AptCas Design Lab

**Version 1.0.0** · [Stable release](https://github.com/wanyy063700/AptCas-Design-Lab/releases/tag/v1.0.0) · Research software · MIT (original code)

**Software authors:** Youyang Wan and Zipei Huang.

AptCas provides constraint-guided aptamer–blocker design, conditional thermodynamic and competitive binding analysis, sequence-level CRISPR compatibility, interactive parent refinement and reproducible exports. It is not a validated clinical assay, kinetic release predictor or Cas activation predictor.

## Quick start: published container (recommended)

Install and start a Docker-compatible container runtime. Pull the versioned image and launch the local English browser interface:

```sh
docker pull ghcr.io/wanyy063700/aptcas-design-lab:1.0.0
docker run --rm -p 127.0.0.1:8765:8765 ghcr.io/wanyy063700/aptcas-design-lab:1.0.0
```

Open http://127.0.0.1:8765 in your browser. No separate Python or ViennaRNA installation is required for this container. Both linux/amd64 and linux/arm64 are included in the published manifest; ViennaRNA 2.7.2 is installed. The image was built, tested and pushed by [the release-tag workflow](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47068249102). Independent anonymous-pull verification is recorded separately in the release checklist.

For an immutable image reference, use `ghcr.io/wanyy063700/aptcas-design-lab@sha256:94c352d80a7f675021ab0e4be17e5e04d99d3d1f3faf840c86ac3e7b7920a67c` in place of the version tag.

Load **ATP Vienna quick** to try the 18-candidate example, or ATP offset, ATP variants, OTA offset or Thrombin offset. Export results before stopping the container with Ctrl+C. The local service is single-user/session-local. Keep the host port bound to loopback; do not expose this service to the internet.

## Alternative: source installation

Download the [v1.0.0 source ZIP](https://github.com/wanyy063700/AptCas-Design-Lab/releases/tag/v1.0.0) or clone the tagged source. Use Python 3.12 in a dedicated environment. From the source directory:

```sh
python -m pip install -r requirements-container.txt
python -m pip install --no-deps .
aptcas-browser
```

Open http://127.0.0.1:8765. See the [browser tutorial](docs/BROWSER_STUDIO_EN.md) and [result interpretation](docs/MODEL_SCOPE.md). Assay settings are illustrative, not calibrated. NUPACK is disabled. No mixed-material thermodynamic prediction. NA is not zero.

To build the container locally instead of pulling the published image, run `docker compose up --build` from the source directory; stop with Ctrl+C and `docker compose down`.

## Desktop and CLI

`python desktop.py` opens the original desktop workflow; Tk is needed only for desktop. `--english-labels` provides partial English labels. See the [user guide](docs/USER_GUIDE_EN.md).

```sh
python unified_cli.py --config examples/ATP_27_vienna_quick.json --mode offset --strict-engine --out ATP_MODEL.zip
python unified_cli.py --config examples/ATP_27_variants.json --mode variants --window 1 12 --out ATP_DESIGN_ONLY.zip
```

ZIP output includes config and candidate fingerprints, sequence records, model outputs and checksums. Data sources: [SOURCES.md](SOURCES.md). Inspect an actual [example output](examples/output_ATP_offset/README.md).

## Verification and reproducibility

The v1.0.0 tag points to commit `aafa8944b6dc48ae5c6316f337275e3be7055d09`. Its final [native verification](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47065869261) passed on Windows Server 2025, Ubuntu 24.04 and macOS 15, including a live Linux Chromium interaction test. The [container verification](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47065930124) passed native builds, ViennaRNA and HTTP/ZIP smoke checks on both architectures. The [tagged publication run](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47068249102) rebuilt, tested and published both architecture images and the multiarchitecture manifest.

```sh
python -m pip install -r requirements-test.txt
python scripts/check_release_core.py
python scripts/run_validation.py --out validation_results.zip
```

The release-core check verifies 16 unchanged RC5 Python modules and one version-only module. Historical RC5 Windows acceptance recorded 220 passed and four expected NUPACK skips; this is distinct from the final cloud workflow evidence. `--local-only` is not full acceptance. Software verification does not establish biological prediction accuracy.

Small software benchmark scripts are retained; regenerate cross-target and scaling outputs before plotting historical figures. Paper-level retrospective benchmark data and scripts are maintained separately for rights review and archival. See the [release checklist](docs/RELEASE_GATES.md) and [NAR readiness notes](docs/NAR_READINESS.md).

## License and citation

Original code: [MIT](LICENSE). Third-party libraries and literature-derived data retain separate terms: [notices](THIRD_PARTY_NOTICES.md), [license status](LICENSE_STATUS.md), [ViennaRNA credit](licenses/README.md). The container is distributed for free research use under the applicable separate dependency terms; MIT does not relicense third-party components. Final rights-holder confirmation and comprehensive bundled-component review are not certified by the technical tests.

Software citation: Wan, Y., and Huang, Z. (2026). *AptCas Design Lab*, version 1.0.0 [Computer software]. https://github.com/wanyy063700/AptCas-Design-Lab/releases/tag/v1.0.0. See [CITATION.cff](CITATION.cff). A permanent archive DOI is not yet registered.
