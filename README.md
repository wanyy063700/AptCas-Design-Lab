# AptCas Design Lab

**Version 1.0.0 — private release preparation (not yet released)** · Research software · MIT (original code)

**Software authors:** Youyang Wan and Zipei Huang.

AptCas provides constraint-guided aptamer–blocker design, conditional thermodynamic and competitive binding analysis, sequence-level CRISPR compatibility, interactive parent refinement and reproducible exports. It is not a validated clinical assay, kinetic release predictor or Cas activation predictor.

## Quick start: local English browser

Python 3.12 is the tested RC5 baseline environment. From the source directory:

```sh
python -m pip install -r requirements-container.txt
python -m pip install --no-deps .
aptcas-browser
```

Open http://127.0.0.1:8765. Load ATP offset, ATP variants, OTA offset or Thrombin offset; preview and calculate. For an 18-candidate ViennaRNA example, load ATP Vienna quick. See [browser tutorial](docs/BROWSER_STUDIO_EN.md) and [result interpretation](docs/MODEL_SCOPE.md). Assay settings are illustrative, not calibrated. NUPACK is disabled. No mixed-material thermodynamic prediction. NA is not zero.

## Container (recipe; image not yet published)

With Docker Compose installed:

```sh
docker compose up --build
```

Open http://127.0.0.1:8765. Stop with Ctrl+C and `docker compose down`. ViennaRNA 2.7.2 is included in the container recipe. The RC5 baseline passed native amd64 and arm64 builds and real-engine HTTP smoke tests; version 1.0.0 requires revalidation before release. The service is single-user/session-local and port publication is restricted to host loopback. Export before stopping; never expose this service publicly. See [deployment and release status](docs/NAR_READINESS.md).

## Desktop and CLI

`python desktop.py` opens the original desktop workflow; Tk needed only for desktop. `--english-labels` provides partial English labels. See [user guide](docs/USER_GUIDE_EN.md).

```sh
python unified_cli.py --config examples/ATP_27_vienna_quick.json --mode offset --strict-engine --out ATP_MODEL.zip
python unified_cli.py --config examples/ATP_27_variants.json --mode variants --window 1 12 --out ATP_DESIGN_ONLY.zip
```

ZIP output includes config and candidate fingerprints, sequence records, model outputs and checksums. Data sources: [SOURCES.md](SOURCES.md). Inspect an actual [example output](examples/output_ATP_offset/README.md).

## Verification and reproducibility

```sh
python -m pip install -r requirements-test.txt
python scripts/check_release_core.py
python scripts/run_validation.py --out validation_results.zip
```

`--local-only` is not full acceptance. Two manually dispatched GitHub Actions workflows prepare native validation and native amd64/arm64 container builds. RC5 baseline cloud validation passed on Windows, Linux and macOS ([run #2](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47056115603)), including a native Linux browser smoke test. Native amd64 and arm64 container tests passed ([run #1](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47060192026)). Historical Windows RC5 acceptance: 220 passed and four expected skips. These are RC5 results, not final 1.0.0 acceptance. The release-core check verifies that the 16 other core Python modules are unchanged and the version module differs only in version metadata. Small software benchmark scripts are retained; regenerate cross-target and scaling outputs before plotting historical figures. Paper-level retrospective benchmark data and scripts are maintained separately for rights review and archival. See [release checklist](docs/RELEASE_GATES.md).

## License and citation

Original code: [MIT](LICENSE). Third-party libraries and literature-derived data retain separate terms: [notices](THIRD_PARTY_NOTICES.md), [license status](LICENSE_STATUS.md), [ViennaRNA credit](licenses/README.md). Software citation authors are recorded in [CITATION.cff](CITATION.cff). Cite the actual version used. Copyright ownership, source/data rights, third-party redistribution review, final validation, public release and archive DOI remain pending.
