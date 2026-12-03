# NAR readiness — version 1.0.0

Target: stand-alone application, NAR Web Server Issue. See https://academic.oup.com/nar/pages/Submission_Webserver . Proposal approval precedes manuscript submission. Technical verification and publication do not guarantee editorial acceptance.

## Verified release

- Authors: Youyang Wan and Zipei Huang.
- [Released source](https://github.com/wanyy063700/AptCas-Design-Lab/releases/tag/v1.0.0), immutable source tag commit `aafa8944b6dc48ae5c6316f337275e3be7055d09`.
- [Final native verification](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47065869261): Windows, Linux, macOS and live Linux browser interaction passed.
- [Final native container verification](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47065930124): amd64 and arm64, ViennaRNA 2.7.2, HTTP and 18-candidate smoke tests passed.
- [Tag-based container publication](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47068249102): both architecture pushes and manifest publication succeeded.
- Container: `ghcr.io/wanyy063700/aptcas-design-lab:1.0.0`; manifest digest `sha256:94c352d80a7f675021ab0e4be17e5e04d99d3d1f3faf840c86ac3e7b7920a67c`.
- The repository is public. Anonymous registry pull and a fresh end-user run still need independent confirmation.
- Sixteen RC5 core Python modules are byte-identical; aptcas/__init__.py differs only in version metadata. No V2.0 algorithm upgrade.

Start using `docker run --rm -p 127.0.0.1:8765:8765 ghcr.io/wanyy063700/aptcas-design-lab:1.0.0` and open http://127.0.0.1:8765 . Do not expose the local service to the internet.

## Scientific evidence and outstanding editorial work

Historical RC5 Windows owner report: 220 passed, four license-disabled NUPACK skips. ATP retrospective analysis, 5,000-sequence ViennaRNA ranking and OTA measured-affinity-input competition benchmark were performed separately. They do not establish prospective release accuracy or Cas activation. Raw experimental workbooks, manuscript and private reports are not included here.

Review exact rights ownership, source/data permissions and bundled-component notices separately from technical acceptance. NAR archival and comparative-tool evidence remain pending. See [release gates](RELEASE_GATES.md) and the [NAR data policy](https://academic.oup.com/nar/pages/data_deposition_and_standardization).
