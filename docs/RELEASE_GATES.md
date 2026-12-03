# Release gates: version 1.0.0

- [x] RC5 core baseline hashes preserved; version-only change permitted by the release check.
- [x] Software citation authors confirmed: Youyang Wan and Zipei Huang.
- [x] Historical RC5 Windows computational report: 220 passed, 4 expected skips.
- [x] Final 1.0.0 cloud verification on Linux, Windows and macOS; live Linux browser interaction ([run](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47065869261)).
- [x] Final 1.0.0 amd64/arm64 builds, ViennaRNA and HTTP/ZIP checks ([run](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47065930124)).
- [x] Source tag `v1.0.0` points to tested commit `aafa8944b6dc48ae5c6316f337275e3be7055d09`; stable release published.
- [x] GHCR multiarchitecture image published ([run](https://github.com/wanyy063700/AptCas-Design-Lab/actions/runs/47068249102)); `ghcr.io/wanyy063700/aptcas-design-lab:1.0.0`, manifest `sha256:94c352d80a7f675021ab0e4be17e5e04d99d3d1f3faf840c86ac3e7b7920a67c`.
- [x] Public source repository, English documentation and sample input/output.
- [ ] Independently verify anonymous pull and a fresh end-user run; owner reports public package settings completed.
- [ ] Final confirmation of exact copyright holder, source/data rights and applicable bundled license notices; not established by passing CI.
- [ ] DOI archive and independently reproducible paper benchmark bundle with appropriate rights.
- [ ] NAR comparable-tool analysis and proposal.

The versioned release was published on 2026-12-03. This checklist lives on the documentation branch (main) after the release; the original v1.0.0 tag and its image manifest are not changed. A DOI has not been registered.
