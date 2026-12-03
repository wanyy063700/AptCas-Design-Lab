# Release gates: private RC5 staging

- [x] RC5 core byte hashes preserved.
- [x] Historical RC5 Windows computational report: 220 passed, 4 expected skips.
- [ ] Owner verifies exact copyright holder, CITATION.cff authors, source and data rights, all bundled license notices.
- [ ] Native GitHub verification on Linux/Windows/macOS; browser manual acceptance remains separate.
- [ ] Native amd64/arm64 container builds, real ViennaRNA, HTTP/ZIP smoke checks.
- [ ] Tag corresponding to verified source; no overwrite of released tags. Publish after owner consent, record GHCR digest, check anonymous pull and operation.
- [ ] Public repository, English documentation, sample input/output, versioned release.
- [ ] DOI archive and independently reproducible paper benchmark bundle with appropriate rights.
- [ ] NAR comparable-tool analysis and proposal.

This staging package still reports 1.0.0rc5. A subsequent final 1.0.0 release requires version metadata updates, core manifest regeneration for the version-only change and relevant revalidation. Do not represent RC5 results as a test of an untested final release. No public upload or DOI has been made.
