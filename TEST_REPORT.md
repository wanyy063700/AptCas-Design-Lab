# RC5 verification report (interactive browser revision, 1.0.0rc5)

Actual final Linux pytest: **217 passed, 7 skipped, 0 failed (18.09 s)**. Three skips require ViennaRNA (not installed here), four are NUPACK license-disabled. `qa/rc5/pytest.log` contains the actual skip reasons. The new actual ViennaRNA browser-continuation test will run when the engine is available in the owner's Windows environment. No current Windows, macOS or Docker execution is claimed.

## Verified

- Existing 16 scientific Python modules match RC4 byte for byte; only `aptcas/__init__.py` changes version metadata. The new adapter calls the existing `BatchPlan` and export functions.
- Real local HTTP API tests: reference/offset/variants preview, 883 ATP variants versus original `screen`, 154 ATP mismatch records across 50/50/50/4 batches versus original `screen`, cumulative filters/pagination, 5′ tail and existing-edit inheritance, strict reference-region containment, native BatchPlan parity, parent identity validation, explicit replacement/reset, old HTTP interface compatibility, nested export hashes, and large integer counts.
- Browser adapter large design-only benchmark: artificial sequence, 6,442/6,442 records, seven completed batches (6 × 1,000 + 442), zero duplicate design fingerprints, every batch archive checksum matched. This is full sequence generation plus export, not 6,442 external-engine calculations or a biological experiment.
- Independent public-case validation repeated: 1,177 offset records, 7,466 dose points and 883 ATP design-only variants. The previous model and local NN scope are unchanged.
- Node JavaScript syntax check; Chromium offline DOM event test with adapter-generated response fixtures (not native navigation): real drag 5–10, selection application, count display, next-batch interaction and parent selection. Three actual offline screenshots are in `qa/rc5/dom/`. Native HTTP browser navigation was attempted but blocked by the environment administrator; actual user browser navigation/download remains to be checked.
- Wheel build, install into a clean target directory, installed package version and local HTTP/HTML/example-resource availability verified.

## Boundaries and release gates

Local application only. Session history is temporary and bounded (100 batches or about 128 MiB archives; one completed batch can cross the byte threshold). Export before reset/shutdown. Task history archive is not a resumable checkpoint. Mixed-edit preview can return an explicit lower bound. Direct reference-window indels use start coordinates; use parent mode for strict region containment. External-engine jobs ≤100 per batch; no whole-task 5,000 record ceiling inside the history capacity. No new core scientific model. RC4 Windows evidence is historical, not RC5 evidence. Full Windows real-engine and manual browser tests, Docker build/run, macOS, external biological benchmarks, final licensing and public publication remain pending. NAR invitation or acceptance is not implied. See `docs/BROWSER_STUDIO_EN.md` for exact procedure.
