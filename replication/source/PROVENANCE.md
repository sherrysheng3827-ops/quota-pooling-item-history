# Version history and verification

## Research records

The research freeze is dated 15 December 2026. Its main archive and both embedded archives were checked against all three original SHA-256 manifests before selecting material for distribution.

| Original object | Original SHA-256 |
|---|---|
| Research freeze | `5e5170292ba49521d54c9489d801b4b41355d689458589d2be3cc978812f5f60` |
| Quota archive | `393a451b036228c5827a2cc3e155c72751bc6e497dc9d59162f0a7a3676679ea` |
| Composition archive | `0512806ac5ed7dcf2d9bb5bb301a3b2e0ceedbf16967615e42456896bdfc6c97` |

These digests identify the earlier research objects. To check the distributed files use the current `SHA256SUMS` and `run_aggregate.py`.

## Publication preparation

- All root-level Python and CSV files from the freeze were retained byte for byte. Article drafts, production artwork, editorial records and earlier document-formatting material were excluded.
- In the quota and composition archives, the original programs, numerical inputs, result files, design records and locks retain their exact bytes. The two introductory READMEs were replaced with English instructions for this manuscript. A draft editorial note was omitted from the composition archive. The quota archive adds an English translation of the existing holdout plan. The Chinese original remains authoritative.
- The nested manifests were regenerated after these documentation changes. The SHA-256 digests of the two distributed ZIPs therefore differ from the original object digests. ZIP timestamps are packaging metadata. Dates and hash records for the research stages are inside the source files.
- The `horizon/` directory adds aggregate data and the original replay program for S19. The frozen 1,200-row extension contains A/B results for 20 paired weeks, three quota rates and ten cycle lengths. The 30-row file summarizes these by rate and length. The reference lookup table contains aggregate estimates and phase or panel digests, without customer or item lists.
- The top-level replay driver in this folder makes working copies, runs the archived programs, and checks their numerical output. Keep byte-level files unchanged, including original line endings. A line-ending conversion can invalidate a recorded digest without changing visible text.

## Local design locks

For the A/B holdout the checks use `quota.zip` members `holdout/raw/out/lock.json` and `holdout/run_lock.json`, containing 5 and 13 entries respectively. For D/F the checks use `composition.zip` members `initial/analysis_lock.json` and `analysis_lock.json`, containing 9 and 11 entries. The first D/F lock resolves changed files under `initial/` and shared, unchanged files in the archive root. All 38 entries refer to archived source content, and some files occur in more than one lock.

## Check performed

The aggregate replay completed on CPython 3.12.16, NumPy 2.3.5 and pandas 3.0.1. The 15 entry points regenerated 28 CSV files. The largest absolute difference in the numerical fields was zero on the test system. Results are compared as data to accommodate differences in text serialization on other systems.

The replay starts at the released level of aggregation. It cannot verify omitted event-level records, repeat model fitting, recover historical customer masks or reconstruct cluster assignments from personal identifiers. The score-panel procedures are included for methodological inspection.

