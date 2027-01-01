# Corrected rotation interval checker

**Certified, conditional on the supplied geometric reduction:** all eight signed-risk upper bounds are negative at depth 16. The weakest is tile 1: `-5921459035346099396266688512 / 2^94` (about −0.29895728), for six times the unnormalized chamber integral. No deeper run was needed.

- **Certified correction.** `integral.cpp:90–101` includes all Gram diagonals in the lower bound and checks exact conversion. Lines 334 and 338 apply `dn` to both negative priority endpoints. No further enclosure defect was found in the reviewed paths; see `AUDIT.md`.
- **Certified Gram audit.** `gram_audit.cpp` uses independent exact integer formulas to verify every split, all 16 Gram entries, both bounds and the volume on all 65,536 leaves. Gram fingerprint: `83b5240f22bacdf9`.
- **Certified replay.** `numerators.txt` records all eight exact numerators, leaf counts and fingerprints. Strict binary64 and a strict ASan+UBSan build reproduced every row with no sanitizer diagnostics (`replay.log`).
- **Replay:** `bash Borsuk/agents/helpers/rotfix/replay.sh`. This is the corrected checker; do not use the prior sums.
- **Scope.** Assumes strip and support-band coverage, the Haar chart and signed-risk comparison, and the complementary support lower bound (e.g. constant width one). It does not certify the body-wide reduction.
