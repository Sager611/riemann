# rotlow

**Certified, conditional on the axial reduction:** all 32 tiles covering r=R²∈[.300,.314] have strictly negative signed upper integrals at ρ=1. The weakest is tile 1: `-3013106662350159505568825344 / 2^94` (≈−0.152123), witness `af50086d594dd923`. Values bound six times the unnormalized chamber integral.

- **Certified unresolved at this mesh:** 8-tile upper numerators were nonnegative on tiles 1 and 5, not counterexamples (`fixed8.log`). Quartering both angular parameters, retaining the radius cut at .307, resolved all tiles (`32/parameters.tsv`, `fixed32.log`).
- **Certified checks:** `audit32.log` covers 4,523,594 feasible chord grid cells per pole and 4,096 support slabs; all three inward-bound mutations were rejected. `masked32.log` checks all 65,536 chamber-leaf Gram bounds, the inward negative-endpoint regression, matching isolated tile 32, and rejection of an unresolved one-leaf mask. UBSan reproduced all 32 numerator/witness pairs (`sanitize32.log`).
- **Certified replay:** from this folder, run `bash replay.sh 32 generate`, `bash replay.sh 32 audit`, `bash replay.sh 32 fixed > fixed32.log 2>&1`, then `bash replay.sh 32 tests`. `SHA256SUMS` passed after both regenerations (`hashes.log`). Apple Clang arm64 strict FP, single-threaded; peak 209 MB including sanitizer compilation.
- **Scope:** `AUDIT.md` records the θ/g, root, and r-independent 25K²/2 clamp checks. Contact geometry, width-one support reflection, the Haar chart and the reduction to W are premises, not proved here. No claim below .300.
