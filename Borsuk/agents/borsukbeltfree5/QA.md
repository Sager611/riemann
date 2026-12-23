# Verification

- Exact replay (Python ≥3.12): `python -B -O Borsuk/agents/borsukbeltfree5/check.py` → [EXACT](EXACT.txt). No numerical tolerances or disabled assertions; interval endpoints are rational. Each claimed equality has a geometric identity in [the proof](REVIEW_REQUEST.md); the replay encloses equalities and proves all remaining inequalities strictly.
- Manual geometry check: perturbations stay within the strict lens slack; the two exclusive witnesses delete opposite endpoint colors; each edge is individually legal and their center choices disagree. The unfrozen cover changes the protected slab assignment, not the contacts. The all-cross-active control fails the score-normal alignment, while the two-triangle control can conflict under a tie.
- Lean: `lake env lean -j 1 -DwarningAsError=true Borsuk/agents/borsukbeltfree5/Coupled.lean` → [LEAN](LEAN.txt). Only standard axioms printed. This checks scalar elimination and path/lift controls, not the paper geometry or the compact transfer.
- Parent replay: `python -B -O Borsuk/agents/borsukaperture5/check.py` → [exact](PARENT_EXACT.txt). Both parent Lean files checked with warnings as errors; [Aperture axioms](PARENT_LEAN.txt). See [scope audit](AUDIT.md).
- Strict type and lint checks passed. Independent review requested.
