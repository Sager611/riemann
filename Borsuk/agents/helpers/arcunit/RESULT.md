# Result

**Certified:** At r=.322 and g=.30, the 24 normalized pairs attain Rₙ=1 in [FINITE.md §R](../../borsukchain4/FINITE.md#r-two-bad-sectors-per-residue) for every n≥1 and every residue list. One diameter-one body blocks both sector starts s and s+120 for every s∈[0,120), with fixed omission 2.

- `witness.json` supplies exact decimal preimages. Midpoint normalization moves each endpoint by <10⁻¹² and makes each designated length exactly 1.
- `check.py` certifies >10⁻⁷ clearance after normalization for the ball, gate, site–contact and cross distances, window bounds and overlaps. The starts cover [0,240] with strict slack at width 120.04. Fixed contact equalities are unchanged.
- Replay passed: `python3 -O Borsuk/agents/helpers/arcunit/check.py`. `ERROR.md` gives the perturbation, contact and coverage arguments.
- **Numerical:** `fit.py` succeeded from the seed without restarts. Maximum squared-length residual was 2.22×10⁻¹⁶ before exact normalization.

Scope: this settles the value of the §R test on the slab containing r=.322; it does not refute rule C or settle Borsuk’s conjecture. No independent review.
