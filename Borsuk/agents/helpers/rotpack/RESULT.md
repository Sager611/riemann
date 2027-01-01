# FORM I exact replay

**Certified:** All 49 geometry rows, all 58 dual balances and mass 1 pass. Rank is 56; min y > 0.00124487, min z > 0.000000212835, and the clipped objective upper bound is < −1.79991484. All 15 negative mutations were rejected for their expected reasons.

Replay from the repository root: `python3 -B Borsuk/agents/helpers/rotpack/check.py` (no `-O`). An isolated copy of the seven replay files took 1.749 s; monitored peak RSS 26 MB. Python standard library only.

- **Certified inputs:** `data.py` pins the SHA-256 of the single `raw.json`, fixes contraction at exponent 8, and checks the ordered vertex, difference and sum labels. Both checks use the same projected midpoints and the counts in `inputs.json`. Source copies and source-row alignment matched before provenance metadata was stripped.
- **Certified geometry:** `geometry.py` checks `witness.json` with integer intervals. The 25 omitted support pairs have unit length by construction; all 1,200 other pairs are checked. Nonzero contact vectors sum to zero, so their norms give positive balancing weights. Each claimed J chord is in a distinct strict coordinate-max cell; shortening within its segment preserves the checked inequalities.
- **Certified dual:** `dual.py` reconstructs the rational orbit and harmonic rows, solves and substitutes every equality, and bounds the clipped exponential outward. The shared counts are lower bounds for J, not claims of its exact value. The seven degrees are witness support, not a spectral truncation.
- **Certified mutation coverage:** `check.py` exercises raw hash, exponent, even and out-of-range degrees, direction order, midpoint, support mask, shared count, witness endpoint, duplicate cell label, cell tie, contact sign, both dual signs, and the radius cutoff.

**Scope:** The replay checks finite geometry and algebra for FORM I as defined in `Borsuk/agents/borsukten4/CERTIFICATE.md`. Its use assumes the stated Haar-row formulas and J definition; J does not require chord–contact compatibility. It does not settle the rotation conjecture.
