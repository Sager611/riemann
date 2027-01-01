# PASS — both gap inputs

**Proved, conditional on the geometric inputs:** At ξ=1/100000, the new exclusions and signed bound are valid in the stated upper-radius band for both h=.068 and h=.1248. No invalid strengthening found. This does not cover the lower-radius branch.

- **Proved:** [AUDIT.md](AUDIT.md) checks the correction, p-bin coverage and cuts, per-rival caps, nonzero divisors, unresolved branches, saturation, ties and signed charging, both poles, tile partition and outward rounding.
- **Certified (recorded-row arithmetic):** Independently checked source digests and aggregated `../rotlinear/target-weak.log` and `../rotlinear/target-sharp-d19.log`. Both require subtiles 9–16; worst tiles are 2 and 9 respectively. Haar upper bounds are strictly below −.24542 and −.09335 respectively.
- **Scope, low severity:** `check.py` aggregates transcripts; it does not authenticate tile data or recompute leaf enclosures. The bounds assume genuine fixed rows from strict IEEE binary64 replay. No full replay was run here. The .1248 case additionally needs the sharp face-gap proof; .068 does not.
