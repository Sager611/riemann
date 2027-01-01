# Result

**Certified:** One buffered body violates every `R_n` in FINITE.md §R with fixed omission `k=2`. Its 24 designated pairs cover every sector start in [0°, 240°] at width 120.04°, so both sectors `k=0,1` are bad for every residue.

- `witness.json`: 48 sites as `[x,y,h,bearing_deg]`, `r=.322`, `g=.300`, plus the implicit extreme contact triangle encoded in `check.py`.
- **Certified:** Designated lengths ≥ .99992019; all distances involving a site ≤ .99998981; norm² ≤ `r−1e−6`; heights ≥ `g+1e−5`. Contact–contact distances are at most 1, with two equal to 1.
- **Certified:** First, last, and consecutive chain inequalities have at least `1e−5` degrees of slack; endpoint order and within-pair spans are strict. Replay: `python3 Borsuk/agents/helpers/arcrcover/check.py`.
- **Numerical:** `search.py` found the fit at `m=24`, restart 0; stopped on that fit. No narrower-width search was needed.

Scope: this refutes §R's sufficient inequality, not rule C or Borsuk's conjecture.
