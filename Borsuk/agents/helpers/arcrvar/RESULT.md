# R_n variable-triangle pilot
**Numerical:** All 12 cells have replayed feasible witnesses above .9999. Best designated minima range from .999998877840 to .999999177217. This tests R_n, not rule C.

| n | [.322,.3277], g=.30 | [.3277,.331], g=.29 | [.331,1/3], g=.285 |
|---:|---:|---:|---:|
| 4 | .999999162598 | .999999177217 | .999999021686 |
| 6 | .999999041501 | .999998962633 | .999999096034 |
| 8 | .999998921876 | .999998951384 | .999998895951 |
| 12 | .999998904568 | .999998877840 | .999998890853 |

**Numerical evidence:** `pilot.py` ran four fixed-omission and eight varied-omission starts per cell, including three max-gap edge starts. `replay.py` independently recomputes distances, norms, heights, triangle and windows from 36 saved witnesses. Fixed omissions crossed .9999 in 11/12 cells (miss: n=12, upper slab); varied omissions crossed in all 12.
- `pilot.tsv`: winning omission, r, g, contact gaps, signed residuals (nonpositive is feasible), and restart per cell. For the winners, every site-related squared residual is ≤−2e−8 up to float rounding; edge contact residuals can round to +2.3e−16.
- `best.json`, `structured.json`, `varied.json`: keyed by `n-slab` with slabs numbered 0–2. Sites are `[x,y,h,bearing_deg]` in residue order, then increasing non-omitted k, then consecutive pair endpoints. Contact bearings are 0, gap0, gap0+gap1 in the planar coordinates.
- Strongest: n=4, middle slab, word 1101, r≈.329345157, gaps ≈(119.149538°,119.665630°,121.184832°). Weakest cell winner: n=12, middle slab, word 222222222222, r≈.327915739.
- Replay: `uv run --no-project --with numpy python Borsuk/agents/helpers/arcrvar/replay.py`.

**Doubt:** Floating-point witnesses are not certificates. Neither the misses nor the near-unit successes give a uniform bound, an optimization gap, or a failure of rule C.
