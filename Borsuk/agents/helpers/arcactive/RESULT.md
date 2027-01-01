# Active-gate Rₙ pilot

**Certified:** The owner-activated Rₙ ≤ .9999 test fails for n=3,5,8,12 at both r=.322 (extreme triangle, gate floor .300) and r=1/3 (equilateral, floor .285). Each of the eight cells has a strict witness with every designated length >.999995.

| n | r=.322: minimum length ≥ | r=1/3: minimum length ≥ |
|---|---:|---:|
| 3 | .999995582578 | .999995973328 |
| 5 | .999995256796 | .999995109662 |
| 8 | .999995005747 | .999995036964 |
| 12 | .999995000099 | .999995000865 |

- **Certified:** `witnesses.json` and `replay.py` check strict nearest ownership and window membership, the radius and every distance cap, and an anchor longer than .999965 for each used owner. Each window endpoint is at least as high as its owner's lower anchor endpoint, so it remains eligible even if another long edge lowers the true gate. These are not relaxation fits.
- **Numerical:** `search.py` used eight starts per cell with analytic gradients and structured omissions or warm starts. `fits.tsv` logs 64 feasible fits (54 strict); only the eight cell winners have retained coordinates. `losses.json` separately records raw optimizer losses and residuals at the common .999952 target.
- **Scope:** These are lower bounds at eight fixed cells, not upper bounds or counterexamples to rule C.
- Replay: `uv run --no-project --with numpy python Borsuk/agents/helpers/arcactive/replay.py`.
