# Winding pilot

**Numerical: no witness at .9999.** Best feasible designated minimum: **.978491855367**, short by **.021408144633** (q=5, r=.322, two maximal contact gaps, owners 22212, start 6).

- **Numerical:** `TABLE.md` gives the best actual lengths for all 32 cells; `starts.csv` records all 256 starts. Both required shapes, four radii and eight owner patterns per cell were tested.
- **Numerical:** `winding.py` enforces order on the lifted line, wraps to a₀+2π(q−1), allows seam ties and coincident sites, and repairs candidates before measuring lengths. `best.json` is the strongest subthreshold configuration.
- **Numerical:** independent scalar `replay.py` reproduces the score and checks winding, every distance, the common ball, the height gate and the designated owner inequalities. Directional gradient and wrong-wrap checks also passed.

No uniform bound follows. Local optima, untried owner patterns and intermediate contact triangles remain untested. Stopped at the prescribed pilot.
