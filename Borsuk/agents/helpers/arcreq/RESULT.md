# Equilateral Rₙ pilot
**Numerical:** All 24 best witnesses are feasible on replay and exceed .9999. The smallest achieved minimum was .999999800878 (n=12, r=.3277, g=.29, omit 222222000000); the largest was .999999886259 (n=4, r=.331, g=.29, omit 2221).

**Numerical evidence:** Eight restarts per cell. In every cell both the all-2 omission word and at least one varying word attained >.9999. Overall 177/192 starts cleared .9999; the other 15 returned feasible lower bounds down to .990943248053. Only the best witnesses are exported.

- `cells.tsv`: best result per cell; `cells/nN-I.tsv`: its eight trials and best row, with I the 1-based slab index in the brief. Residuals are minimum slacks (positive is feasible), using squared norm, height, degrees, and ordinary distances, respectively.
- `witnesses.json`: one record per cell, with Cartesian `[x,y,u,v]` sites. Traverse residues j ascending and sectors k ascending, skipping digit j of `omission`. Each consecutive pair of sites is designated; bearing is atan2(v,u). Contacts are implicit: sqrt(r) at planar bearings 0°, 120°, 240°, with u=v=0.
- `pilot.py`: analytic-gradient hinge, bounded polar search, and feasible contraction before ranking. No loss-based feasibility inference. `replay.py`: separate Cartesian checks of every stored winner and its TSV row.
- **Numerical buffers:** Over the 24 winners, norm² slack ≥2.27e−8, height slack ≥1.99e−8, and window slack ≥1.14e−5°. Site–site and site–contact distance slacks are ≥1e−8; contact–contact equality is allowed at r=1/3.

Replay: `uv run --no-project --with numpy --with scipy python Borsuk/agents/helpers/arcreq/replay.py`. Replace `replay.py` with `pilot.py` to regenerate, under the resource gate.

**Doubts:** Floating-point feasibility, not interval certification. These are lower bounds for the stated cells only, not a result about rule C.
