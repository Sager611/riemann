# P* seam/start pilot

**Numerical:** Strict witnesses block all prescribed seams and half-step starts for **k=2 and k=3** in both frames (.322 extreme at g=.300; 1/3 equilateral at g=.285). The four replayed minimum long lengths are ≥.99995999989 at T=.9999. Minimum diameter, ball, gate, owner and angular slacks all exceed 2×10⁻⁶ in their respective units, excluding the fixed contact equalities.

**Numerical:** No k=4 witness in 8 restarts per frame (48 trials across all six cells). Best weak losses: **1.28440764×10⁻⁵** (extreme), **1.11183596×10⁻⁴** (equilateral). Those iterates are infeasible; the losses are not bounds.

[TABLE.md](TABLE.md) gives replayed margins. [candidates.json](candidates.json) stores full-precision polar coordinates. [pilot.py](pilot.py) searches; [replay.py](replay.py) independently recomputes all distances, lift inequalities and ownership at 70-digit precision. Replay from root: `python3 Borsuk/agents/helpers/arccompact/replay.py`.

The weak loss admits \(f=x+360^\circ\) and owner ties. The strict witnesses satisfy \(f<x+360^\circ\) and use first-nearest contact priority with no ties at the designated common-owner endpoints. These witnesses concern only the prescribed phase grids, not every start, seam, or grid offset. No universal inequality or compact bridge proved.
