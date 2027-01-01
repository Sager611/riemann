**Certified: all eight outward tiles are ready.** `tiles.hpp` implements `rings::tiles()` in `rotmerid/tiles.tsv` order, without the supertile. Each tile has 512 Pareto pairs per pole and 128 north support bands. Reflect the bands axially for south.

**Certified scale:** (D=10^9). Maximum absolute finite exported integer: **591205829922**. **1000000000000000** is logical (+infty), never a finite cap. Pair coordinates retain (u=a/s, v=b/t) for (age b), rather than the pilot's section-equivalent sorting.

**Certified evidence.** `generate.py` uses fractions, Taylor bounds and integer roots; `ring_boxes.tsv` records internal ring bounds. `ROUNDING.md` gives the rounding argument. `audit.py` independently encloses the angles and checks exported bounds on 1,672,060 feasible pole/grid cells and 1,024 support bands. Mutations that round ratios down, clip infinity, or shrink support bands were rejected. `audit.log` records byte-identical regeneration and the strict C++17 smoke test.

**Replay:** `bash Borsuk/agents/helpers/rotstrips/replay.sh --generate`.

**Scope:** Certified relative to the pilot's meridian inequalities and same-cell chord reduction. No Haar integral or body-wide sign claim.
