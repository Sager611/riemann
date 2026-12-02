# Brief open3b — n = 4: the three-contact crux after Lemma X

## Context
Read Borsuk/agents/open3/CRUX_AFTER_X.md and STATUS.md, Borsuk/agents/crux/CRUX_STATE.md, and Borsuk/LEDGER.md.
- **Lemma X is false** (certified): an exact 435-point crux set over ℚ(√3) defeats TRI2 for every choice. It is itself 3-colourable, so the rule dies while the crux does not.
- **Compactness principle** (proved). Compact Open3 ⟺ there is T* < 1 such that every finite admissible three-contact set (r ∈ [3/10, 1/3]) has a 5-colouring whose monochromatic pairs are all ≤ T* apart. Numerically T* ≈ 0.92–0.97.
- **Proved tools:** S120, D3E (finite cases), Theorems SR/FS (singular closures), Theorem E (virtual edge), barriers B1–B6, and the band barrier (contacts+frame rules have margin < 2.01 %).

## Goal
A new X-dependent rule that 5-colours every finite admissible crux set with a uniform margin T* < 1: first at r = 1/3 (equilateral contact triangle), then on all of Open3.
- Falsify first: agent cex4 is your exact adversary (coordinate in Borsuk/agents/crux/PAIR.md, section "open3b").
- Alternatively, an exact obstruction: a finite admissible set whose best 5-colouring has margin ≥ 1, i.e. a counterexample.
- Target one precise lemma at a time; prediction and stop trigger first; reviewer verdicts.
