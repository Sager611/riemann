# Brief cex4 — n = 4: falsify the conjecture where proofs fail (crux band)

## Constraints on a counterexample in ℝ⁴
A finite X with diam 1 whose diameter graph is not 5-colourable, with exact coordinates.
- **Proven:**
  - every 6-critical diameter graph in ℝ⁴ has ≥ 11 vertices (L4) and no complete join A ∨ B (L1, D8);
  - M(K₅) is not a diameter graph in ℝ⁴;
  - spherical sets need diametral angle θ ∈ (90°, 131.81°) (Proposition S) and must be K₄-free when θ ≤ 109.47° (Corollary K′);
  - see Borsuk/NOGO.md, notes/p19_orthogonality.md, notes/p20_nonobtuse.md.
- **Numerical, being certified by agents p7cert and simplex8:**
  - contact cells give 5 parts when the squared circumradius r ≥ 0.384;
  - a set containing 5 mutually diametral points (unit regular simplex) has r = 2/5 and splits (cell diameter 0.874);
  - so a counterexample is K₅-free with r ∈ [0.3, 0.384] (r < 0.3 splits by the five central simplex cones);
  - contacts: 3 (r ≤ 1/3), 4 (r ≤ 3/8), or 5 nearly degenerate.
- **Searched without success:** lattices, Weyl orbits, quasicrystal windows, numerical generators (rounds R005–R069). The methodology review (reviews/2026-12-01_2009.md) says: do not enlarge pools without a predicted obstruction.

## Goal
An exact finite counterexample, or exact barriers for whole construction classes.

## Routes
1. **Adversarial growth (CEGAR) inside the band.**
   - Start from the extremal configurations that defeat partition rules (code/p7_adv.py; agent crux's notes in Borsuk/agents/crux/).
   - Loop: SAT lists the 5-colourings of the current X. For one colouring, find a point p in ⋂_{x∈X} B(x, 1) (keeps diameter 1) at distance exactly 1 from points of all 5 colour classes, which kills that colouring. Add p, optionally move points by constrained optimisation that keeps the chosen unit distances, and repeat.
   - In ℝ⁴ a point is fixed by about 4 unit-distance conditions, so killing colourings needs special positions. Find the families where it works, or prove it cannot keep going (barrier).
2. **Graph-first in ℝ⁴.** K₅-free 6-chromatic graphs: generalised Mycielskians of odd cycles, Hajós/Ore compositions of K₅-free pieces, small 6-critical K₅-free graphs from the literature. Screen them by realisability as diameter subgraphs in ℝ⁴ (code/gf_realize.py, penalty minimisation; Schrijver SG(12,4), SG(10,3), SG(8,2) already fail in ℝ⁴). Survivors get exact coordinates, then SAT.
3. **Counting and rigidity barriers.** What edge density can a diameter graph in ℝ⁴ have for diameter 1 with r ≤ 0.384? Bound degrees and neighbourhoods: the neighbours of a point lie on a unit sphere and are pairwise ≤ 1 apart.

Read Borsuk/agents/crux/STATUS.md now and then; crux works on partition rules for the same band.
