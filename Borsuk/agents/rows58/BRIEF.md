# Brief rows58 — n = 5–8: the proof frame by contact rows, with each dimension's open window

## Context
Read LEDGER § Shared and § n = 4–8. Also agents/lean4/Borsuk4Obligations.lean (n = 4 reductions), agents/simplex8/proof.md (Theorem A(n), n = 3..8), agents/ub/M1.md and agents/chords4/LAYER.md (union bound), agents/p7cert/ (contact cells), agents/crux/SR_note.md.
- **n = 4 frame:** rows by contact number m on r (squared circumradius, diameter 1):
  - low regime by central cones for r < 3/10 (Lean);
  - union bound to 0.3042;
  - top rows by contact and power cells;
  - Open3, Open4, Open5 in the middle.
- **n = 5–8 have no such frame,** so each dimension's open window is unknown.

## Goal
For each n = 5, 6, 7, 8:
1. **Reduction** (paper, exact): Jung r ≤ n/(2(n+1)); contact normal form (m affinely independent contacts, 2r ≤ 1 − 1/m); rows m = 3..n+1 with their r-ranges.
2. **Low regime:** prove that the central simplex cones split every set with r < r₀(n).
   - Orchestrator's candidate, unverified: the cone diameter is governed by the angle between the centroid directions of the two halves of a facet's vertex set.
   - This gives cos θ_n = −n/(n+2) for n even and −√((n−1)/(n+3)) for n odd, and r₀ = 1/(2(1 − cos θ_n)): 3/10, 0.2929, 2/7, 0.2818, 5/18 for n = 4..8.
   - Falsify first (the maximum angle over the whole facet cone), then prove.
3. **Union-bound room** (Haar-random central simplex fan, E₁ = expected number of bad cells):
   - Compute it numerically on adversarial sets for each n.
   - Transfer M1-T and Theorem L where they apply.
   - Certify only to cross a threshold named in advance (a row boundary: 1/3, 3/8, …).
4. **Top row for n = 5–7** (all n + 1 contacts near Jung): Theorem A(n) has a strict margin at the regular simplex. Certify a threshold r₁(n) below Jung down to which contact cells (P7Cell type) split. n = 8 belongs to jung8.
5. **Output for each n:** a LEDGER-ready table (regime | rule | status | evidence) and the open middle window, naming the hardest row.
- **Decision:** which dimension has the smallest open window, and which row is its crux. This sets the next allocation for n = 5–8.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes; label what fails (rule, relaxation, candidate, family).
- Get fresh reviewer verdicts; use exact or interval certificates.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes, computations only).
- Window: until 2026-12-06 10:00 UTC.

## Refocus (review 2026-12-04_1212): n = 5 owner
1. Finish P-LOW (LOW.md, reviewer verdict); lean58 needs r₀(n).
2. Drop P-TOP and P-UB. Near Jung every n splits qualitatively by compactness (agents/jung8/R8.md).
3. **Node: n = 5, three-contact endpoint r = 1/3** (contacts a unit equilateral triangle).
   - Use the equilateral contact plane to seek a 6-colouring rule with a uniform margin T < 1 for all such sets, proved or certified.
   - Then test its stability off the endpoint (r < 1/3).
   - Falsify first: adversarial exact sets that lower the margin. The n = 4 analogue is T* ≥ 0.9028 for 5 parts (agents/cex4).
- **Decision:** a uniform margin at r = 1/3 that survives to r < 1/3 opens a proof route for n = 5's three-contact row; a certified margin ceiling ≥ the rule's threshold is an exact barrier.
