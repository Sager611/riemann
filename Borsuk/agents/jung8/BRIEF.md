# Brief jung8 — n = 8: the near-Jung row (nine contacts near the regular simplex): counterexample or margin

## Context
Read agents/simplex8/proof.md (Theorems A(8) and B, Lemma B, the run-end tie-break, Corollary D, the near-Jung remark), its STATUS.md, notes/beyond.md, notes/r9.md, and nearjung.py, k8hard.py, cellmax2.py. Also LEDGER § Shared and § n = 8, and the n = 8 lines of NOGO.md.
- **ℝ⁸ is the borderline.**
  - A set containing a unit regular 8-simplex splits (Theorem B).
  - The nearest-vertex cells inside Ω₈ = ⋂ B(v_j, 1) have diameter exactly 1. The unit pairs are x_S, x_T with |S| = |T| = 5 and S ∩ T = {j}; the cyclic run-end tie-break separates them.
  - In ℝ⁹ the cells exceed 1 (1.0176).
- **Without the forcing K₉:** contact simplices 1 % from regular (circumradius 0.97–0.985 R₈, minimum edge 0.95–0.97) give contact cells of diameter 1.03–1.06 (numerical). Whether the lost colour forcing compensates is open.
- **K₈ straddling case:** Voronoi cells of V can contain unit pairs (k8hard.py), so the ninth colour must depend on X. Open.

## Goal (one decision)
Does every compact K ⊂ ℝ⁸ of diameter 1 whose nine contacts lie within δ of a regular simplex split into 9 parts, for some explicit δ > 0?
- **Falsify first.**
  - Build exact finite sets near the regular configuration: contacts plus two-level points of x_S type and their perturbations, with rational or quadratic-field coordinates and exact distances. Design them so that every 9-colouring creates a unit monochromatic pair.
  - Test 9-colourability with kissat.
  - UNSAT plus DRAT (drat-trim) plus an exact distance check is a disproof of Borsuk in ℝ⁸. Report it at once: first line DONE, the files, and a one-script check.
- **Otherwise prove a uniform margin:** an X-dependent rule (perturbed cells with a tie-break, or power cells) valid on the whole δ-neighbourhood, with an exact or interval certificate and the δ it covers.
- **What each outcome decides:**
  - a certified counterexample settles n = 8 (Lean check of the certificate follows);
  - a margin discharges the top of n = 8's last row with explicit δ;
  - a clean negative parks the lead with a reopen trigger.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes; label what fails (rule, relaxation, candidate, family).
- Get fresh reviewer verdicts; use exact or interval certificates.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes, computations only).
- Window: until 2026-12-06 10:00 UTC.

## Redirect (review 2026-12-04_1212)
- First, get a fresh reviewer verdict on R8 (compactness).
- If R8 holds, the near-Jung neighbourhood is not a disproof region. Work on an explicit δ₀ only if it decides a named adjoining row.
- **New node: the K₈-straddling case in ℝ⁸** (Corollary D; k8hard.py): sets containing a regular 7-simplex V of edge 1, with points strictly on both sides of its hyperplane, outside the qualitative neighbourhood.
  - Use rigidity constraints on both sides of the clique hyperplane, then exact colouring (kissat + DRAT).
- **Decision:** a non-9-colourable exact set settles n = 8; otherwise a margin, or an exact barrier for the family.
