WORKING
2026-12-02 00:17 UTC (date -u) — NEW ROLE (orchestrator, review 2026-12-02_0015): independent auditor of the R070 barriers (n8 Lemma T/Q7, graph A_alpha + Lemma V, sph B + V, cex4 B1-B6); output audit.md. Theorem B work below is finished (DONE state of 00:01 kept as record).

## Summary
The regular simplex is exactly critical in R^8, and it is a barrier in every dimension 3..8: a set of diameter D
that contains n+1 points pairwise at distance D always splits into n+1 parts.

## Claims
- **Theorem A(n), n = 3..7 — PROVED.** Inside Omega_n = ⋂_j B(v_j,1) (unit regular simplex), every closed Voronoi cell
  of a vertex has diameter < 1.
  Proof: reduction to a 4-variable inequality (transport bound + integer box bound), then an exact rational branch and bound.
  Reviewer 2026-12-01 23:13 UTC: no substantive gaps.  Code reviewer: CORRECT.
- **Theorem A(8) — PROVED.**
  - Every closed cell has diameter exactly 1.
  - Its unit pairs are exactly (x_S, x_T) with |S| = |T| = 5 and S ∩ T = {cell}, where λ_S = 1/3 on S and -1/6 off S.
  - Proof: the same reduction; the branch and bound runs outside the box |d|_inf <= 1/32, and an exact LP certificate
    covers that box (Φ <= -3|d|_inf).  Same reviews.
- **Theorem B (barrier), 3 <= n <= 8 — PROVED.**
  - Statement: every bounded K ⊂ R^n with diam K = 1 that contains a unit regular simplex splits into n+1 parts of
    diameter < 1.  Equivalently, Borsuk holds for every set attaining equality in Jung's theorem.
  - n <= 7: the parts are K ∩ (cells).
  - n = 8:
    - Tie-break: x_S goes to cell f(S) = min{j ∈ S : j+1 mod 9 ∉ S}, a cyclic run-end, which separates every conflicting pair.
    - Sharpness Lemma B: exact multipliers 3/10 and 1/10, normals of rank 8.
    - Closed parts with K-dependent radii.
  - Reviewer: no substantive gaps.  Novelty scout: NOT FOUND (closest: arXiv:2308.03889, finite sets in R^3).
- **Corollary C — PROVED.**  Every diameter-1 X ⊂ ⋂_j B(v_j,1) of some unit regular n-simplex splits into n+1 parts (n <= 8).
  So every diameter-1 subset of the brief's integer pools (code/an_pool.py) is 9-colourable, and those pools are dead.
  Jung's theorem is not needed, because ⋂_j B(v_j,1) ⊂ B(c, R_n).  Reviewer: no gaps.
- **Corollary D — PROVED.**  Suppose X contains a regular simplex V of edge D with m vertices.
  - If some completion to a regular n-simplex has all added vertices within D of X, then X is fine.
  - m = n: X on one closed side of aff V is fine.  Hence counterexamples straddle the hyperplane of every K_n they contain.
  - m = n-1: X is fine if its projection lies in a wedge of angle arccos(1/n).
  - Reviewer: no gaps.
- **R^9, goal 3 — numerical / structural, no proof.**  No counterexample mechanism found; details in notes/r9.md.
  - The cell diameter is 1.0176 (6+5 pairs).
  - The bad set is a connected 6–5 network with codimension-1 partner sets.
  - The coarse Hall model (one colour per critical neighbourhood) is SAT-colourable up to neighbourhood radius 0.03 and not
    at 0.05.
  - Linear tilted partitions fail already in R^8 (diameter 1.007–1.020).
- **Beyond K_{n+1}, goal 4 — numerical frontier.**  Details in notes/beyond.md.
  - In the K_8 straddling case, Voronoi cells can contain unit pairs.
  - The split rule's cross pairs reach 1.093 (n = 4) and 1.118 (n = 8).
  - Near-Jung contact simplices in R^8 (1% perturbation) give cells of diameter 1.03–1.06.
  - In R^4 the axis example V ∪ {(c, ±1/2)} is not inscribable in a unit Reuleaux simplex (0.066), but the robust
    version (balls of radius 1+η, η_4 ≈ 0.06 numerically) would cover it.

## Files (Borsuk/agents/simplex8/)
- `proof.md` — statements and full proofs (Theorems A and B, Lemma B, tie-break, Corollaries C and D).
- `notes/reduction.md` — derivation of the reduction.
- `notes/r9.md` — R^9 (goal 3).
- `notes/beyond.md` — goal 4.
- `run_certs.sh` — reproduces every certificate, fail-closed, < 1 min, exit 0.  It runs:
  - `cert_phi.py` — exact branch and bound.  Boxes: n = 3..7: 357 / 781 / 1,741 / 3,877 / 9,491; n = 8: 36,833.
    Sanity: it fails for n = 9, as it must.
  - `cert_local8.py` — exact local certificate at p* for n = 8.
  - `cert_sharp8.py` — Lemma B multipliers.
- Numerics: cellmax2.py, tilt.py, bad9.py, path9.py, path9b.py, twolevel.py, hall9.py, k8hard.py, kn_split.py,
  nearjung.py, eta.py, inscribe.py, inscribe_search.py.

## Suggested TREE lines
- n = 4–8, new row, dead by proof: "Q7: sets whose diameter graph contains K_{n+1} (regular simplex of edge D, i.e. Jung
  equality) — every such set splits into n+1 parts (Theorem B, agents/simplex8/proof.md).  R^8 cells are exactly
  critical, resolved by the cyclic run-end tie-break."
- n = 4, new node: "D17: diameter graphs containing K_4.  The one-sided case is proved (Corollary D); the straddling case is
  open.  Route: an η-robust Theorem A(4) plus η-inscribability (worst example found 0.066 < 0.12).  A proof would make
  counterexamples in R^4 K_4-free."

## Suggested NOGO lines (Proved)
- "K_{n+1} / Jung-extremal sets (n = 3..8): every set of diameter D containing n+1 points pairwise at distance D splits
  into n+1 parts.  Hence a counterexample in R^n, n <= 8, has diameter-graph clique number <= n.  Theorem B, with exact
  certificates in agents/simplex8 (cert_phi, cert_local8, cert_sharp8) and reviewers on 2026-12-01."
- "Completion criterion: diameter-D subsets of ⋂_j B(v_j, D) for a regular simplex of edge D split into n+1 parts
  (n <= 8).  The integer pools Σm = d, |m - d e_i|^2 <= 2d^2 are therefore dead (Corollary C)."
- "K_n one-sided: a set containing a regular (n-1)-simplex of edge D and lying on one closed side of its hyperplane splits
  into n+1 parts (n <= 8) (Corollary D)."
- Budget-exhausted / parked: "R^9 simplex mechanism: no obstruction found (coarse Hall model colourable to radius 0.03);
  trigger: a list-colouring obstruction on the 6–5 network."
