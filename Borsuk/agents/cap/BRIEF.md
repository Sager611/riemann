# Brief cap — n = 4: the global capacity inequality for the union bound (UB) at r ≤ 1/3

## Context
Read Borsuk/agents/ub/STATUS.md, MACHINERY.md and M1.md; agents/open3b/UB.md and ROW.md; agents/cex4/STATUS.md.
- **UB.** E_1(X) is the expected number of cells of a Haar-random central regular-simplex fan (apex at the ball centre) that contain a diametral pair of X. If E_1(X) < 1, X splits into 5. UB(1) on a compact row gives a uniform margin, and Lean's FiniteMargin then gives the row.
- **Proved** (ub, reviewed): M1, E_1 ≤ 0.9957 for r ≤ 3/10 + 1/500; M1-T, a uniform margin T = √0.999 for r ≤ 0.301, for every contact type.
- **Barrier** (ub, MACHINERY §3, §7): local union bounds cannot reach r = 1/3.
  - Lemma-M/Lemma-K conditioning gives ≥ 2.1 already for one Σ-family (the truth is 0.20).
  - Covering costs grow like h⁻³.
  - The Hopf chord field satisfies all single-chord constraints yet has E₁ ≥ 4.98.
  - Lemma G (proved) kills the Hopf field, and any proof must use it.
- **Conjecture** (ub): E_1(X) ≤ 2q*(120°) + o(1) ≈ 0.41 for r ≤ 1/3. Reduction: UB(1) ⟺ ∫_{S³} π_X(a) da < 2π²/5.
  - Missing global lemma: ∫ min(1, c·N_a) da < 3.95, where N_a is the patch-scale covering number of the fibre of chord directions whose midpoint direction is ≈ a.
  - Heuristic: fat fibres need nearly full Σ-spheres, and two nearly full Σ-spheres are incompatible.
- **Numerics:** the extremal family is the contact star X_0(r) with E_1 ≈ 0.40 (cex4; interval-certified for the exact star); adversarial sets reach E ≈ 0.27–0.38.

## Goal
Prove a global capacity inequality that bounds how many independent stars or Σ-spheres a diameter-1 set with r ≤ 1/3 can hold, strong enough to give UB(1) for all compact X with r ≤ 1/3 (any contact type). That closes Open3 and the r ≤ 1/3 parts of Open4 and Open5.
- Intermediate targets with value: UB(1) for r ≤ r₁ with r₁ well above 0.302, only if the method visibly extends to 1/3.
- If it fails, give an exact admissible counterexample to the capacity inequality, or a precise barrier.

## Method
- cex4 is your exact adversary; post your claims where it can read them (your STATUS.md).
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes.
- Get fresh reviewer verdicts, and use interval certificates for every numerical constant.
