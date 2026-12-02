# Brief ub — n = 4: a rigorous union bound for central simplex fans, for every contact type

## Context
- **Central simplex fan:** cells argmax_i ⟨x − c, Q v_i⟩, where c is the circumcentre, v_1..v_5 a regular simplex and Q ∈ O(4) (Haar measure).
  - Each cell has angular diameter arccos(−2/3) = 131.81°.
  - Same-cell pairs satisfy |x − y|² ≤ (10/3) r (F1, F2 in agents/open3b/ROW.md).
  - Hence every fan works for r < 3/10 (Lean: BorsukCone.low_regime).
- **Lemma UB** (agents/open3b/UB.md). Let E_T(X) be the expected number of cells containing a pair of X at distance ≥ T.
  - If E_1(X) < 1 for compact X, some rotation splits X (closed cells).
  - UB(1) on a compact parameter family gives a uniform margin T₀ < 1 (Dini). Then Lean's FiniteMargin (agents/crux3/lean/FiniteMargin.lean) gives the row.
- **Proved** (open3b, ROW.md):
  - Theorem E: at r = 0.3, E_1(X) = 0 for every compact X, so there is a uniform split on [0.3, 0.3 + δ] with δ not explicit.
  - F4: diametral pairs form a 1-Lipschitz image of a subset of S³.
- **Numerics** (adversarial maxima of E(0.999), all < 1):

  | row | max E(0.999) | where | source |
  |---|---|---|---|
  | Open3 | 0.38 | peak at the equilateral crux, r = 1/3 | open3b |
  | Open4 | 0.72 | short-edge vertex, r = 0.365 | crux3, ub4.py |
  | Open5 bottom | 0.894 | r = 0.372 | low5 |

  In Open5 bottom, UB(0.99) already fails on an exact set (agents/low5/exact/ub_drq0372.json, E = 1.167).
- **UB is contact-free:** it concerns any compact X of diameter 1 with circumradius² r.

## Goal
A rigorous bound E_1(X) < 1 for every compact X ⊂ ℝ⁴ with diam X = 1 and r ≤ r₀, with r₀ explicit and as large as possible.
- **M1:** an explicit δ, i.e. r₀ = 0.3 + δ.
- **M2:** r₀ = 1/3. This closes Open3 entirely, and Open4 and Open5 up to 1/3. Numerically there is room ×2.5.
- **M3:** r₀ = 3/8. Together with dr5's band (3/8, 0.3795) this would settle n = 4.

## Method
- **Measure bounds on the bad-rotation set:** P(a cone of the fan contains a diametral pair), using the structure of diametral pairs (F4, partner caps, normal cones), coarea or thickness estimates and symmetrisation. Every constant must be rigorous, with interval arithmetic where numeric.
- **Falsify first:** the agents' exact adversaries give lower bounds on sup E, and any proof must respect them:
  - cex4 (agents/cex4/);
  - open3b (agents/open3b/);
  - crux3 (ub4.py);
  - low5 (exact/).
- Write a prediction and a measured stop trigger first. Get fresh reviewer verdicts. Use Lean-friendly statements.

## Ownership
- You own the general rigorous UB machinery.
- open3b owns the crux at r = 1/3, crux3 owns Open4, low5 owns the Open5 bottom.
- Read their UB notes; post lemmas in your directory.
