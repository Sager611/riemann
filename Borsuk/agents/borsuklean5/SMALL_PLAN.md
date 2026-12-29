# Small-radius proof plan

**Statement.** Settle4.Splits K for compact K ⊆ closedBall c R, diameter 1, R² ≤ 30922/100000. No minimum-ball hypothesis. A further reduction restricts only the remaining open bands. No explicit diameter target.

## Critical risks first

1. **Runtime/size.** The 6.5 MB subdivision has 178617 nodes including 2574 PSD leaves, 29,925,981 recursive quadratic subleaves. Parse compact strings by a total Lean decoder, no external executable verifier or fixed-width arithmetic. Verify pieces by a bounds-checked recursive partition. Pilot on first PSD leaf, then representative subsets, cap time and memory. If too slow, split closed inputs and compile Lean evaluation modules; certificates may be regenerated but their checker cannot assume their correctness.
2. **Exact local inequalities.** Integer boxes in s,d,f at grid 10⁷. Narrow s and |d| by the convex quadratic L, enforce |f|≤s. Upper-bound ν² and lower-bound radial variable by squared inequalities. Monotonicity enclosures of C,Z,P₁,P₂ by comparison after squaring. Checker common to outer separation and the tree. Reject leaves on infeasibility, ordering or forbidden first distance. Verify all integer trigonometric brackets by Lean real estimates, no external numerical assumptions.
3. **PSD and block maxima.** Prove positivity by exact fraction-free symmetric elimination or an explicit triangular factor plus diagonally dominant remainder. Build the 17×17 homogeneous residual from the four squared-distance tests, including the rotation allowance. For each of four blocks bound the quadratic using the midpoint decomposition, exact radial endpoint/interior bounds, and the linear and quadratic residual. Each split keeps closed children. Combine strict sum and nonnegative multipliers to contradict the three-phase configuration. Independently prove the two-phase exclusion with an integer branch-and-bound test.
4. **Endpoint shape.** Unit simplex frame. Nonnegative barycentric coordinates in one cone. Sort coordinates; explicit projection candidates for each active count, certify complementary signs and optimality by scalar products. Rule out 1,3,4 actives by squares. For two, prove W, ν, length, s≤1/10 and C≥0.92. Disjointness by projected norm comparisons. Produce the 15 labels via five omitted indices and three unordered pairings.
5. **Phase exclusion.** Each label has an orthonormal chart and its own rotating subgroup, with exchange and sign symmetries. Distances increase on [0,0.175]. Finite sample of phases for each orientation, integer cluster count using the two exclusions and reversal if |d₃|>|d₁|. For a fine enough mesh, total samples per label times 15 is strictly below mesh size (45×0.13962=6.2829). This avoids a separate continuous circle-measure theorem.
6. **Averaging and conclusion.** Haar probability on the compact group of isometries of ℝ⁴ (or the equivalent orthogonal matrices). Each labelled event closed by compact projection. Integrate the finite-sample bound using right invariance, union bound over 15 labels, compactness of each closed cone intersection gives strict diameter. Translate back, compose with the large-radius reduction.

## Verification

Only standard axioms and closed arithmetic evaluations, strict warnings, module replay from source. Check exact denominators and mutation rejection, report remaining dependencies. This is a plan, not an established result.

## Simplifications

- No spherical triangle comparison for disjointness. C ≥ 3M/2 > 0.925; bisector distance ≤ √0.15 < .388. Overlap gives ⟨u,v⟩ ≥ 1/6−2·.388 > −M via Cauchy–Schwarz twice. No numerical concentration check needed.
- Group: use unitary (E →L[ℝ] E) and unitaryLinearIsometryEquiv. Its unit sphere bound gives compactness by finite dimension; it is closed. Work with right Haar or apply left multiplications to the inverse images of endpoints; no SO-specific facts required.

Further simplification: overlapping leading pairs give a common coefficient ≥.3, hence 4⟨p,q⟩≥5·.3²−1=−.55. Each 24‖p‖²≥6; impossible at −M<−.6. For active-set selection avoid nearest point by sorting decreasing: take cutoff x₀/2 if x₁≤x₀/2, else (x₀+x₁)/3 if x₂≤that, else (x₀+x₁+x₂)/4. Complementarity checked directly.

Discrete orbit: N=24796, step=2π/N. Ceil β=442 steps, ceil δ=109, sum 551, forbidden forward gaps 691–5919. A start has no predecessor within 690, hence its preceding 5919 positions are empty. Distinct starts separated by ≥5920; four disjoint empty runs already give |E|≤1120. Otherwise every point belongs to start+[0,690] (choose earliest predecessor in this window; its earlier predecessor would be forbidden or contradict choice). For each start choose a latest local point; phase reversal if needed. If local width ≥551, no offset from 442 to width−109, else ≤551 points automatically. Three starts give ≤1653; 15·1653=24795<24796. Translation modulo N via ZMod or Fin rotation. Use counting, not continuous circle measure.
