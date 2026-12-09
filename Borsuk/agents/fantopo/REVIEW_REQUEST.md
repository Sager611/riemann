# Open4: four vacant directions give a good simplex fan

**Reviewer requested.** Paper proof below; translated-cone arithmetic certified by `slots_cert.py` (195 boxes, depth 12). No Lean claim.

**Claim.** There is a uniform `T < 1` such that every nonempty compact `X ⊂ B̄(0,√(3043/10000))` with `diam X ≤ 1` admits a regular five-cell simplex fan whose closed traces on `X` have diameter `< T`. The apex is a specified function of the rotation. This adds the entire Open4 subband `0.3042 < r ≤ 0.3043`, including contact degenerations. It does not cover the rest of Open4.

## 1. Fan space and topological obstruction

Work in `H = 1^⊥ ⊂ ℝ⁵`, indices `0,…,4`, and let `P` project onto `H`. Set `h = 7/625`, `R² = 3043/10000`, `w_A = −P1_A/√(6/5)` for any two-subset `A`. These are unit vectors. The fan parameters are `Q ∈ SO(H)`, apex `h QPe₀`; the closed cells maximize the five scores `(Q⁻¹x)_i − h·1_{i=0}`. This is the regular simplex fan with sites proportional to `QPe_i`. At level 1 its bad sets are `B_i(X) = {Q : the closed i-trace of X contains a pair at distance 1}`; they are closed by compactness of `X²`. Thus we need to rule out `⋃ B_i(X) = SO(H)`.

Write `H_X(d) = max_{x∈X}⟨d,x⟩`; `H_X(d)+H_X(−d) ≤ 1` for unit `d`. Identify `H` isometrically with the quaternions. For `q ∈ S³`, left multiplication is a rotation `Q(q)` and `Q(−q)=−Q(q)`. The three support differences `H_X(Q(q)w_{0j})−H_X(−Q(q)w_{0j})`, `j=1,2,3`, define a continuous odd map `S³ → ℝ³`. Borsuk–Ulam makes it zero somewhere. At that rotation each of those directions *and its negative* has support ≤ `1/2`. Replace `Q` by `−Q` if necessary to have `H_X(Qw_{04}) ≤ 1/2` as well. This is the topological step: an orientation with all four positive supports `H_X(Qw_{0j}) ≤ 1/2` cannot be excluded by a proposed bad cover.

For this orientation use coordinates `Q⁻¹x`. Cell 0 requires every gap `x₀−x_j ≥ h`. By §2 it cannot hold a unit pair. A cell `i ≠ 0` requires every gap `x_i−x_j ≥ −h`; by §3 a unit pair there would give complementary two-subsets `A ⊔ B = [5]\{i}` with `⟨x,w_A⟩, ⟨y,w_B⟩ > 1/2`. One subset contains 0, impossible. Thus the chosen `Q` is outside all bad sets. No KKM, bounded witness bound, or Haar estimate is used.

## 2. Slack identity and the shrunk cell

For the cone with all gaps `x_i−x_j ≥ −k`, write `x = −P(s+k e_i)`, `y = −P(t+k e_i)` where `s_i=t_i=0`, `s,t ≥ 0`; we use `k=0` or `k=h`. In the four coordinates other than `i`, put `p=s+t`, `q=s−t`, means `ρ,η`, `p°=p−ρ1`, `a=|p°|²`, `b=s·t`, `c=4η²/5`. Let `m=(x+y)/2`, `u=x−y`, `φ=m·u`. For `|u|=1`:

- `1 = |Pq|² = 4ρ²+a−4b−(16/5)η²`, so `ρ² = (1−a)/4+b+c`.
- `4|m|² = a+(4/5)(ρ−2k)²`. Since `|m|²+|φ| ≤ R²−1/4`, we get `a+b+c+5|φ| ≤ .0215 + 4kρ−4k²`.

For cell 0 take `k=0`: `s_j,t_j ≥ h` in all four coordinates, hence `b ≥ h(4ρ−4h)` by `(s_j−h)(t_j−h) ≥ 0`. But `a ≤ .0215`, so `2ρ ≥ √(.9785) > .989`; thus `b ≥ h(1.978−4h) > .0215`, contradiction. All decimals here and below are exact rationals.

## 3. Enlarged cone: proof behind the certificate

Take `k=h`. From `|m|² ≤ .0543` get `ρ ≤ 2h+√(.2715) < .544`; the slack inequality gives `a+b+c+5|φ| ≤ D := .0454`. Set `μ_j=min(s_j,t_j)`, `σ_j = sign(q_j)` (either sign if zero); then `q_j=σ_j(p_j−2μ_j)`. We detail the certificate for each box of the slack simplex.

Choose lower `p_* ≤ ρ`, upper `v ≥ √(3a/4)` (so `|p_j−ρ| ≤ v`), upper `b^+ ≥ b`, and write `m_* = p_*−v`. If `m_*>0` and `m_*²≥4b^+`, then the certificate's `U` bounds `∑μ_j`: each `μ_j=(p_j−√(p_j²−4s_jt_j))/2 ≤ f(s_jt_j)` with `f(z)=(m_*−√(m_*²−4z))/2`. This follows from `p_j≥m_*` or the rationalized expression; convexity and `f(0)=0` give `∑f(s_jt_j) ≤ f(b) ≤ f(b^+) ≤ U`.

If `Σσ≠0`, then `|Σσ|≥2` and the centered sign vector has norm ≤ `√3`. Consequently `4|η| ≥ 2ρ−√(3a)−2∑μ_j ≥ 2m_*−2U`. The checker verifies `2m_*−2U > 4√(5c/4)` on every box. Hence `A={σ=+1}` and `B={σ=−1}` each have two elements.

Put `d=(12ρ−4h)/5`. Expanding `φ = pᵀPq/2 + h e_iᵀPq`, using `Σσ=0` and `Σq=4η`, gives

`φ = d η + Σ σ_j μ_j(ρ−p°_j) + (1/2)Σ σ_j(p°_j)²`.

The numerator of `⟨x,w_A⟩` with denominator `√(6/5)` is `(6/5)(ρ+η)−Σ_{j∈B} μ_j−2h/5`. Substitute the lower bound on `η` from the preceding identity. The loss coefficients for `μ_A` and `μ_B` are at most `(6/5)(ρ+v)/d` and `1−(6/5)(ρ−v)/d`, respectively; the first dominates because `d≤12ρ/5`. Set `d_*=(12p_*−4h)/5`. Since `d_*>0` and `(ρ+v)/d` is decreasing in `ρ`, the numerator is bounded below by

`(6p_*−2h)/5 − (6/(5d_*))·(|φ|^+ + a^+/2 + (p_*+v)U)`.

The checker verifies this is `> .548 > √(.3) = √(6/5)/2`. Swapping endpoints proves the same for `⟨y,w_B⟩` (swap the signs, including any ties).

**Replay.** `uv run --no-project --with numpy python -O Borsuk/agents/fantopo/slots_cert.py` (checker uses only stdlib). It bisects `[0,D]^3`, discards boxes whose lower sum exceeds `D`, clips each upper endpoint by the slack available at the lower corner, and tests the two displayed strict bounds. All comparisons are rational, square roots enclosed with `isqrt` at scale `10^8`; no optimizers or rounded floating constants. Any unresolved box at depth 39 raises. Review the algebra, the monotonic bounds, the checker’s coverage, and the use of the exact threshold `1`.

## 4. Uniform strict margin; no finite-witness premise

The family of nonempty compact `X ⊂ B̄_R` with `diam X ≤ 1` is compact in the Hausdorff metric. For a fixed fan with closed cells, the existence of a pair at distance `≥ t > 0` in a common cell is closed as a property of `X`: take a convergent subsequence of witness pairs in the ambient ball. For each `X`, the fan found above has compact traces with maximum diameter `< 1`; choose `t_X < 1` above that maximum. The same fan works at threshold `t_X` on an open neighbourhood of `X`. A finite subcover gives a uniform `T = max t_X < 1`. Assign ties arbitrarily. This is a proof directly on compact sets; no bounded witnesses for variable fans are claimed (R091). Bounded sets restrict the partition of their closure after normalization.

## 5. Exact scope limit inside Open4

At `r=8/25`, the assertion “every orientation with the four star supports ≤ 1/2 works after lowering score 0” is false. Take `i=1`, `a=2`, `B={0,3,4}`, and the two points of norm `√r_v` in directions `−Pe_a` and `−P1_B`, where `r_v=(4−√6)/5 < r`. Both are in the unshifted cell `i`. Their unit directions have dot product `−√6/4`, so they are at distance 1. Lowering score 0 by any nonnegative amount cannot remove them from cell `i`. Neither point projects above `1/2` onto **any** of the two-subset directions: the maximum direction dots are `√(3/8)` and `2/3`, respectively, and `r_v<8/25`.

Add a regular tetrahedron of radius `√r` in the 3-space perpendicular to the chord. Orient it so each contact has projection ≤ `1/2` onto the four `w_{0j}`: under a uniform rotation each vertex is uniform on the transverse 2-sphere, and the probability of any violation is at most `16·(1−1/(2√r))/2 < 1` (`√r<4/7`); projections of `w_{0j}` onto the transverse space have norm ≤ 1. Contact mutual squared distances are `8r/3 < 1`. The midpoint of the unit pair has squared norm `r_v−1/4`, hence each contact-to-endpoint squared distance is ≤ `r+r_v+2√(r(r_v−1/4)) < 2r+2√(r(r−1/4)) < 1`. The tetrahedron alone forces centre 0 and radius `√r`, and only its four vertices contact that ball. This admissible set refutes the pointwise implication, not the existence of a different good rotation or apex.
