# Theorem H — K₈ one-sided depth lemma (n = 8)   [jung8, 2026-12-04]
Reviews 2026-12-04: math (fresh) MINOR — all three cases of Lemma H and Theorem H work; 5 wording fixes applied.
Code (fresh) cert_H3.py: CORRECT on the geometric domain (needs p ≤ 7u, now stated). Status: PROVED + certified.

## Statement
**Theorem H.** Let X ⊂ ℝ⁸ be bounded, diam X = 1, containing a regular 7-simplex V = {v_1..v_8} of edge 1 with affine hull
H, centroid g and a unit normal e of H. Put σ₀ := 87/800 (= 0.10875). If ⟨x − g, e⟩ ≥ −σ₀ for all x ∈ X, then X is a union
of 9 sets of diameter < 1.
**Corollary H.** A Borsuk counterexample in ℝ⁸ whose diameter graph contains K₈ (8 points pairwise at distance diam) has,
w.r.t. the hyperplane of that K₈, points at distance > σ₀·diam on BOTH sides. (Corollary D of simplex8 had: on both sides.)
Sharpness of the method: the region R_j(1/8) below contains a unit pair (Remark 3); numerically diam R_j(σ) > 1 for σ > 1/8.

## Notation
x ↔ (μ, s): μ ∈ ℝ⁸ barycentric w.r.t. V (Σμ = 1), s = ⟨x − g, e⟩. |x − y|² = |μ − μ'|²/2 + (s − s')²,
|x − v_k|² = (|μ|² − 2μ_k + 1)/2 + s². W := ⋂_k B̄(v_k, 1) = {|μ|² + 2s² ≤ 1 + 2 min μ}; X ⊂ W.
a± := g ± (3/4)e: Δ± := V ∪ {a±} are unit regular 8-simplices. Δ+ barycentric coordinates: λ_k = μ_k − s/6 (k ∈ V),
λ_+ = 4s/3; |x − y|² = |λ − λ'|²/2. Ω(Δ+) := ⋂_{Δ+} B̄(·,1) = {|λ|² ≤ 1 + 2 min(0, min λ)} (proof.md §1).
Prism cells P_j := {μ_j = max μ}. Δ+-Voronoi cells: C_j⁺ = {λ_j = max λ} = P_j ∩ {s ≤ (2/3)μ_j}, C_+⁺ = {s ≥ (2/3) max μ}.
R_j(σ) := P_j ∩ W ∩ {−σ ≤ s ≤ (2/3)μ_j}.

## Lemma S1. W ∩ {s ≥ 0} ⊂ B̄(a+, 1).
|x − a+|² = (|μ|² + 2s² − 3s + 1)/2. If |x − a+| > 1 then 1 + 3s < |μ|² + 2s² ≤ 1 + 2 min μ, so s < (2/3) min μ ≤ 1/12; if
min μ ≥ 0 then |μ|² ≤ (Σμ)² = 1, so 2s² − 3s > 0, i.e. s < 0 or s > 3/2, and s < 1/12 excludes s > 3/2; if min μ < 0 then
s < (2/3) min μ < 0. ∎

## Lemma H. For 0 ≤ σ ≤ σ₀: x, y ∈ R_j(σ) ⇒ |x − y| < 1. (Hence diam R_j(σ) < 1, R_j(σ) compact.)
Case 1 (s_x, s_y ≥ 0). By S1 x, y ∈ Ω(Δ+), and x, y ∈ C_j⁺. Theorem A(8) (simplex8/proof.md): |x − y| ≤ 1, with equality
only for {x_S, x_T}, |S| = |T| = 5, S ∩ T = {j} (S, T ⊂ V ∪ {+}); one of S, T omits +, and that point has λ_+ = −1/6,
s = −1/8 < 0. So |x − y| < 1.
Case 2 (s_x, s_y < 0). |s_x − s_y| < σ₀. π(x) := x − s_x e satisfies |π(x) − v_k|² = |x − v_k|² − s_x² ≤ 1, so π(x), π(y) lie in
Ω₇ ∩ (Voronoi cell of v_j in H). The certified margin of Theorem A(7) (jung8/R8.md side remark; cert_phi_m.py 7 1 2):
|π(x) − π(y)|² < 1 − 1/32. So |x − y|² < 1 − 1/32 + σ₀² < 1.
Case 3 (s_x ≥ 0 > s_y ≥ −σ). Then x ∈ Ω(Δ+) ∩ C_j⁺. y: λ_j(y) = μ_j − s/6 = max over V-coordinates, and
λ_j ≥ 1/8 > 0 > λ_+(y) = 4s_y/3 ≥ −τ, τ := 4σ/3; so y ∈ C_j⁺. y satisfies the 8 V-sphere constraints (y ∈ W) but possibly
not the apex sphere. Reduction (index 0 := j; N = 9, n = 8), following proof.md Steps 1–5:
- λ = c + t(e_0 − c) + w, μ = c + u(e_0 − c) + w' (w_0 = w'_0 = 0, Σw = Σw' = 0); |λ − μ|² = (8/9)(t − u)² + |w − w'|².
  Cell: w_i ≤ t, w'_i ≤ u.  A(t) := (10 − 2t − 8t²)/9.
- x: δ := −min w, h := max(δ, (1−t)/9). From |λ|² ≤ 1 + 2 min(0, min λ): |w|² ≤ Qx := A(t) − 2h; domain h ≥ (1−t)/9,
  2h ≤ A(t), t ∈ [0, 1] (λ_0 ≤ |λ| ≤ 1).
- y: p := −w'_+ (apex), v := −min of the other 7 coordinates of w' (so they lie in [−v, u] and sum to p; v ≥ −p/7, p ≤ 7u).
  μ_+ = (1 − u)/9 − p ∈ [−τ, 0) ⇒ (1−u)/9 < p ≤ (1−u)/9 + τ. The 8 V-spheres give |μ|² ≤ 1 + 2((1−u)/9 − v), i.e.
  |w'|² ≤ A(u) − 2v; also |w'|² ≤ B2 := p² + max{|z|² : z ∈ [−v, u]⁷, Σz = p}. Qy := min(A(u) − 2v, B2).
  Range of u: λ_0(y) ≥ 1/9 ⇒ u ≥ 0. The eight V-barycentric coordinates of a point of W are ≤ 1 (for the largest one m:
  |μ|² ≥ m² + (1−m)²/7 and |μ|² ≤ 1 + 2(1−m)/7 give m ∈ [−1, 1]); hence the Δ+-coordinate λ_0 = μ_0 − s/6 ≤ 1 + σ/6
  and u = (9λ_0 − 1)/8 ≤ 1 + 3σ/16 ≤ 33/32. Box check: v ≥ −p/7 > −1/7, v ≤ A(u)/2 ≤ 5/9, p > (1−u)/9 ≥ −1/288.
- Masses: W := Σw⁺ = Σw⁻ ≤ min(√(2Qx), max_{1≤k≤7} min(kt, (8−k)h)); W' := Σw'⁺ = Σw'⁻ ≤ min(√(2Qy), W'_I),
  W'_I = max_{1≤k≤7} min(ku, p⁺ + (7−k) max(v,0)) when p > 0 (apex negative), else max_{1≤k≤8} min(ku, p⁺ + (8−k)max(v,0)).
  [Cauchy–Schwarz |w|² ≥ W²(1/k₊ + 1/k₋) ≥ W²/2; positive coordinates ≤ t (resp. u); negative parts ≤ h (resp. v, p⁺).]
- Transport (proof.md Step 3): −⟨w, w'⟩ ≤ X := min(uW, hW') + min(tW', max(v, p⁺)W).
- Hence |λ − μ|² − 2 ≤ (8/9)(t−u)² + min(Qx + Qy + 2X, (√Qx + √Qy)²) − 2 =: F (second option: |w − w'| ≤ |w| + |w'|).
**Certificate** cert_H3.py 29 200 (τ = 29/200, σ = 87/800): exact rational branch and bound over (t, h, u, v, p) ∈
[0,1]² × [0, 33/32] × [−1/7, 1] × [−1/288, 1/9 + τ]; on each box F is bounded above using monotonicity (A decreasing;
Qx, Qy at lower t,h,u,v; the B2 maximum over the relaxed box [−v_hi, u_hi]⁷ with Σ ∈ [p_lo, p_hi] by vertex enumeration;
W-bounds, X at upper ends; (t−u)² at the worst corner; square roots rounded up). Boxes outside the domain are discarded
by necessary conditions only (incl. p ≤ 7u via the B2 feasibility test). Code review 2026-12-04: CORRECT on this
domain (initial verdict BUGS only for the omitted constraint p ≤ 7u in the stated domain; geometric points satisfy it). Result: 100,807 boxes, 48,298 certified F < 0, 2,106 empty, 0 failures (151 s).
Also certified: τ = 2/15 (σ = 1/10; 54,759 boxes). Fails at τ = 3/20 (σ = 9/80): the reduction loses there
(true diam R_j(0.12) ≈ 0.9988 numerically, num/bandext.py). So |λ − μ|² < 2, |x − y| < 1. ∎

## Proof of Theorem H
WLOG X compact (closure). Let X₊ := X ∩ {s ≥ 0} ⊂ W ∩ {s ≥ 0} ⊂ B̄(a+, 1) (S1). K := X₊ ∪ Δ+ has diameter 1 and contains the
unit regular 8-simplex Δ+. Theorem B (simplex8) gives closed parts K = F_+ ∪ F_1 ∪ … ∪ F_8 with diam < 1, where
F_m = A_m ∪ ⋃{K ∩ B̄(x_S, r) : S ∈ 𝒮, f(S) = m}, A_m ⊂ K ∩ C_m⁺, 𝒮 = {S : x_S ∈ K}, r small (any smaller r also works).
Every x_S ∈ K has + ∈ S (else s(x_S) = −1/8 < 0). Shrink r so that also r < 1 − max_j diam R_j(σ₀).
Parts of X: G_0 := F_+ ∩ X;  G_j := (X ∩ R_j(σ₀)) ∪ ⋃{X ∩ B̄(x_S, r) : S ∈ 𝒮, f(S) = j}  (j = 1..8).
- Cover: x ∈ X with s < 0 lies in some P_j with −σ₀ ≤ s < 0 ≤ (2/3)μ_j, so x ∈ R_j(σ₀). x ∈ X₊ lies in some F_m: if m = +, in
  G_0; if in a ball with f(S) = j, in G_j; if in A_j ⊂ K ∩ C_j⁺ ⊂ R_j(σ₀) (K ⊂ W ∩ {s ≥ 0}), in G_j.
- G_0 ⊂ F_+: no unit pair.  G_j: pairs inside R_j(σ₀): Lemma H. Ball point y ∈ B̄(x_S, r) (f(S) = j, + ∈ S) and z ∈ R_j(σ₀):
  x_S has μ_j = 3/8 = max μ, s = 1/4 = (2/3)μ_j, x_S ∈ W, so x_S ∈ R_j(σ₀) and |y − z| ≤ r + diam R_j(σ₀) < 1.
  Two points of one ball: |y − y'| ≤ 2r < 1. Two ball points with f(S) = f(S') = j, S ≠ S': |S ∩ S'| ≥ 2 (run-end rule),
  |x_S − x_S'| ≤ √3/2, |y − y'| ≤ √3/2 + 2r < 1.
All G's are closed in the compact X and contain no unit pair, hence have diameter < 1 = diam X. ∎


## Theorem H′ (strengthening; same certificate)
**Theorem H′.** X ⊂ ℝ⁸ bounded, diam X = 1, X ⊃ V as above, a+ = g + (3/4)e. If every x ∈ X with |x − a+| > 1 has
⟨x − g, e⟩ ≥ −σ₀, then X splits into 9 parts of diameter < 1.  (Theorem H is the case X ⊂ {s ≥ −σ₀}.)
**Corollary H′.** A Borsuk counterexample in ℝ⁸ containing a K₈ (unit regular 7-simplex V) contains, for EACH apex a±
of V, a point farther than 1 from that apex at distance > σ₀ from aff V on the other side.
[Review 2026-12-04 (fresh): MINOR, fixes applied.]
Proof. WLOG X compact (the forbidden region {|x − a+| > 1, s < −σ₀} is open, so X̄ satisfies the hypothesis).
D := X ∖ B̄(a+, 1) ⊂ {−σ₀ ≤ s < 0} (S1 and hypothesis). K := (X ∩ B̄(a+,1)) ∪ {a+} = (X ∩ B̄(a+,1)) ∪ Δ+ (V ⊂ X ∩ B̄(a+,1)):
old pairs have distance ≤ 1 in X, new pairs by the ball constraint, an edge of V attains 1; so diam K = 1, and Theorem B gives closed parts F_+, F_1..F_8 of K (balls of radius r around x_S ∈ K, now
also for + ∉ S, s(x_S) = −1/8). Parts: G_0 := F_+ ∩ X, G_j := (F_j ∩ X) ∪ (D̄ ∩ P_j).
- Cover: X = (X ∩ B̄(a+,1)) ∪ D.
- G_j: pairs in F_j: Theorem B. Pairs in D̄ ∩ P_j: |Δs| ≤ σ₀, Case 2 of Lemma H (Theorem A(7) margin). Pairs (z ∈ F_j,
  y ∈ D̄ ∩ P_j): if y ∈ D̄ ∖ D then y ∈ Ω(Δ+) ∩ C_j⁺ at depth ≤ σ₀ < 1/8, so y is no critical point x_T and z ∈ A_j gives
  |z − y| < 1 by Theorem A(8); otherwise y is a point of the Case-3 domain (s_y ∈ [−σ₀, 0), 8 V-spheres, y ∈ C_j⁺) and
  cert_H3.py bounds every pair (x ∈ Ω(Δ+) ∩ C_j⁺ at ANY height — the x-domain of the certificate never uses s_x ≥ 0,
  y) by |x − y| < 1; this covers z ∈ A_j and the centres x_S of balls with f(S) = j (x_S ∈ Ω(Δ+) ∩ C_j⁺ since j ∈ S);
  by compactness |x_S − y| ≤ 1 − η on D̄ ∩ P_j (also for y ∈ D̄ ∖ D, by Theorem A(8): its height in [−σ₀, 0] is neither
  critical height −1/8, 1/4); finitely many centres, so one smaller r < η makes ball points safe. G_0 ⊂ F_+.
  (On D̄ ∩ P_j: s ≤ 0 and μ_j ≥ 1/8, hence y ∈ C_j⁺; Case 2 also allows s = 0.)
- Closed parts without unit pairs in the compact X have diameter < 1. ∎

## Corollary H* (completion form; any X, not only K₈-sets)
Let X ⊂ ℝ⁸ be bounded, diam X = 1, and let Δ be a unit regular 8-simplex with a vertex a such that
(i) X ⊂ ⋂_{d ∈ Δ∖{a}} B̄(d, 1) and (ii) every x ∈ X with |x − a| > 1 lies at most σ₀ beyond the facet hyperplane aff(Δ∖{a})
(on the side away from a; equivalently λ_a(x) ≥ −τ₀, τ₀ = 4σ₀/3 = 29/200). Then X splits into 9 parts of diameter < 1.
Proof. X′ := X ∪ (Δ∖{a}) has diameter 1 by (i) and contains the unit regular 7-simplex Δ∖{a}, whose apex on the a-side is a;
its points farther than 1 from a are points of X, at height ≥ −σ₀ by (ii). Theorem H′ splits X′; restrict to X. ∎
Corollary C (simplex8) is the case where no point is farther than 1 from a. H* gives one-vertex slack σ₀.
Coverage test (num/hstar.py, numerical): for random two-sided deep X = V ∪ {p, q} (p, q deeper than σ₀, farther than 1
from a+ resp. a−) the arc completions Δ = (V∖{v_k}) ∪ {b_k(φ), b_k(φ ± θ₀)} satisfy H* in 22/30 trials; with 4 more random
compatible points in 8/30. So H* does not close the two-sided deep K₈ family.

## Remarks
1. Corollary D (simplex8) is the case σ₀ = 0 with X ⊂ B̄(a+,1); Theorem H needs neither X ⊂ B̄(a+,1) nor X ⊂ {s ≥ 0}:
   deep points (|x − a+| > 1, necessarily s < 0) are allowed down to depth σ₀.
2. Theorem H keeps only Theorem B's apex part F_+ intact; colour j = R_j(σ₀) ∩ X plus the X-dependent balls assigned to j
   by f. No tie-break is needed within R_j(σ₀): every critical pair of C_j⁺ has one point at depth 1/8.
3. Sharpness of Lemma H: x_S (S = {j,a,b,c,+}) at s = 1/4 and x_T (T = {j} ∪ (V ∖ {j,a,b,c}), |T| = 5, + ∉ T) at
   s = −1/8 both lie in R_j(1/8) at distance 1 (Theorem A(8) equality pair): Lemma H fails at σ = 1/8 (this does not show
   that 87/800 is optimal for Theorem H); numerically diam R_j(σ) = 0.9940, 0.99880, 1, 1.00596, 1.0176 at
   σ = 0.1, 0.12, 0.125, 0.15, 0.2 (num/bandext.py, SLSQP multistart; numerical).

## Files
cert_H3.py (certificate), cert_phi_m.py (Theorem A(7) margin), run_checks.sh (reproduces all certificates, fail-closed,
~17 min), num/bandext.py, num/scanH2.py, num/hstar*.py (numerics).
