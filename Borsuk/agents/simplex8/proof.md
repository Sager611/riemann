# Simplex barrier: Borsuk holds in R^n (3 <= n <= 8) for every set containing a regular simplex of edge = diameter

Agent a research track, 2026-12-01.  Status: proof + certified computation (scripts below); reviewer 2026-12-01 23:13 UTC: no substantive gaps (one cosmetic: empty minimum, fixed).

## Statement
**Theorem B.** Let 3 <= n <= 8 and let K ⊂ R^n be bounded with diam K = 1, containing the vertices v_0, ..., v_n of a
regular simplex of edge 1.  Then K = F_0 ∪ ... ∪ F_n with diam F_i < 1 for every i.

Equivalent form: K attains equality in Jung's theorem (circumradius sqrt(n/(2(n+1)))).  Consequence: a Borsuk
counterexample in R^n, n <= 8, contains no n+1 points pairwise at distance = its diameter (for finite sets: its diameter
graph has clique number <= n).

## 1. Reduction to the outer body
WLOG K is compact (closure: same diameter, a partition of the closure restricts to K).  Jung: K lies in a closed ball of
radius R_n = sqrt(n/(2(n+1))); its minimal enclosing ball B has radius r <= R_n, contains the simplex, whose unique minimal
enclosing ball is its circumball B(c, R_n); hence r = R_n and B = B(c, R_n).  Also K ⊂ B(v_j, 1) (diam K = 1, v_j ∈ K).
So K ⊂ Omega := B(c, R_n) ∩ ⋂_j B(v_j, 1).  (Jung is not even needed: ⋂_j B(v_j, 1) ⊂ B(c, R_n), since in the barycentric
coordinates below |λ|^2 <= 1 + 2 min λ < 1 if min λ < 0, and |λ|^2 <= (Σλ)^2 = 1 if λ >= 0.)  C_i := {x : |x - v_i| <= |x - v_j| ∀j} (closed Voronoi cells).

Barycentric coordinates: x = Σ λ_i v_i, Σ λ_i = 1 (N := n+1 coordinates).  Realising v_i = e_i/sqrt2 in R^N:
|x - y|^2 = |λ - μ|^2/2;  c ↔ (1/N)1;  |x - c| <= R_n ⇔ |λ|^2 <= 1;  |x - v_j| <= 1 ⇔ |λ|^2 <= 1 + 2λ_j;
x ∈ C_i ⇔ λ_i = max λ.  So Omega ⇔ |λ|^2 <= 1 + 2 min(0, min_j λ_j).  P := C_0 ∩ Omega (by symmetry all cells alike).

## 2. Theorem A (cell diameter)
**Theorem A.** For λ, μ ∈ P: if n <= 7 then |λ - μ|^2 < 2; if n = 8 then |λ - μ|^2 <= 2 with equality iff
{λ, μ} = {λ_S, λ_T}, where λ_S := (1/3)1_S - (1/6)1_{S^c}, |S| = |T| = 5, S ∩ T = {0}.
(Hence diam(C_i ∩ Omega) < 1 for n <= 7 by compactness, and = 1 for n = 8 with unit pairs exactly (x_S, x_T), S ∩ T = {i}.)

*Check of the equality case:* λ_S ∈ P (Σ = 5/3 - 4/6 = 1, |λ_S|^2 = 2/3 = 1 + 2(-1/6), λ_0 = 1/3 = max) and
|λ_S - λ_T|^2 = 8 (1/2)^2 = 2.

**Step 0 (a >= 0 or b >= 0).**  a := min λ, b := min μ, a_- := min(a,0).  |λ-μ|^2 = |λ|^2 + |μ|^2 - 2<λ,μ>
<= 2 + 2a_- + 2b_- - 2<λ,μ>.  If a >= 0: λ >= 0, Σλ = 1, μ_i >= b_-, so <λ,μ> >= b_-, giving |λ-μ|^2 <= 2;
equality needs |λ|^2 = 1 with λ >= 0, Σλ = 1, i.e. λ = e_0 (λ ∈ C_0), and then μ_0 = <λ,μ> = b_- <= 0, impossible since
μ_0 = max μ >= 1/N.  Same if b >= 0.  So from now on a, b < 0 ("main case").

**Step 1 (axial/transverse split).**  Write λ = c + t(e_0 - c) + w with w_0 = 0, Σ_{i>=1} w_i = 0, i.e.
λ_0 = 1/N + n t/N, λ_i = (1-t)/N + w_i.  Since |e_0 - c|^2 = n/N and w ⟂ e_0 - c:
|λ - μ|^2 = (n/N)(t - t')^2 + |w - w'|^2.   (μ ↔ t', w'.)   0 <= t <= 1 (λ_0 is the max, and λ_0 <= |λ| <= 1).

**Step 2.**  Cell: λ_0 >= λ_i ⇔ w_i <= t.  Put δ := -min_i w_i, so a = (1-t)/N - δ < 0, and W := Σ w_i^+ = Σ w_i^-.
Omega: 1/N + (n/N)t^2 + |w|^2 = |λ|^2 <= 1 + 2a  ⇔  |w|^2 <= A(t) - 2δ,   A(t) := (n + 2 - 2t - n t^2)/N.

**Step 3 (transport).**  -<w,w'> <= Σ_i w_i^- w'_i^+ + Σ_i w_i^+ w'_i^- (same-sign products are >= 0), and
Σ w_i^- w'_i^+ <= min(||w^-||_inf ||w'^+||_1, ||w^-||_1 ||w'^+||_inf) <= min(δ W', W t'), similarly the other sum
<= min(t W', W δ').  So -<w,w'> <= X := min(t'W, δW') + min(tW', δ'W).

**Step 4.**  With k_± := #{i : ±w_i > 0}, k_+ + k_- <= n: W <= k_+ t and W <= k_- δ, so
W <= W_I := max_{1<=k<=n-1} min(k t, (n-k) δ);  Cauchy–Schwarz |w|^2 >= W^2 (1/k_+ + 1/k_-) >= 4W^2/n, so
W <= W_1 := sqrt(n (A(t) - 2δ)/4).

**Step 5.**  Steps 1–3: |λ-μ|^2 <= (n/N)(t-t')^2 + A(t) + A(t') - 2δ - 2δ' + 2X = 2 + Φ/N with
Φ := 2N X + 2 - 2n t t' - 2(t + t') - 2N(δ + δ')   [using (n/N)(t-t')^2 + A(t) + A(t') = (2n + 4 - 2n t t' - 2t - 2t')/N].
Φ is nondecreasing in W, W' (X is), so Φ <= Φ_n(t, δ, t', δ') := Φ with W = min(W_1, W_I), W' likewise.
Main-case points satisfy (t, δ) ∈ D_n := {0 <= t <= 1, δ >= (1-t)/N, 2δ <= A(t)}.

**Lemma Φ (certified computation).**  (i) n = 3..7: Φ_n < 0 on D_n × D_n.  (ii) n = 8: Φ_8 < 0 on D_8 × D_8 except at
p* := (t, δ, t', δ') = (1/4, 1/4, 1/4, 1/4), where Φ_8 = 0.
*Proof.*  Outside the box B* := {|t - 1/4|, |δ - 1/4|, |t' - 1/4|, |δ' - 1/4| <= 1/32} (whole domain for n <= 7):
`cert_phi.py`, exact rational branch and bound on [0,1]^4 with dyadic boxes.  On a box, Φ_n is bounded above by
monotonicity: A is decreasing on [0,1]; W_1 uses (t_lo, δ_lo,eff) with δ_lo,eff = max(δ_lo, (1 - t_hi)/N) and sqrt rounded up
(isqrt); W_I uses (t_hi, δ_hi); X is nondecreasing in t, δ, t', δ', W, W'; R := 2n t t' + 2t + 2t' + 2N(δ + δ') - 2 is
increasing; boxes with δ_hi < (1 - t_hi)/N or 2δ_lo,eff > A(t_lo) contain no domain point.  Every box is certified
(upper bound < 0), empty, or inside B*: n = 3..7: 357 / 781 / 1,741 / 3,877 / 9,491 boxes, 0 failures; n = 8: 36,833
boxes, 16 inside B*, 0 failures.  Inside B* (n = 8): `cert_local8.py`.  There W_I = min(4t, 4δ) (ρ = 1/32 < 1/28) and
W_1 <= L_1 := 1 - (2/3)(t - 1/4) - 2(δ - 1/4) (tangent plane of the concave W_1 at p*), so Φ_8 <= min of 36 quadratic
polynomials P_k(d) = l_k(d) + q_k(d) (d := (t, δ, t', δ') - p*, no constant term).  For each face {d_m = ±1} of the unit
cube an exact rational probability vector θ gives max_face Σθ_k l_k <= -8; and |q_k(d)| <= 160 |d|_inf^2.  Hence
Φ_8(p* + d) <= -8 r + 160 r^2 <= -3r < 0 for 0 < r = |d|_inf <= 1/32.  ∎
Sanity: the same branch and bound fails for n = 9 (7,269 failed boxes; the true n = 9 cell diameter is 1.0176 > 1) and
for n = 8 without B* (all 816 failures adjacent to p*).

**Proof of Theorem A.**  Main case: |λ-μ|^2 <= 2 + Φ_n(t,δ,t',δ')/N < 2 except, for n = 8, when (t,δ,t',δ') = p*.
Then |w|^2, |w'|^2 <= A(1/4) - 1/2 = 1/2 and |w - w'|^2 = 2 force w' = -w, |w| = 1/sqrt2; the cell constraints give
w_i <= 1/4 and -w_i <= 1/4, so |w_i| = 1/4 for all 8 coordinates, four of each sign; then λ_i = 1/12 ± 1/4 ∈ {1/3, -1/6},
λ_0 = 1/3: λ = λ_S, μ = λ_T with S ∩ T = {0}, |S| = |T| = 5.  ∎

## 3. Proof of Theorem B
**n <= 7:** F_i := K ∩ C_i; diam F_i <= diam(C_i ∩ Omega) < 1 (Theorem A + compactness).

**n = 8.**  Points x_S (S a 5-subset of Z_9 = {0..8}, λ = λ_S): x_S ∈ C_j ⇔ j ∈ S.  By Theorem A the unit pairs inside
C_j ∩ Omega are exactly {x_S, x_T} with S ∩ T = {j}; for fixed S ∋ j the partner is unique: T_j(S) := {j} ∪ S^c.

*Tie-break rule.*  f(S) := min{ j ∈ S : j+1 (mod 9) ∉ S } (a cyclic run-end of S; exists since ∅ ≠ S ≠ Z_9).
If S ∩ T = {j} and f(S) = j, then j+1 ∉ S, so j+1 ∈ T (S ∪ T = Z_9), so j is not a run-end of T: f(T) ≠ j.

*Lemma B (sharpness).*  There is κ > 0 such that for every 5-set S, j ∈ S, T = T_j(S) and z ∈ C_j ∩ Omega:
|z - x_S|^2 <= 1 - κ |z - x_T|.
*Proof.*  By symmetry take j = 0, S = {0..4}, T = {0,5,6,7,8}.  At x_T the active constraints of C_0 ∩ Omega are the
spheres |x - v_m| <= 1 (m = 1..4; normal ∝ λ_T - e_m) and the cells λ_m <= λ_0 (m = 5..8; normal ∝ e_m - e_0); the ball
B(c, R_8) and all other constraints are inactive (|λ_T|^2 = 2/3 < 1).  `cert_sharp8.py` (exact): the 8 normals are linearly
independent and λ_T - λ_S = Σ (3/10)(λ_T - e_m) + Σ (1/10)(e_m - e_0), all coefficients > 0.  For z ∈ C_0 ∩ Omega, u := z - x_T
satisfies <ν_k, u> <= 0 for all 8 normals (sphere: |z - v_m|^2 <= 1 = |x_T - v_m|^2 gives 2<x_T - v_m, u> <= -|u|^2).
With M the (invertible) normal matrix: <x_T - x_S, u> = Σ γ_k <ν_k, u> <= -γ_min |Mu|_1 <= -c|u|, c := γ_min/||M^{-1}|| > 0.
So |z - x_S|^2 = 1 + 2<x_T - x_S, u> + |u|^2 <= 1 - c|u| for |u| <= c.  For |u| >= c: the compact set
{z ∈ C_0 ∩ Omega : |z - x_T| >= c} contains no unit partner of x_S (Theorem A), so |z - x_S|^2 <= 1 - ε there, ε > 0, and
|z - x_T| <= 1.  Take κ := min(c, ε).  ∎

*Parts.*  Let 𝒮 := {S : x_S ∈ K}.  Choose 0 < r < min( (1 - sqrt3/2)/2,  κ/2,  min{1 - sqrt(1 - κ dist(x_T, K)) :
S ∈ 𝒮, T = T_{f(S)}(S) ∉ 𝒮} ) (dist(x_T, K) > 0 for x_T ∉ K since K is closed; an empty minimum is +∞).  Define
A_j := (K ∩ C_j) \ ⋃{ B°(x_S, r) : S ∈ 𝒮, j ∈ S, f(S) ≠ j },   F_j := A_j ∪ ⋃{ K ∩ B̄(x_S, r) : S ∈ 𝒮, f(S) = j }.
F_j is closed.  Cover: z ∈ K lies in some C_j; if z ∉ A_j it lies in B°(x_S, r) with f(S) ≠ j, hence in F_{f(S)}.
No unit pair in F_j (then diam F_j < 1, as F_j is compact and diam K = 1).  Let y, z ∈ F_j, |y - z| = 1.
(i) y, z ∈ A_j: by Theorem A {y, z} = {x_S, x_T}, S ∩ T = {j}, S, T ∈ 𝒮; by the rule f(S) ≠ j or f(T) ≠ j, say f(S) ≠ j;
then x_S ∈ B°(x_S, r) was removed from A_j: contradiction.
(ii) y ∈ B̄(x_S, r), z ∈ B̄(x_{S'}, r), f(S) = f(S') = j: S = S' gives |y - z| <= 2r < 1; otherwise j ∈ S ∩ S' ≠ {j}
(rule), so |S ∩ S'| >= 2 and |x_S - x_{S'}|^2 = (5 - |S ∩ S'|)/4 <= 3/4, |y - z| <= sqrt3/2 + 2r < 1.
(iii) y ∈ K ∩ B̄(x_S, r) with f(S) = j, z ∈ A_j; T := T_j(S); Lemma B: |z - x_S|^2 <= 1 - κ|z - x_T|.
 - T ∈ 𝒮: f(T) ≠ j, so B°(x_T, r) was removed: |z - x_T| >= r.  Identity (d = x_S - x_T, |d| = 1, u = y - x_S,
   v = z - x_T): |y - z|^2 = 1 + (|y - x_T|^2 - 1) + (|z - x_S|^2 - 1) - 2<u, v>.  Here |y - x_T| <= 1 (both in K), so
   |y - z|^2 <= 1 - κ|v| + 2r|v| < 1 (r < κ/2, |v| >= r > 0).
 - T ∉ 𝒮: |z - x_T| >= dist(x_T, K), so |y - z| <= r + sqrt(1 - κ dist(x_T, K)) < 1 by the choice of r.
(iv) the symmetric case.  ∎

## 4. Corollary C (completion criterion)  [reviewer 2026-12-02: no gaps, with §1 remark and Corollary D]
Let 3 <= n <= 8.  Every set X ⊂ R^n with diam X = 1 and X ⊂ ⋂_j B(v_j, 1) for some regular simplex {v_j} of edge 1
splits into n+1 parts of diameter < 1.
*Proof.* K := X ∪ {v_j} has diameter 1 and contains the simplex; apply Theorem B and restrict the parts to X.  ∎
(By the Jung argument of §1 such X automatically lies in B(c, R_n).)  Example: every diameter-1 subset of the integer pools of
the brief ({m ∈ Z^9 : Σm = d, |m - d e_i|^2 <= 2d^2 ∀i}, code/an_pool.py) is 9-colourable: these pools are dead.

## 5. Corollary D (beyond the full simplex: completions)
Let 3 <= n <= 8, diam X = 1, and let V ⊂ X be a regular simplex of edge 1 with m <= n+1 vertices.  If some completion
Δ ⊃ V to a regular n-simplex of edge 1 has X ⊂ ⋂_{a ∈ Δ \ V} B(a, 1), then X splits into n+1 parts (Corollary C).
Sufficient: all barycentric coordinates (w.r.t. Δ) of every x ∈ X at the added vertices are >= 0.  [If the minimum
coordinate of λ(x) sits at a vertex of V, |λ|^2 <= 1 + 2 min λ <= 1 + 2λ_a; otherwise all coordinates are >= 0 and
|λ|^2 <= 1 <= 1 + 2λ_a.]
- m = n (V a regular (n-1)-simplex, hyperplane H, apexes a±): X on one closed side of H  =>  X ⊂ B(a±, 1)  =>  fine.
  So a counterexample in R^n (n <= 8) containing n points pairwise at distance diam X has points strictly on both sides
  of their hyperplane.  (Numerically, n = 8, both sides allowed: the Voronoi cells of V within ⋂B(v_j,1) can contain unit
  pairs of X (k8hard.py), so the ninth colour must be used X-dependently; open.)
- m = n-1: the added pair (a, b) rotates in the 2-plane orthogonal to aff V; the sufficient condition says the projection
  of X to that plane lies in a wedge at the centre of V with angle arccos(1/n) (= arccos((2h^2-1)/(2h^2)), h^2 = n/(2(n-1));
  n = 8: 82.8°), for some rotation.
- Near-Jung contact simplices without unit edges (n = 8): random 1% perturbations of the regular simplex on a sphere,
  rescaled to max edge 1 (circumradius 0.97-0.985 R_8, min edge 0.95-0.97): Voronoi cells of the contact points inside
  B(c, r) ∩ ⋂B(p_j, 1) have diameter 1.03-1.06 (nearjung.py, numerical): the exact criticality of the regular simplex
  turns into an excess as soon as the forcing K_9 is lost; whether the lost colour forcing compensates is open.

## Reproduce
`bash Borsuk/agents/simplex8/run_certs.sh` (exact arithmetic; < 1 min).  Numerics behind the picture:
`cellmax2.py n STARTS SEED diam` — local maxima of the cell diameter are complementary two-level pairs
(n = 7: |λ-μ|^2 = 1.899 (5+4 split); n = 8: 2 (5+5); n = 9: 2.071 (6+5)).
