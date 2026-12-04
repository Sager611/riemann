# Review package R2 (lean58: Theorem B for n = 5, 6, 7 in Lean), 2026-12-04T13:27:25.961Z
## Source: simplex8 proof.md (paper proof; reviewer 2026-12-01: no substantive gaps), up to §3 n ≤ 7
# Simplex barrier: Borsuk holds in R^n (3 <= n <= 8) for every set containing a regular simplex of edge = diameter

Agent simplex8, 2026-12-01.  Status: proof + certified computation (scripts below); reviewer 2026-12-01 23:13 UTC: no substantive gaps (one cosmetic: empty minimum, fixed).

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

## Lean (proofs omitted; all compile; namespace Borsuk58, Borsuk58.ThmA, Borsuk58.Reg; E n = EuclideanSpace ℝ (Fin n))
### Definitions used by the final statements (LNBasic/LNRows)
def BorsukN (n : ℕ) : Prop := ∀ K : Set (E n), Bornology.IsBounded K → 0 < Metric.diam K →
  ∃ A : Fin (n + 1) → Set (E n), K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < Metric.diam K
def Splits (n : ℕ) (K : Set (E n)) : Prop :=
  ∃ A : Fin (n + 1) → Set (E n), K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1
def RegSplit (n : ℕ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 →
  (∃ v : Fin (n + 1) → E n, (∀ i, v i ∈ K) ∧ ∀ i j, i ≠ j → dist (v i) (v j) = 1) → Splits n K
(RowOn, RowsB, borsukN_iff_rowsB: see R1; borsukN_iff_rowsB (hn : 0 < n) (hB : RegSplit n) : BorsukN n ↔ RowsB n ((n+2)/(4(n+1))).)
### LNThmA.lean (algebraic Theorem A, generic n)
/-- A(t) = (n + 2 - 2t - n t²)/(n + 1). -/
noncomputable def A (n : ℕ) (t : ℝ) : ℝ := ((n : ℝ) + 2 - 2 * t - n * t ^ 2) / ((n : ℝ) + 1)

/-- The domain D_n of the reduction (proof.md Steps 2 and 4), with the W-bounds. -/
structure Dom (n : ℕ) (t δ W : ℝ) : Prop where
  t0 : 0 ≤ t
  t1 : t ≤ 1
  dlo : 1 - t ≤ ((n : ℝ) + 1) * δ
  dA : 2 * δ ≤ A n t
  W0 : 0 ≤ W
  W1 : 4 * W ^ 2 ≤ n * (A n t - 2 * δ)
  WI : W = 0 ∨ ∃ k : ℕ, 1 ≤ k ∧ k < n ∧ W ≤ k * t ∧ W ≤ ((n : ℝ) - k) * δ

/-- Φ_n of proof.md Step 5, with W, W' as variables. -/
noncomputable def Phi (n : ℕ) (t δ W t' δ' W' : ℝ) : ℝ :=
  2 * ((n : ℝ) + 1) * (min (t' * W) (δ * W') + min (t * W') (δ' * W)) + 2 - 2 * n * t * t' - 2 * (t + t')
    - 2 * ((n : ℝ) + 1) * (δ + δ')

/-- The cell P in barycentric coordinates. -/
structure InP (n : ℕ) (l : Fin (n + 1) → ℝ) : Prop where
  sum1 : ∑ i, l i = 1
  max0 : ∀ j, l j ≤ l 0
  ball : ∀ j, ∑ i, l i ^ 2 ≤ 1 + 2 * l j

/-- **Step 0.** If λ ≥ 0, then (n+1)|λ - μ|² ≤ 2n. -/
theorem step0 (hn : 0 < n) {l m : Fin (n + 1) → ℝ} (hl : InP n l) (hm : InP n m) (hpos : ∀ i, 0 ≤ l i) :
    ((n : ℝ) + 1) * ∑ i, (l i - m i) ^ 2 ≤ 2 * n := by ...

/-- Decomposition data of a point λ of P in the main case (some coordinate < 0). -/
structure Dec (n : ℕ) (l : Fin (n + 1) → ℝ) (t δ W : ℝ) (w : Fin n → ℝ) : Prop where
  l0 : ((n : ℝ) + 1) * l 0 = 1 + n * t
  lk : ∀ k : Fin n, ((n : ℝ) + 1) * l k.succ = 1 - t + ((n : ℝ) + 1) * w k
  wsum : ∑ k, w k = 0
  wle : ∀ k, w k ≤ t
  wge : ∀ k, -δ ≤ w k
  wnorm : ∑ k, w k ^ 2 ≤ A n t - 2 * δ
  Wdef : ∑ k, max (w k) 0 = W
  dom : Dom n t δ W

/-- **Steps 1–4.** A point of P with a negative coordinate has decomposition data. -/
theorem exists_dec (hn : 0 < n) {l : Fin (n + 1) → ℝ} (hl : InP n l) (hneg : ∃ j, l j < 0) :
    ∃ t δ W w, Dec n l t δ W w := by ...

/-- **Step 3 (transport).** -Σ w w' ≤ min(t'W, δW') + min(tW', δ'W). -/
theorem transport {w w' : Fin n → ℝ} {t δ W t' δ' W' : ℝ} (hw : ∑ k, w k = 0) (hw' : ∑ k, w' k = 0)
    (ht : 0 ≤ t) (ht' : 0 ≤ t') (hδ : 0 ≤ δ) (hδ' : 0 ≤ δ')
    (hle : ∀ k, w k ≤ t) (hge : ∀ k, -δ ≤ w k) (hle' : ∀ k, w' k ≤ t') (hge' : ∀ k, -δ' ≤ w' k)
    (hW : ∑ k, max (w k) 0 = W) (hW' : ∑ k, max (w' k) 0 = W') :
    -∑ k, w k * w' k ≤ min (t' * W) (δ * W') + min (t * W') (δ' * W) := by ...

/-- **Step 5.** (n+1)|λ - μ|² ≤ 2(n+1) + Φ_n for two decomposed points. -/
theorem two_point {l m : Fin (n + 1) → ℝ} {t δ W t' δ' W' : ℝ} {w w' : Fin n → ℝ}
    (hl : Dec n l t δ W w) (hm : Dec n m t' δ' W' w') :
    ((n : ℝ) + 1) * ∑ i, (l i - m i) ^ 2 ≤ 2 * ((n : ℝ) + 1) + Phi n t δ W t' δ' W' := by ...

/-- **Theorem A(n), algebraic form.** If Φ_n ≤ -η on Dom × Dom (0 ≤ η ≤ 2), then every λ, μ ∈ P satisfy
(n+1)|λ - μ|² ≤ 2(n+1) - η. -/
theorem thmA (hn : 0 < n) (η : ℝ) (hη2 : η ≤ 2)
    (hPhi : ∀ t δ W t' δ' W', Dom n t δ W → Dom n t' δ' W' → Phi n t δ W t' δ' W' ≤ -η)
    {l m : Fin (n + 1) → ℝ} (hl : InP n l) (hm : InP n m) :
    ((n : ℝ) + 1) * ∑ i, (l i - m i) ^ 2 ≤ 2 * ((n : ℝ) + 1) - η := by ...

### LNPhiChk.lean: checker definitions (evaluated by native_decide) and soundness statement (proved in Lean, standard axioms)
structure Box where
  t0 : ℚ
  t1 : ℚ
  d0 : ℚ
  d1 : ℚ
  s0 : ℚ
  s1 : ℚ
  e0 : ℚ
  e1 : ℚ

def Box.Mem (b : Box) (t δ t' δ' : ℝ) : Prop :=
  (b.t0 : ℝ) ≤ t ∧ t ≤ b.t1 ∧ (b.d0 : ℝ) ≤ δ ∧ δ ≤ b.d1 ∧ (b.s0 : ℝ) ≤ t' ∧ t' ≤ b.s1 ∧ (b.e0 : ℝ) ≤ δ' ∧
    δ' ≤ b.e1

/-- A(t) over ℚ. -/
def Aq (n : ℕ) (t : ℚ) : ℚ := ((n : ℚ) + 2 - 2 * t - n * t ^ 2) / ((n : ℚ) + 1)

theorem Aq_cast (n : ℕ) (t : ℚ) : ((Aq n t : ℚ) : ℝ) = A n (t : ℝ) := by
  unfold Aq A; push_cast; ring

/-- Integer square root by bits (structural recursion, kernel-reducible): the largest r < 2^k with r² ≤ m when
started from r = 0. -/
def isqrtAux (m : ℕ) : ℕ → ℕ → ℕ
  | 0, r => r
  | k + 1, r => if (r + 2 ^ k) * (r + 2 ^ k) ≤ m then isqrtAux m k (r + 2 ^ k) else isqrtAux m k r

/-- An upper square root (correctness is checked at run time, not assumed). -/
def sqrtUp (q : ℚ) : ℚ :=
  if q ≤ 0 then 0 else ((isqrtAux (q.num.toNat * 4 ^ 30 / q.den) 40 0 + 1 : ℕ) : ℚ) / 2 ^ 30

/-- max over k = 1..m of min(k t1, (n - k) d1), and 0. -/
def WIq (n : ℕ) (t1 d1 : ℚ) : ℕ → ℚ
  | 0 => 0
  | k + 1 => max (WIq n t1 d1 k) (min (((k + 1 : ℕ) : ℚ) * t1) (((n : ℚ) - ((k + 1 : ℕ) : ℚ)) * d1))

theorem WIq_nonneg (n : ℕ) (t1 d1 : ℚ) : ∀ m, 0 ≤ WIq n t1 d1 m
  | 0 => le_refl _
  | m + 1 => le_trans (WIq_nonneg n t1 d1 m) (le_max_left _ _)

theorem WIq_ge (n : ℕ) (t1 d1 : ℚ) : ∀ m k : ℕ, 1 ≤ k → k ≤ m →
    min ((k : ℚ) * t1) (((n : ℚ) - k) * d1) ≤ WIq n t1 d1 m
  | 0, k, h1, h2 => by omega
  | m + 1, k, h1, h2 => by
    rcases Nat.lt_or_ge k (m + 1) with h | h
    · exact le_trans (WIq_ge n t1 d1 m k h1 (by omega)) (le_max_left _ _)
    · have hk : k = m + 1 := le_antisymm h2 h
      subst hk
      exact le_max_right _ _

def loq (n : ℕ) (t1 : ℚ) : ℚ := (1 - t1) / ((n : ℚ) + 1)
def d0eq (n : ℕ) (t1 d0 : ℚ) : ℚ := max d0 (loq n t1)
def a0q (n : ℕ) (t0 t1 d0 : ℚ) : ℚ := Aq n t0 - 2 * d0eq n t1 d0
def W1q (n : ℕ) (t0 t1 d0 : ℚ) : ℚ := sqrtUp ((n : ℚ) * a0q n t0 t1 d0 / 4)
def Whq (n : ℕ) (t0 t1 d0 d1 : ℚ) : ℚ :=
  if (n : ℚ) * a0q n t0 t1 d0 / 4 ≤ W1q n t0 t1 d0 ^ 2 ∧ 0 ≤ W1q n t0 t1 d0 then
    min (W1q n t0 t1 d0) (WIq n t1 d1 (n - 1))
  else WIq n t1 d1 (n - 1)

/-- One half of a box: none if it contains no Dom point, else (lower bound for δ, upper bound for W). -/
def half (n : ℕ) (t0 t1 d0 d1 : ℚ) : Option (ℚ × ℚ) :=
  if d1 < loq n t1 then none else if a0q n t0 t1 d0 < 0 then none else some (d0eq n t1 d0, Whq n t0 t1 d0 d1)

/-- The value of the box bound (none: no Dom point in the box). -/
def boxVal (n : ℕ) (b : Box) : Option ℚ :=
  match half n b.t0 b.t1 b.d0 b.d1, half n b.s0 b.s1 b.e0 b.e1 with
  | some (d0e, W), some (e0e, W2) =>
    some (2 * ((n : ℚ) + 1) * (min (b.s1 * W) (b.d1 * W2) + min (b.t1 * W2) (b.e1 * W)) + 2
      - 2 * n * b.t0 * b.s0 - 2 * (b.t0 + b.s0) - 2 * ((n : ℚ) + 1) * (d0e + e0e))
  | _, _ => none

def boxOK (n : ℕ) (η : ℚ) (b : Box) : Bool :=
  decide (0 ≤ b.t0) && decide (0 ≤ b.s0) &&
    (match boxVal n b with
     | none => true
     | some u => decide (u ≤ -η))

/-- Split the widest coordinate (first on ties) at its midpoint. -/
def Box.split (b : Box) : Box × Box :=
  if b.d1 - b.d0 ≤ b.t1 - b.t0 ∧ b.s1 - b.s0 ≤ b.t1 - b.t0 ∧ b.e1 - b.e0 ≤ b.t1 - b.t0 then
    ({ b with t1 := (b.t0 + b.t1) / 2 }, { b with t0 := (b.t0 + b.t1) / 2 })
  else if b.s1 - b.s0 ≤ b.d1 - b.d0 ∧ b.e1 - b.e0 ≤ b.d1 - b.d0 then
    ({ b with d1 := (b.d0 + b.d1) / 2 }, { b with d0 := (b.d0 + b.d1) / 2 })
  else if b.e1 - b.e0 ≤ b.s1 - b.s0 then
    ({ b with s1 := (b.s0 + b.s1) / 2 }, { b with s0 := (b.s0 + b.s1) / 2 })
  else
    ({ b with e1 := (b.e0 + b.e1) / 2 }, { b with e0 := (b.e0 + b.e1) / 2 })

/-- Branch and bound with depth limit. -/
def bb (n : ℕ) (η : ℚ) : ℕ → Box → Bool
  | 0, b => boxOK n η b
  | k + 1, b => boxOK n η b || (bb n η k b.split.1 && bb n η k b.split.2)

def root : Box := ⟨0, 1, 0, 1, 0, 1, 0, 1⟩

/-- **Lemma Φ from a successful branch-and-bound run.** -/
theorem phi_bound {n : ℕ} {η : ℚ} {k : ℕ} (h : bb n η k root = true) :
    ∀ t δ W t' δ' W', Dom n t δ W → Dom n t' δ' W' → Phi n t δ W t' δ' W' ≤ -(η : ℝ) := ...

### LNPhiCert.lean: the three certificate runs
theorem bb5 : bb 5 (1 / 1000) 30 root = true := by native_decide
theorem bb6 : bb 6 (1 / 1000) 30 root = true := by native_decide
theorem bb7 : bb 7 (1 / 1000) 30 root = true := by native_decide

/-- **Lemma Φ(5).** -/
theorem phi5 : ∀ t δ W t' δ' W', Dom 5 t δ W → Dom 5 t' δ' W' → Phi 5 t δ W t' δ' W' ≤ -((1 / 1000 : ℚ) : ℝ) :=
  phi_bound bb5
/-- **Lemma Φ(6).** -/
theorem phi6 : ∀ t δ W t' δ' W', Dom 6 t δ W → Dom 6 t' δ' W' → Phi 6 t δ W t' δ' W' ≤ -((1 / 1000 : ℚ) : ℝ) :=
  phi_bound bb6
/-- **Lemma Φ(7).** -/
theorem phi7 : ∀ t δ W t' δ' W', Dom 7 t δ W → Dom 7 t' δ' W' → Phi 7 t δ W t' δ' W' ≤ -((1 / 1000 : ℚ) : ℝ) :=
  phi_bound bb7

### LNThmB.lean (geometry → Theorem B)
/-- Barycentric coordinates (1 - Σ c, c). -/
def lam (c : Fin n → ℝ) : Fin (n + 1) → ℝ := Fin.cons (1 - ∑ k, c k) c

/-- A point of the cell of v₀ inside all balls B(v_j, 1) has barycentric vector in P. -/
theorem lam_inP (c : Fin n → ℝ) (z : E n) (hcz : ∑ k, c k • (v k.succ - v 0) = z - v 0)
    (hz : ∀ j, dist z (v j) ≤ 1) (hcell : ∀ j, dist z (v 0) ≤ dist z (v j)) : ThmA.InP n (lam c) := by ...

/-- Squared distance = |λ - μ|²/2. -/
theorem dist_sq_lam (c d : Fin n → ℝ) (x y : E n) (hc : ∑ k, c k • (v k.succ - v 0) = x - v 0)
    (hd : ∑ k, d k • (v k.succ - v 0) = y - v 0) :
    2 * dist x y ^ 2 = ∑ i, (lam c i - lam d i) ^ 2 := by ...

/-- **Cell bound.** Under Lemma Φ(n) with margin η, two points of the cell of v₀ inside all balls B(v_j, 1) are at
squared distance ≤ 1 - η/(2(n+1)). -/
theorem cell_sq (hn : 0 < n) (η : ℝ) (hη2 : η ≤ 2)
    (hPhi : ∀ t δ W t' δ' W', ThmA.Dom n t δ W → ThmA.Dom n t' δ' W' → ThmA.Phi n t δ W t' δ' W' ≤ -η)
    (x y : E n) (hx : ∀ j, dist x (v j) ≤ 1) (hy : ∀ j, dist y (v j) ≤ 1)
    (hcx : ∀ j, dist x (v 0) ≤ dist x (v j)) (hcy : ∀ j, dist y (v 0) ≤ dist y (v j)) :
    2 * ((n : ℝ) + 1) * dist x y ^ 2 ≤ 2 * ((n : ℝ) + 1) - η := by ...

/-- **Theorem B from Lemma Φ(n).** If Φ_n ≤ -η (0 < η ≤ 2) on Dom × Dom, then every compact K ⊂ ℝⁿ of diameter 1
containing a unit regular simplex splits into its n + 1 nearest-vertex cells. -/
theorem regSplit_of_phi (hn : 0 < n) (η : ℝ) (hη0 : 0 < η) (hη2 : η ≤ 2)
    (hPhi : ∀ t δ W t' δ' W', ThmA.Dom n t δ W → ThmA.Dom n t' δ' W' → ThmA.Phi n t δ W t' δ' W' ≤ -η) :
    RegSplit n := by ...

/-- **Theorem B, n = 5.** -/
theorem reg5 : RegSplit 5 := ...

/-- **Theorem B, n = 6.** -/
theorem reg6 : RegSplit 6 := ...

/-- **Theorem B, n = 7.** -/
theorem reg7 : RegSplit 7 := ...

/-- **n = 5 with Theorem B.** Borsuk(5) ⟺ rows m = 3, 4, 5 on [7/24, (m-1)/(2m)] and the top row m = 6 on [7/24, 5/12). -/
theorem borsuk5_iff_rowsB : BorsukN 5 ↔
    RowOn 5 3 (Set.Icc (7/24) (1/3)) ∧ RowOn 5 4 (Set.Icc (7/24) (3/8)) ∧ RowOn 5 5 (Set.Icc (7/24) (2/5)) ∧
    RowOn 5 6 (Set.Ico (7/24) (5/12)) := by ...

/-- **n = 6 with Theorem B.** -/
theorem borsuk6_iff_rowsB : BorsukN 6 ↔
    RowOn 6 3 (Set.Icc (2/7) (1/3)) ∧ RowOn 6 4 (Set.Icc (2/7) (3/8)) ∧ RowOn 6 5 (Set.Icc (2/7) (2/5)) ∧
    RowOn 6 6 (Set.Icc (2/7) (5/12)) ∧ RowOn 6 7 (Set.Ico (2/7) (3/7)) := by ...

/-- **n = 7 with Theorem B.** -/
theorem borsuk7_iff_rowsB : BorsukN 7 ↔
    RowOn 7 3 (Set.Icc (9/32) (1/3)) ∧ RowOn 7 4 (Set.Icc (9/32) (3/8)) ∧ RowOn 7 5 (Set.Icc (9/32) (2/5)) ∧
    RowOn 7 6 (Set.Icc (9/32) (5/12)) ∧ RowOn 7 7 (Set.Icc (9/32) (3/7)) ∧ RowOn 7 8 (Set.Ico (9/32) (7/16)) := by ...

## #print axioms (compile logs)
# #print axioms of every main lean58 theorem (Lean v4.35.0-rc2, Mathlib 065356127b); from Borsuk/.scratch/lean58/build/*.log
LNBasic.lean (errors: 0)
  Borsuk58.borsukN_iff_unit: [propext, Classical.choice, Quot.sound]
  Borsuk58.exists_minBall: [propext, Classical.choice, Quot.sound]
  Borsuk58.centerInHull: [propext, Classical.choice, Quot.sound]
  Borsuk58.contact_normal_form: [propext, Classical.choice, Quot.sound]
  Borsuk58.jung: [propext, Classical.choice, Quot.sound]
  Borsuk58.jung_eq: [propext, Classical.choice, Quot.sound]
LNRows.lean (errors: 0)
  Borsuk58.borsukN_iff_rows_of_low: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsukN_iff_rowsB_of_low: [propext, Classical.choice, Quot.sound]
  Borsuk58.rowOn_of_fin: [propext, Classical.choice, Quot.sound]
  Borsuk58.ruleOn_of_fin: [propext, Classical.choice, Quot.sound]
  Borsuk58.splits_finset_iff: [propext, Classical.choice, Quot.sound]
  Borsuk58.not_borsukN_of_finset: [propext, Classical.choice, Quot.sound]
  Borsuk58.rule_of_contactCell: [propext, Classical.choice, Quot.sound]
  Borsuk58.rule_of_capCyl: [propext, Classical.choice, Quot.sound]
LNCone.lean (errors: 0)
  Borsuk58.Cone.exists_frame: [propext, Classical.choice, Quot.sound]
  Borsuk58.Cone.cone_ineq: [propext, Classical.choice, Quot.sound]
  Borsuk58.Cone.low_regime: [propext, Classical.choice, Quot.sound]
LNMain.lean (errors: 0)
  Borsuk58.borsukN_iff_rows: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsukN_iff_rowsB: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsuk5_iff_rows: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsuk6_iff_rows: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsuk7_iff_rows: [propext, Classical.choice, Quot.sound]
  Borsuk58.borsuk8_iff_rows: [propext, Classical.choice, Quot.sound]
LNThmA.lean (errors: 0)
  Borsuk58.ThmA.step0: [propext, Classical.choice, Quot.sound]
  Borsuk58.ThmA.exists_dec: [propext, Classical.choice, Quot.sound]
  Borsuk58.ThmA.two_point: [propext, Classical.choice, Quot.sound]
  Borsuk58.ThmA.thmA: [propext, Classical.choice, Quot.sound]
LNPhiChk.lean (errors: 0)
  Borsuk58.ThmA.phi_bound: [propext, Classical.choice, Quot.sound]
LNPhiCert.lean (errors: 0)
  Borsuk58.ThmA.phi5: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb5._native.native_decide.ax_1_1]
  Borsuk58.ThmA.phi6: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb6._native.native_decide.ax_1_1]
  Borsuk58.ThmA.phi7: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb7._native.native_decide.ax_1_1]
LNThmB.lean (errors: 0)
  Borsuk58.Reg.regSplit_of_phi: [propext, Classical.choice, Quot.sound]
  Borsuk58.Reg.reg5: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb5._native.native_decide.ax_1_1]
  Borsuk58.Reg.reg6: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb6._native.native_decide.ax_1_1]
  Borsuk58.Reg.reg7: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb7._native.native_decide.ax_1_1]
  Borsuk58.borsuk5_iff_rowsB: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb5._native.native_decide.ax_1_1]
  Borsuk58.borsuk6_iff_rowsB: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb6._native.native_decide.ax_1_1]
  Borsuk58.borsuk7_iff_rowsB: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bb7._native.native_decide.ax_1_1]

