# Review package R4 (lean58: sharp central-cone low regime, LOW.md §2–§4), 2026-12-04T15:12:39.830Z
## Source (rows58 LOW.md §2–4, proved, two reviewers)
## 2. Theorem LR (maximal angle of a simplex Voronoi cone) — proved
Let v_0..v_n be the unit vertices of a regular simplex centred at 0 and C = {z : ⟨z, v_0⟩ ≥ ⟨z, v_j⟩ ∀j} (the Voronoi cone of
v_0, a closed convex cone). Then for all x, y ∈ C:
  **⟨x, y⟩ ≥ −c_n |x||y|,  c_n² = max_{1≤k≤n−1} k(n−k)/((k+1)(n−k+1)),**
i.e. c_n = n/(n+2) (n even), c_n = √((n−1)/(n+3)) (n odd). Equality for x, y ≠ 0 holds exactly for x ∝ −Σ_{a∈S} v_a,
y ∝ −Σ_{a∈T} v_a with S ⊔ T = {1..n}, {|S|, |T|} = {⌊n/2⌋, ⌈n/2⌉}.
(n = 4: c = 2/3, 131.81°; n = 5: 1/√2, 135°; n = 6: 3/4, 138.59°; n = 7: √(3/5), 140.77°; n = 8: 4/5, 143.13°.)

*Coordinates.* Embed v_i ∝ e_i − 𝟙/N in 𝟙^⊥ ⊂ ℝ^N; ⟨z, v_j⟩ ∝ z_j, so C = {z ∈ 𝟙^⊥ : z_0 = max_j z_j}. Every z ∈ C is
z = −Pp with P = I − J/N and p ≥ 0, p_0 = 0 (p_j = z_0 − z_j); conversely −Pp ∈ C for such p. Dropping p_0, the inner
product is ⟨−Pp, −Pp'⟩ = Q(p, p') := ⟨p, p'⟩ − σσ'/N (σ = Σp, σ' = Σp'), on ℝⁿ; Q is positive definite (eigenvalues 1, 1/N).
So the claim is: f(p, p') := Q(p, p')/√(Q(p, p)Q(p', p')) ≥ −c_n for p, p' ∈ ℝⁿ_{≥0} \ {0}.

*Proof.* f is continuous, scale-invariant in each argument, so it attains its minimum c on the compact set
{p, p' ≥ 0, Q(p,p) = Q(p',p') = 1}; normalise so. Since f(e_1, e_2) = −1/n < 0, c < 0; and c > −1 (Q(p,p') = −1 would force
p' = −p by Cauchy–Schwarz). At the minimiser, first-order conditions over the polyhedral set ℝⁿ_{≥0} × ℝⁿ_{≥0} (linear
constraints: no qualification needed) read, with g := Mp' − cMp and g' := Mp − cMp' (M the matrix of Q, (Mp)_a = p_a − σ/N):
g_a = 0 if p_a > 0, g_a ≥ 0 if p_a = 0; the same for g', p'.
1. *No empty coordinate:* if p_a = p'_a = 0 then g_a = −σ'/N + cσ/N < 0 (σ, σ' > 0, c < 0). Contradiction.
2. *Shared coordinates:* if p_a, p'_a > 0 then (Mp')_a = c(Mp)_a and (Mp)_a = c(Mp')_a, so (1 − c²)(Mp)_a = 0:
   p_a = σ/N, p'_a = σ'/N.
3. *Private coordinates:* if p_a > 0 = p'_a then g_a = 0 gives p_a = σ/N + σ'/(|c|N); symmetrically p'_a = σ'/N + σ/(|c|N).
With s shared, k p-private and l p'-private coordinates (s + k + l = n by 1), summing p and p':
σ = (s + k)σ/N + kσ'/(|c|N) ⇒ |c|(l + 1)σ = kσ', and |c|(k + 1)σ' = lσ. Multiplying (σσ' > 0):
  **c² = kl/((k+1)(l+1)).**
This increases in k and l, so with k + l ≤ n it is at most max_k k(n−k)/((k+1)(n−k+1)), attained only for s = 0 and the
balanced split (the function k ↦ k(n−k)/((k+1)(n−k+1)) has derivative of the sign of 1/(k(k+1)) − 1/((n−k)(n−k+1)), so it
peaks at k = n/2, resp. k = (n±1)/2). Every minimiser has this form, with p constant on S, p' constant on T; conversely
p = 1_S, p' = 1_T attains f = −√(kl/((k+1)(l+1))) (direct computation: Q(1_S,1_T) = −kl/N, Q(1_S,1_S) = k(l+1)/N). ∎

## 3. Corollary LOW(n) — proved (uniform margin, every bounded set)
Let K ⊂ ℝⁿ have diam K = 1 and K ⊂ B̄(o, √r) with
  **r < r₀(n) := 1/(2(1 + c_n)).**
For any regular simplex centred at o, the N closed cones o + C_k cover ℝⁿ, and diam(K ∩ (o + C_k))² ≤ r/r₀(n) < 1.
*Proof.* x, y ∈ C_k ∩ B̄(0, √r): |x − y|² = |x|² + |y|² − 2⟨x, y⟩ ≤ |x|² + |y|² + 2c_n|x||y| ≤ 2r(1 + c_n). ∎
The bound is attained (x, y extremal in Theorem LR, |x| = |y| = √r), also in the smallest-ball setting (review 1): for
extremal unit a, b ∈ C and d := −(a + b)/|a + b|, K := √r₀ conv{a, b, d} has diam K = 1 (⟨a, d⟩ = ⟨b, d⟩ =
−√((1 − c_n)/2) ≥ −c_n), smallest ball B(0, √r₀) (0 ∈ conv{a, b, d} with positive weights), and the open edge
(√r₀ a, √r₀ b) lies in the interior of the cone (all cone coordinates p_j > 0, the endpoint supports being complementary),
so every tie-breaking puts the whole open edge in one part, of diameter 1: r₀(n) is the exact threshold
of the rule 'central fan of one given rotation'. (Set-dependent rotations go further: §6 of TOP/UB notes.)
No finite-set bridge is needed: the statement is for every bounded K (apply it to the closure).

| n | c_n | max cone angle | **r₀(n)** exact | r₀(n) ≈ | identity bound (n+2)/(4(n+1)) (§4) |
|---|---|---|---|---|---|
| 4 | 2/3 | 131.810° | 3/10 | 0.300000 | 3/10 (= r₀, Lean: `low_regime`) |
| 5 | 1/√2 | 135.000° | (2 − √2)/2 | 0.292893 | 7/24 = 0.291667 |
| 6 | 3/4 | 138.590° | 2/7 | 0.285714 | 2/7 (= r₀) |
| 7 | √(3/5) | 140.768° | (5 − √15)/4 | 0.281754 | 9/32 = 0.281250 |
| 8 | 4/5 | 143.130° | 5/18 | 0.277778 | 5/18 (= r₀) |

The review's candidate (LEDGER § Shared) is confirmed: its 'centroid directions of the two halves' are the extremal
pairs of Theorem LR.

## 4. Rational identity (Lean-friendly; sharp for even n) — proved
Unit generators w_a = −v_a (a = 1..n) of C have Gram G = ((n+1)/n)I − (1/n)J; x = As, y = At with s, t ≥ 0 (A = [w_1..w_n]).
With p = s + t, q = s − t, z̄ = Σz/n, z° = z − z̄𝟙 (so |Az|² = z̄² + ((n+1)/n)|z°|²) and |p|² − |q|² = 4 s·t:
  **(n+1)|x + y|² − |x − y|² = (n+1)|p°|² + n q̄² + (4(n+1)/n) s·t ≥ 0,**
hence |x − y|² ≤ (2(n+1)/(n+2))(|x|² + |y|²) (the n-dimensional form of `Cone.cone_sq`, which is the case n = 4 with
coefficients 5/6, 5/6, 1/24 = the identity divided by n + 2). For x, y ∈ B̄(0, √r): |x − y|² ≤ 4(n+1)r/(n+2) < 1 iff
r < (n+2)/(4(n+1)). Nonzero equality needs p° = 0, q̄ = 0, s·t = 0: a balanced complementary split, possible only for n even, where
the bound equals r₀(n). For odd n it loses 0.00123 (n = 5) and 0.00050 (n = 7) against r₀(n).


## Lean (proofs omitted; all compile with Lean v4.35.0-rc2 + Mathlib, namespace Borsuk58; no sorry)
Shared (LNRows): def LowRegime (n : ℕ) (r₀ : ℝ) : Prop := ∀ (K : Set (E n)) (c : E n) (ρ : ℝ), K ⊆ Metric.closedBall c ρ → ρ ^ 2 < r₀ → Splits n K;  Splits n K := ∃ A : Fin (n + 1) → Set (E n), K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1;  E n = EuclideanSpace ℝ (Fin n).
borsukN_iff_rowsB_of_low (r₀ : ℝ) (h14 : 1/4 < r₀) (hlow : LowRegime n r₀) (hB : RegSplit n) : BorsukN n ↔ RowsB n r₀ (reviewed in R1/R1b; RowsB n r₀ := (∀ m, 3 ≤ m → m ≤ n → RowOn n m (Set.Icc r₀ (rowTop m))) ∧ RowOn n (n + 1) (Set.Ico r₀ (rowTop (n + 1))), rowTop m = (m-1)/(2m)); Reg.reg5, Reg.reg7 : RegSplit 5/7 (reviewed R2).
### LNCone.lean (frame, reviewed in R1)
/-- A regular-simplex frame: n + 1 unit vectors with pairwise inner product -1/n. -/
def IsFrame (u : Fin (n + 1) → E n) : Prop := ∀ i j, ⟪u i, u j⟫_ℝ = if i = j then 1 else -1 / (n : ℝ)

/-- Cone with apex c around u_i. -/
def cone (u : Fin (n + 1) → E n) (c : E n) (i : Fin (n + 1)) : Set (E n) :=
  {x | ∀ j, ⟪x - c, u j⟫_ℝ ≤ ⟪x - c, u i⟫_ℝ}

theorem cone_cover (u : Fin (n + 1) → E n) (c x : E n) : ∃ i, x ∈ cone u c i := by ...

theorem exists_frame (hn : 0 < n) : ∃ u : Fin (n + 1) → E n, IsFrame u := by ...

### LNLowOdd.lean (namespace LowOdd)
/-- Q(p, q) = ⟨p, q⟩ - (Σp)(Σq)/(n+1). -/
noncomputable def Qf (n : ℕ) (p q : Fin n → ℝ) : ℝ :=
  ∑ a, p a * q a - (∑ a, p a) * (∑ a, q a) / ((n : ℝ) + 1)

/-- G_c(p, q) = c (Q(p,p) + Q(q,q)) + 2 Q(p,q). -/
noncomputable def G (n : ℕ) (c : ℝ) (p q : Fin n → ℝ) : ℝ := c * (Qf n p p + Qf n q q) + 2 * Qf n p q

/-- Q(p,p) ≥ |p|²/(n+1). -/
theorem Qf_self_ge (p : Fin n → ℝ) : (∑ a, p a ^ 2) / ((n : ℝ) + 1) ≤ Qf n p p := by ...

/-- **First-order conditions** at a zero of G_c ≥ 0 on the orthant. -/
theorem kkt {c : ℝ} (hc : 0 ≤ c) (hG : ∀ p q : Fin n → ℝ, (∀ a, 0 ≤ p a) → (∀ a, 0 ≤ q a) → 0 ≤ G n c p q)
    {p q : Fin n → ℝ} (hp : ∀ a, 0 ≤ p a) (hq : ∀ a, 0 ≤ q a) (h0 : G n c p q = 0) (a : Fin n) :
    0 ≤ c * (p a - (∑ b, p b) / ((n : ℝ) + 1)) + (q a - (∑ b, q b) / ((n : ℝ) + 1)) ∧
    (0 < p a → c * (p a - (∑ b, p b) / ((n : ℝ) + 1)) + (q a - (∑ b, q b) / ((n : ℝ) + 1)) = 0) := by ...

/-- The counting identity at a zero of G_{c} (0 < c < 1, σ, σ' > 0): c²(k+1)(l+1) = k l, k + l ≤ n. -/
theorem count_identity {c : ℝ} (hc0 : 0 < c) (hc1 : c < 1)
    (hG : ∀ p q : Fin n → ℝ, (∀ a, 0 ≤ p a) → (∀ a, 0 ≤ q a) → 0 ≤ G n c p q)
    {p q : Fin n → ℝ} (hp : ∀ a, 0 ≤ p a) (hq : ∀ a, 0 ≤ q a) (h0 : G n c p q = 0)
    (hσ : 0 < ∑ b, p b) (hσ' : 0 < ∑ b, q b) :
    ∃ k l : ℕ, k + l ≤ n ∧ c ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1) = k * l := by ...

/-- **Copositivity of G_c** (Theorem LR, α = 1 form). -/
theorem copos (c : ℝ) (hc : 0 ≤ c)
    (hcn : ∀ k l : ℕ, k + l ≤ n → (k : ℝ) * l ≤ c ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1)) :
    ∀ p q : Fin n → ℝ, (∀ a, 0 ≤ p a) → (∀ a, 0 ≤ q a) → 0 ≤ G n c p q := by ...

### LNLowSharp.lean
/-- Σ_j ξ_j η_j = Q(p, q) with p_a = ξ_i - ξ_{i.succAbove a}, q_a = η_i - η_{i.succAbove a}, when Σ ξ = Σ η = 0. -/
theorem sum_mul_eq_Qf (ξ η : Fin (n + 1) → ℝ) (i : Fin (n + 1)) (hξ : ∑ j, ξ j = 0) (hη : ∑ j, η j = 0) :
    ∑ j, ξ j * η j = Qf n (fun a => ξ i - ξ (i.succAbove a)) (fun a => η i - η (i.succAbove a)) := by ...

/-- **Sharp algebraic core.** Σ ξ = Σ η = 0, both maximal at i ⇒ c (Σ ξ² + Σ η²) + 2 Σ ξ η ≥ 0. -/
theorem alg_ineq_c (c : ℝ) (hc : 0 ≤ c)
    (hcn : ∀ k l : ℕ, k + l ≤ n → (k : ℝ) * l ≤ c ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1))
    (ξ η : Fin (n + 1) → ℝ) (i : Fin (n + 1)) (hξ : ∑ j, ξ j = 0) (hη : ∑ j, η j = 0)
    (hξi : ∀ j, ξ j ≤ ξ i) (hηi : ∀ j, η j ≤ η i) :
    0 ≤ c * (∑ j, ξ j ^ 2 + ∑ j, η j ^ 2) + 2 * ∑ j, ξ j * η j := by ...

/-- **Sharp cone inequality.** -/
theorem cone_ineq_c {u : Fin (n + 1) → E n} (hn : 0 < n) (hu : Cone.IsFrame u) (c₀ : E n) (i : Fin (n + 1))
    (x y : E n) (hx : x ∈ Cone.cone u c₀ i) (hy : y ∈ Cone.cone u c₀ i) (c : ℝ) (hc : 0 ≤ c)
    (hcn : ∀ k l : ℕ, k + l ≤ n → (k : ℝ) * l ≤ c ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1)) :
    0 ≤ c * (dist x c₀ ^ 2 + dist y c₀ ^ 2) + 2 * ⟪x - c₀, y - c₀⟫_ℝ := by ...

/-- **Low regime, sharp cone form.** -/
theorem low_regime_c (hn : 0 < n) (c : ℝ) (hc : 0 ≤ c)
    (hcn : ∀ k l : ℕ, k + l ≤ n → (k : ℝ) * l ≤ c ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1)) :
    LowRegime n (1 / (2 * (1 + c))) := by ...

theorem cond5 : ∀ k l : ℕ, k + l ≤ 5 → (k : ℝ) * l ≤ (√2 / 2) ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1) := by ...

theorem cond7 : ∀ k l : ℕ, k + l ≤ 7 → (k : ℝ) * l ≤ (√15 / 5) ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1) := by ...

theorem r5_eq : (2 - √2) / 2 = 1 / (2 * (1 + √2 / 2)) := by ...

theorem r7_eq : (5 - √15) / 4 = 1 / (2 * (1 + √15 / 5)) := by ...

/-- **r₀(5) = (2 - √2)/2 ≈ 0.29289.** -/
theorem low5_sharp : LowRegime 5 ((2 - √2) / 2) := by ...

/-- **r₀(7) = (5 - √15)/4 ≈ 0.28175.** -/
theorem low7_sharp : LowRegime 7 ((5 - √15) / 4) := by ...

theorem quarter5 : (1 : ℝ) / 4 < (2 - √2) / 2 := by ...

theorem quarter7 : (1 : ℝ) / 4 < (5 - √15) / 4 := by ...

/-- **n = 5, sharp low regime + Theorem B.** Borsuk(5) ⟺ rows m = 3, 4, 5 on [(2-√2)/2, (m-1)/(2m)] and m = 6 on
[(2-√2)/2, 5/12). -/
theorem borsuk5_iff_rowsB_sharp : BorsukN 5 ↔
    RowOn 5 3 (Set.Icc ((2 - √2) / 2) (1/3)) ∧ RowOn 5 4 (Set.Icc ((2 - √2) / 2) (3/8)) ∧
    RowOn 5 5 (Set.Icc ((2 - √2) / 2) (2/5)) ∧ RowOn 5 6 (Set.Ico ((2 - √2) / 2) (5/12)) := by ...

/-- **n = 7, sharp low regime + Theorem B.** -/
theorem borsuk7_iff_rowsB_sharp : BorsukN 7 ↔
    RowOn 7 3 (Set.Icc ((5 - √15) / 4) (1/3)) ∧ RowOn 7 4 (Set.Icc ((5 - √15) / 4) (3/8)) ∧
    RowOn 7 5 (Set.Icc ((5 - √15) / 4) (2/5)) ∧ RowOn 7 6 (Set.Icc ((5 - √15) / 4) (5/12)) ∧
    RowOn 7 7 (Set.Icc ((5 - √15) / 4) (3/7)) ∧ RowOn 7 8 (Set.Ico ((5 - √15) / 4) (7/16)) := by ...

## #print axioms
LNLowSharp.log:'Borsuk58.LowOdd.low_regime_c' depends on axioms: [propext, Classical.choice, Quot.sound]
LNLowSharp.log:'Borsuk58.LowOdd.low5_sharp' depends on axioms: [propext, Classical.choice, Quot.sound]
LNLowSharp.log:'Borsuk58.LowOdd.low7_sharp' depends on axioms: [propext, Classical.choice, Quot.sound]
LNLowSharp.log:'Borsuk58.borsuk5_iff_rowsB_sharp' depends on axioms: [propext,
LNLowSharp.log- Classical.choice,
LNLowSharp.log- Quot.sound,
LNLowSharp.log- Borsuk58.ThmA.bb5._native.native_decide.ax_1_1]
LNLowSharp.log:'Borsuk58.borsuk7_iff_rowsB_sharp' depends on axioms: [propext,
LNLowSharp.log- Classical.choice,
LNLowSharp.log- Quot.sound,
LNLowSharp.log- Borsuk58.ThmA.bb7._native.native_decide.ax_1_1]
LNLowSharp.log-resource wrapper: peak [measurement omitted], rc 0, 202 s
LNLowOdd.log:'Borsuk58.LowOdd.copos' depends on axioms: [propext, Classical.choice, Quot.sound]
LNLowOdd.log-resource wrapper: peak [measurement omitted], rc 0, 181 s

