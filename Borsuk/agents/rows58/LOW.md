# LOW — reduction to contact rows and the exact low regime, n = 4..8 (agent a research track)

Labels: **proved** (paper proof below; fresh reviewer 2026-12-04 12:05 UTC: Theorem LR, LOW and all constants correct, three
wording gaps, fixed: review_LOW_1.md; second fresh reviewer 12:40 UTC: one scaling slip in the sharpness example, fixed,
no other gap: review_LOW_2.md), **numerical** (script output). Notation: K ⊂ ℝⁿ compact, diam K = 1, B(o, √r) its
smallest enclosing ball (r = squared circumradius), N = n + 1.

## 1. Reduction (proved; Lean for n = 4 in agents/lean4/Borsuk4Obligations.lean, dimension-free arguments)
- **R1 (scaling, closure).** Borsuk(n) ⟸ every compact K with diam K = 1 splits into N parts of diameter < 1
  (scale; a partition of the closure restricts; `borsuk4_of_norm` is dimension-free).
- **R2 (smallest ball).** It exists and is unique; o ∈ conv(K ∩ S(o, √r)) (first-order condition; `centerInHull`).
- **R3 (contact normal form).** Carathéodory: o = Σ_{i≤m} λ_i p_i with λ_i > 0, Σλ_i = 1, p_i ∈ K ∩ S(o, √r) affinely
  independent, 2 ≤ m ≤ N. Since Σ_i λ_i (p_i − o) = 0, Σ_{i,j} λ_iλ_j |p_i − p_j|² = 2Σλ_i|p_i − o|² = 2r, so
  **2r = Σ_{i≠j} λ_iλ_j |p_i − p_j|² ≤ 1 − Σλ_i² ≤ 1 − 1/m.**
- **R4 (Jung).** m ≤ N gives r ≤ n/(2(n+1)); equality forces m = N, all |p_i − p_j| = 1, λ ≡ 1/N (a unit regular simplex).
- **R5 (rows).** Contact number m(K) := least m in R3. Row m holds the K with m(K) = m; it lives at r ≤ (m−1)/(2m), so
  r > (m−1)/(2m) forces m(K) ≥ m + 1. Row 2 (r ≤ 1/4) lies inside the low regime below for every n (r₀(n) > 1/4).

| m | row top (m−1)/(2m) | n = 5 | n = 6 | n = 7 | n = 8 |
|---|---|---|---|---|---|
| 3 | 1/3 = 0.3333 | row | row | row | row |
| 4 | 3/8 = 0.375 | row | row | row | row |
| 5 | 2/5 = 0.4 | row | row | row | row |
| 6 | 5/12 = 0.4167 | top row (Jung 5/12) | row | row | row |
| 7 | 3/7 = 0.4286 | — | top row (Jung 3/7) | row | row |
| 8 | 7/16 = 0.4375 | — | — | top row (Jung 7/16) | row |
| 9 | 4/9 = 0.4444 | — | — | — | top row (Jung 4/9) |

The portion of row m left after LOW (§3) is the band r₀(n) ≤ r ≤ (m−1)/(2m), restricted to m(K) = m (rows themselves
reach below r₀(n): the acute triangle (±1/2, 0), (0, 3/5) has m = 3 and r = (61/120)²). At the row top the m contacts
form a unit regular (m−1)-simplex with o at its centre (equality in R3).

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

## 5. Numerical falsification (low_angle.py; done before writing §2)
L-BFGS-B over p, p' ∈ [0, 1]ⁿ, 3,000 starts per n (dense, sparse, heavy-tailed): min cos = candidate to 3·10⁻¹⁶ for
n = 4..8; the other local values found are exactly the KKT values −√(kl/((k+1)(l+1))) (e.g. n = 8: −0.7906 = −√(15/24),
−0.7559 = −√(12/21); n = 6: −0.7303 = −√(8/15)). Argmins are balanced complementary 0/1 splits up to independent positive scalings.
Reproduce: `uv run --no-project --with numpy --with scipy python Borsuk/agents/rows58/low_angle.py n 3000 1`.
