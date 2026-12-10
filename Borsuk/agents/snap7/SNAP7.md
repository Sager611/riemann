# SNAP(7) — degenerations of the contact rows of ℝ⁷ and the margins the chain needs (agent a research track)

Labels: **proved** (paper proof below), **certified** (exact rational data + kissat/DRAT checked by drat-trim, script), **numerical**.
Notation: K ⊂ ℝⁿ compact, diam K = 1, B̄(o, R) its smallest ball, r = R²; contact = point of K ∩ S(o, R); top(m) := (m−1)/(2m).
m(K) := least m such that o lies in the relative interior of the convex hull of m affinely independent contacts (rows58 LOW R3–R5);
row m = {K : m(K) = m}; R3 gives r ≤ top(m) on row m. t(J) := min over closed (n+1)-covers of a compact J of the largest part
diameter (attained by Blaschke selection); J splits iff t(J) < diam J. For a row k and a set I of radii:
𝒯_k(I) := sup{t(J) : J ⊂ ℝⁿ compact, diam J = 1, m(J) = k, r_J ∈ I}.  r₀(7) = (5 − √15)/4 ≈ 0.281754 (rows58 LOW).

## 1. Lemma SNAP(n) (face version) — proved
Let K be as above (any n ≥ 2; r ≤ n/(2(n+1)) < 1/2 by Jung). Let F ⊂ K ∩ S(o, R) be k ≥ 3 affinely independent contacts such that the
orthogonal projection o_F of o onto aff F lies in relint conv F; d := |o − o_F| > 0, R′ := √(r − d²), and assume **R′ > 1/2**. Put
  t := d + √(1 − R′²),  **ε* := (d + R − R′)/(R + t)**.
Then there is a compact J ⊂ ℝⁿ with diam J = 1, **m(J) = k**, **r_J ∈ [r − d², min{top(k), (r − d²)/(1 − ε*)²}]**, and
  **t(K) ≤ t(J)/(1 − ε*).**  In particular t(K) ≤ 𝒯_k(W)/(1 − ε*), W the window above, and K splits if 𝒯_k(W) < 1 − ε*.

*Proof.* (Steps 1–3 are agents/low5/SNAP.md with r ≤ 2/5 replaced by r < 1/2; step 4 is new: the exact row of the image.)
Let e := (o − o_F)/d (unit, ⊥ aff F), z := o − t e, σ(x) := z + (1 − ε*)(x − z), K′ := σ(K) ∪ F.
0. 0 < ε* < 1: the numerator is > 0, and (R + t) − (d + R − R′) = √(1 − R′²) + R′ > 0.
1. *F at distance 1 from z.* For p ∈ F, p − o_F ⊥ e, so |p − o_F|² = |p − o|² − d² = R′² (F ⊂ S(o_F, R′)), and
   z = o_F − √(1 − R′²) e gives |p − z|² = R′² + 1 − R′² = 1.
2. *diam K′ ≤ 1.* x, y ∈ K: |σx − σy| = (1 − ε*)|x − y| < 1. p, p′ ∈ F ⊂ K: |p − p′| ≤ 1. p ∈ F, x ∈ K:
   |p − σx| ≤ |p − σp| + |σp − σx| = ε*|p − z| + (1 − ε*)|p − x| ≤ ε* + (1 − ε*) = 1.
3. *K′ ⊂ B̄(o_F, R′), tangency at one point.* σ(K) ⊂ B̄(σo, (1 − ε*)R) and σo = o − ε* t e, so σo − o_F = (d − ε* t)e. Identity:
   (d − ε* t) + (1 − ε*)R = d + R − ε*(R + t) = R′. Claim d − ε* t > 0, i.e. dR > t(R − R′) = t d²/(R + R′), i.e. t d < R(R + R′):
   t ≤ d + 1 and d² = r − R′² < r − 1/4, so t d ≤ d² + d < (r − 1/4) + √(r − 1/4) ≤ r + R/2 < R(R + R′), where the middle step is
   √(r − 1/4) ≤ 1/2 < 1/4 + R/2 (r < 1/2, R ≥ R′ > 1/2) and the last uses R′ > 1/2. Hence |σx − o_F| ≤ (1 − ε*)R + (d − ε* t) = R′
   for x ∈ K, with equality only if σx − σo = (1 − ε*)R e, i.e. x = o + R e: σ(K) meets S(o_F, R′) in at most one point, σ(o + Re)
   (if o + Re ∈ K). Together with step 1: K′ ⊂ B̄(o_F, R′).
4. *Smallest ball and contact number of K′.* o_F = Σ_{p∈F} μ_p p, μ_p > 0, Σμ_p = 1. For every c: Σ μ_p|p − c|² = R′² + |c − o_F|², so
   every ball containing F with centre c ≠ o_F has radius > R′: B̄(o_F, R′) is the smallest ball of K′. By step 3 its contacts lie in
   F ∪ {q}, q := o_F + R′e (q occurs iff o + Re ∈ K). In any convex representation of o_F by contacts, q has weight 0 (⟨p − o_F, e⟩ = 0
   on F, ⟨q − o_F, e⟩ = R′ > 0); F is affinely independent with o_F ∈ relint conv F, so the representation is unique with support F:
   m(K′) = k.
5. *Rescale.* J := K′/diam K′: diam J = 1, m(J) = k, r_J = R′²/(diam K′)²; 1 − ε* = diam σ(K) ≤ diam K′ ≤ 1 gives the window, and
   r_J ≤ top(k) is R3 for J. A closed (n+1)-cover of J with parts ≤ t(J), scaled by diam K′ ≤ 1, covers K′ ⊇ σ(K); intersect with σ(K)
   and apply σ⁻¹ (distances × 1/(1 − ε*)): a closed cover of K with parts ≤ t(J)/(1 − ε*). ∎

## 2. The contact simplex: nearest facet, weights, non-degeneracy — proved
Let m(K) = m ≥ 3, Δ = conv{p_1..p_m} a minimal contact simplex (o = Σλ_i p_i, λ_i > 0), F_i the facet opposite p_i,
h_i := dist(p_i, aff F_i), **d(Δ) := dist(o, relbd Δ)** (inside aff Δ).
(a) d(Δ) = min_i λ_i h_i, and for a minimising i the foot o_F of o on aff F_i lies in **relint F_i**. [λ_i(y) = λ_i + ⟨y − o, ∇λ_i⟩ with
   |∇λ_i| = 1/h_i on aff Δ, so the ball of radius min λ_i h_i about o in aff Δ lies in Δ and its boundary touches aff F_i at o_F ∈ F_i.
   If o_F ∈ F_j (j ≠ i) then λ_j(o_F) = 0 forces λ_j h_j ≤ d and o − o_F ∥ ∇λ_j positively, i.e. ∇λ_j ∥ ∇λ_i positively; then
   λ_j − cλ_i (c > 0) is constant on aff Δ, but it is 1 at p_j and −c at p_i.]
(b) λ_i h_i ≤ Rλ_i/(1 − λ_i) (h_i ≤ |p_i − o| + dist(o, aff F_i) = R + λ_i h_i). Hence **d(Δ) ≤ Rλ_min/(1 − λ_min) ≤ R/(m − 1)**, with
   equality for the regular simplex; a weight λ_j < w (0 < w < 1) gives d(Δ) < Rw/(1 − w).
(c) **Lemma ND.** For the nearest facet F: r − d(Δ)² = R_F² ≤ top(m − 1) (R3 for F on S(o_F, R_F) with o_F ∈ relint conv F), i.e.
   **d(Δ)² ≥ r − top(m − 1)**. For m = 3: d ≥ √(r − 1/4) ≥ √(r₀(7) − 1/4) > 0.178 — **row 3 has no degenerate part** in the window
   of ℝ⁷; row m has no degenerate part at radii r > top(m − 1) beyond d < √(r − top(m − 1)).

## 3. Theorem SNAP(7) (rows m = 4..8, explicit δ₀) — proved
Put **s₇ := 1.378** and **δ₀(𝒯) := (√(𝒯² + 4s₇(1 − 𝒯)) − 𝒯)/2**, **w₀(𝒯) := δ₀/(0.6615 + δ₀)**.
**Theorem.** Let m ∈ {4,..,8}, 𝒯 ∈ (0, 1), ρ ∈ ℝ, and assume H_{m−1}(ρ, 𝒯): every compact J ⊂ ℝ⁷ with diam J = 1, m(J) = m − 1, r_J > ρ has
t(J) ≤ 𝒯. Let K ⊂ ℝ⁷ be compact, diam K = 1, m(K) = m, r = r_K ≥ r₀(7), with a minimal contact simplex Δ such that
  **d := d(Δ) < δ₀(𝒯) and d² < r − ρ**   (e.g. some weight λ_j < w₀(𝒯) and ρ ≤ r − δ₀(𝒯)²).
Then **t(K) ≤ 𝒯 (s₇ + d)/(s₇ − d²) < 1**: K splits into 8 parts of diameter ≤ 𝒯(s₇ + d)/(s₇ − d²).
*Proof.* Take F = the nearest facet (§2a, k = m − 1, o_F ∈ relint F). r − d² ≥ r(1 − 1/(m−1)²) ≥ 8r₀(7)/9 = 0.25044… > 1/4, so R′ > 1/2
and Lemma SNAP(7) gives t(K) ≤ t(J)/(1 − ε*) with m(J) = m − 1, r_J ≥ r − d² > ρ, so t(J) ≤ 𝒯. Bound on ε*: R − R′ = d²/(R + R′) ≤ d²
(R ≥ √r₀(7) > 0.53, R′ > 1/2), and R + t ≥ R + d + √(1 − r) = s(r) + d with s(r) := √r + √(1 − r) increasing on [0, 1/2], so
s(r) ≥ s(0.2817) ≥ 0.5307 + 0.8475 = 1.3782 > s₇ (0.5307² ≤ 0.2817, 0.8475² ≤ 0.7183; r₀(7) > 0.2817). Hence
ε* ≤ (d + d²)/(s₇ + d) and 1 − ε* ≥ (s₇ − d²)/(s₇ + d). Finally 𝒯(s₇ + d) < s₇ − d² ⟺ d² + 𝒯d − (1 − 𝒯)s₇ < 0 ⟺ d < δ₀(𝒯).
Weight form: λ_j < w₀ gives d < Rw₀/(1 − w₀) = Rδ₀/0.6615 ≤ δ₀ (R ≤ √(7/16) < 0.6615). ∎
- No finite-set step: SNAP acts on every compact K, so **no compact bridge is needed** (closed). If H_{m−1} is proved for finite sets
  only, it transfers (**Lemma FB**, proved): for compact J in row k take finite J_N ⊂ J containing a minimal contact simplex and a
  diametral pair, J_N → J (Hausdorff). Then diam J_N = 1, J_N has the same smallest ball (§1 step 4 argument), m(J_N) = k (contacts of
  J_N are contacts of J), and t(J) ≤ t(J_N) + 2 d_H(J_N, J) (thicken the parts). Theorem SR is not needed for SNAP; it is the bridge
  only for statements proved on singular sets of constant-width completions.
- Values (numerical, rounded): closed form δ₀(𝒯) | exact root of ε*(r, d) = 1 − 𝒯 at r = r₀(7) (smallest over the scanned radii
  r₀, 1/3, 3/8, 7/16; ε* decreases in r on the scans, snap7num.py):
  𝒯 = 0.85: 0.1974 | no crossing for d ≤ R/3 = 0.1769;  0.88: 0.1591 | 0.1614;  0.90: 0.1334 | 0.1350;  0.92: 0.1073 | 0.1083;  0.95: 0.0677 | 0.0681;
  0.97: 0.0409 | 0.0410;  0.99: 0.0137 | 0.0137. The root does not depend on m; since d ≤ R/(m − 1) (§2b), the theorem covers all of
  row m at radius r when **δ₀(𝒯) > R/(m − 1)** and **ρ < r − R²/(m − 1)²** (both strict), e.g. 𝒯 ≤ 0.85 for m = 4 at
  r < 9δ₀(0.85)² = 0.35053….

## 4. Replacing a chain of steps by one step — proved
Let K → J use the nearest facet F (o_F ∈ relint F) and J → J′ the facet G ⊂ F nearest to o_F (o_G := projection of o_F onto aff G,
o_G ∈ relint G). Since aff G ⊂ aff F and o − o_F ⊥ aff F, o_G is also the projection of o onto aff G and d_G² = d_F² + |o_F − o_G|².
So G satisfies the hypotheses of Lemma SNAP for K itself whenever r − d_G² > 1/4, and the chain may be **replaced** by one step with
retained scale 1 − ε*(r, d_G) (the one-step homothety need not equal the composite of the two). At the row tops
the single step retains more: row 8 → row 3 directly retains 0.7741, the product of the five facet steps retains 0.5921 (§5).

## 5. Complete reduction thresholds — proved (closed forms), numerical (r-scans)
*Complete reduction of row m*: every K in row m is covered by Lemma SNAP with some face G (|G| = k ∈ {3..m−1}); it needs
𝒯_k(W(r, d_G)) < X := 1 − ε*(r, d_G). At **r = top(m)** every row-m set has a unit regular contact simplex (R4/R3 equality), every
k-face G has o_G = its centroid ∈ relint G, r − d_G² = top(k), and the window is {top(k)}. With c := (2mk)^{−1/2}:
R = √(k(m−1))c, R′ = √(m(k−1))c, d_G = √(m−k)c, √(1 − R′²) = √(m(k+1))c, so
  **X_{m→k} = 1 − (√(m−k) + √(k(m−1)) − √(m(k−1))) / (√(k(m−1)) + √(m−k) + √(m(k+1)))**,  X_{m→m−1} = (1 + √(1 − 2/m))/2.

| m \ k | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| 4 | 0.853553 | | | | |
| 5 | 0.816475 | 0.887298 | | | |
| 6 | 0.796180 | 0.855353 | 0.908248 | | |
| 7 | 0.783167 | 0.836739 | 0.880353 | 0.922577 | |
| 8 | 0.774066 | 0.824287 | 0.863390 | 0.897882 | 0.933013 |

**Barrier to the uniform test (what is barred).** Let T*(k, ρ) denote a certified lower bound for 𝒯_k({ρ}) (an exact finite J in row
k with r_J = ρ and t(J) ≥ T*). If **T*(k, top(k)) ≥ X_{m→k} for every k ∈ {3..m−1}**, then no hypothesis "𝒯_k({top(k)}) < X_{m→k}" can
hold, so the uniform SNAP test (Lemma SNAP with the sup over all row-k sets in the window, any face) cannot cover a single set at the top
of row m, and the complete reduction of row m by this test is impossible. Not barred: estimates using only the actual output J_G of a
given K, other partitions of K, and the splitting of K itself (a lower-bound witness need not be an output of SNAP). This is the type of
the ℝ⁴ degeneration test (agents/low5/SNAP.md).
Facet steps over the whole row (numerical scan at the regular simplex d = R/(m−1), rounded; decreasing in r):
X_m(r) = 1 − ε*(r, R/(m−1)): X₄ ∈ [0.85355, 0.86826], X₅ ∈ [0.88730, 0.90169], X₆ ∈ [0.90825, 0.92161], X₇ ∈ [0.92258, 0.93483],
X₈ ∈ [0.93301, 0.94424] for r ∈ [r₀(7), top(m)] (right end at r₀).
**Limitation at r₀ (not a barrier).** With H_{m−1}(ρ, 𝒯) available only for ρ ≥ r₀(7), Theorem SNAP(7) covers d² < r − r₀(7), which
→ 0 as r ↓ r₀(7); the wedge {r − r₀(7) ≤ d² < δ₀²} near r₀ stays in the obligation list unless margins *below* r₀(7) are proved for
the lower rows (LOW's margin √(r/r₀) → 1 there; in ℝ⁴ that role is played by UB's E₁ < 1 on r ≤ 0.301).

## 6. SNAP⁺: the best homothety — lemma proved; tops certified; landscape numerical
**Lemma SNAP⁺ (proved, any n).** Let K, F, o_F, R′ := √(r − d²) be as in Lemma SNAP(n) (k = |F| ≥ 3, o_F ∈ relint conv F, R′ > 1/2), C ⊇ F
a set of contacts of K, and Ω := B̄(o, R) ∩ ⋂_{q∈C} B̄(q, 1) (so K ⊂ Ω: q ∈ K and diam K = 1). If a homothety σ(x) = c + λ(x − o),
0 < λ ≤ 1, satisfies (i) σ(Ω) ⊂ B̄(o_F, R′) and (ii) |p − σ(x)| ≤ 1 for all p ∈ F, x ∈ Ω, then J := σ(K) ∪ F rescaled to diameter 1 has
3 ≤ m(J) ≤ k, r_J ∈ [R′², R′²/λ²], and t(K) ≤ t(J)/λ. [diam: σ-pairs ≤ λ, F-pairs ≤ 1, mixed by (ii); smallest ball B̄(o_F, R′) by (i) and
§1 step 4; m(J) ≤ k via F, ≥ 3 as R′ > 1/2; pull back the cover by σ⁻¹.] Lemma SNAP(n) is the special case c = σ(o) with centre at
distance 1 from F, which proves (ii) for all x ∈ B̄(p, 1) and ignores the other balls of Ω. Define **λ⁺** := sup of such λ.
- *Reduction to a concave programme (proved).* Each of (i), (ii) says Ω ⊂ B̄(q, ρ). Let V := o + span(C − o) (contains o, the ball
  centres and, when c ∈ V, every q). WLOG c ∈ V: Ω is symmetric under the reflection across V, the admissible c (fixed λ) form a convex
  set, so c may be averaged with its mirror image. Writing x = y + w (y ∈ V, w ⊥ V): |x − q|² = |y − q|² + |w|² ≤ |y − q|² + W(y),
  W(y) := min(R² − |y − o|², 1 − |y − q_i|²) ≥ 0, so max_Ω |x − q|² ≤ max_{y∈proj Ω} min_j L_j(y) with affine L_j (equality when
  dim V < n, by filling the perpendicular radius; only the upper bound is used for certificates). Weak duality gives the explicit bound max_y[Σμ_j L_j(y) − Σν_i g_i(y)] (μ in the simplex, ν ≥ 0,
  g_i the ball constraints) — a rational number when all data are rational in the contact Gram basis.
- *Monotone and symmetric (proved).* If (λ, c) works then (μλ, o_F + μ(c − o_F)) works for μ ∈ (0, 1] (compose with the homothety about
  o_F of ratio μ: the ball shrinks, and |p − o_F − μ(y − o_F)| ≤ (1 − μ)R′ + μ ≤ 1). For fixed λ the admissible c form a convex set,
  invariant under the symmetries of (Ω, F); at a regular top (C = the m contacts) a nonempty such set contains a point of the line
  o_F + ℝ(o − o_F). (The certificates below need no symmetry: each checks one explicit homothety.)
- **Certified at the row tops (rig_top.py, exact rational dual certificates; regular unit contact simplex, r = top(m), n ≥ m − 1):**
  every compact K at the top of row m satisfies **t(K) ≤ 𝒯_{m−1}({top(m−1)})/λ** with λ = **0.925** (m = 4), **0.935** (m = 5), **0.944**
  (m = 6), **0.951** (m = 7) [c = (1 − g)o_F, g = 0.0513, 0.1252, 0.1706, 0.2015; (i) checked exactly; (ii) exact rational dual bounds
  λ²·B < 0.999348, 0.998291, 0.998604, 0.998849 (outward-rounded; independent two-ball witnesses of the reviewer give the same values)].
  At a top, G has a unit edge, so J = K′ is not rescaled, r_J = top(m − 1) and R3 forces m(J) = m − 1. SNAP gives 0.8536, 0.8873, 0.9082,
  0.9226 there. No certificate for m = 8 (its top is Jung: Theorem B).
- *Numerical optimum λ⁺ at the regular configurations (snapplus3.py, concave programmes; centre on the symmetry line):*

| m → k | 4→3 | 5→4 | 6→5 | 7→6 | 5→3 | 6→4 | 6→3 | 7→5 | 7→4 | 7→3 |
|---|---|---|---|---|---|---|---|---|---|---|
| SNAP X_{m→k} (top) | 0.8536 | 0.8873 | 0.9082 | 0.9226 | 0.8165 | 0.8554 | 0.7962 | 0.8804 | 0.8367 | 0.7832 |
| SNAP⁺ λ⁺ (top) | 0.9257 | 0.9369 | 0.9457 | 0.9524 | 0.8942 | 0.9119 | 0.8766 | 0.9247 | 0.8983 | 0.8653 |
| necessary for top→row-k co-Lipschitz maps: √(top(k)/top(m)) | 0.9428 | 0.9682 | 0.9798 | 0.9860 | 0.9129 | 0.9487 | 0.8944 | 0.9661 | 0.9354 | 0.8819 |

  The last row is necessary for every reduction whose map is λ-co-Lipschitz (the m contacts must fit, pairwise ≥ λ apart, into a
  row-k ball of radius² ≤ top(k)). Regular row-4 configurations below the top: λ⁺ = 0.9428 (r = 0.29), 0.9260 (0.32), 0.9256 (0.35);
  row 5: 0.9381 (r = 0.34), 0.9369 (0.40).
- *Screening of irregular fat configurations (plus_rand.py: upper bounds λ_ub ≥ λ⁺ from finite samples of Ω, best facet; 40 random
  configurations per radius):* min λ_ub = 0.9489 (row 4, r = 0.29), 0.9360 (0.31), 0.9300 (0.33), 0.9297 (0.35), 0.9273 (0.36); row 5 at
  r = 0.38: 0.9444. These are upper bounds only (no feasible factor is shown, and they do not prove that regular configurations are the
  worst); calibration: λ_ub exceeds the true λ⁺ by 0.002–0.004 at the top.

## 7. Certified margin floors T*(k, top(k)) in ℝ⁷ (8 colours) — certified
Exact finite J at the top of row k (unit regular contact simplex centred at 0, all other points strictly inside the ball, diam 1 exactly;
rational coordinates in the contact Gram basis); far graph {|x − y|² ≥ T²} not 8-colourable: kissat DRAT proof checked by drat-trim on a
vertex core (8-core peeling, contacts fixed to colours 1..k, value precedence on the other colours — both sound, cert8.py docstring).
Found by CEGAR-t (cegar8.py: grow J by points that break the current 8-colouring); "cert8.py check" recomputes everything from the
stored exact data (full J, schema, contact simplex, CNF hash) and re-runs kissat + drat-trim.

| row k | r = top(k) | certified T* | core / N | file | best numerical (CEGAR) |
|---|---|---|---|---|---|
| 3 | 1/3 | **0.870001** (also 0.855016; √(2/3) by K₉) | 362 / 363 | certs/row3top_08700.json, row3top_08550.json, k9.py | 0.8725 |
| 4 | 3/8 | **0.887512** | 156 / 268 | certs/row4top_08875.json | 0.8975 |
| 5 | 2/5 | **0.897502** (also 0.882536) | 120 / 333 | certs/row5top_08975.json, row5top_08825.json | 0.9080 |
| 6 | 5/12 | **0.877500** | 364 / 364 | certs/row6top_08775.json | 0.8925 |
| 7 | 3/7 | **0.875000** | 546 / 546 | certs/row7top_08750.json | 0.8825 |

Meaning: every closed 8-cover of these sets has a part of diameter ≥ T* (a lower bound for the uniform diameter cap 𝒯_k({top(k)}), not
its value); a uniform margin proof for the row at that radius must allow parts of diameter ≥ T*.
(Analogue in ℝ⁴: T* ≥ 0.902793 at row 3, r = 1/3.) The 0.870001 certificate took kissat 1712 s + drat-trim 2258 s (remote).

## 8. Decision (brief: chain reducible with achievable margins, or barred)
1. **Degenerate parts reduce (proved).** Theorem SNAP(7): a row-m set with d(Δ) < δ₀(𝒯) and d² < r − ρ splits with margin
   𝒯(s₇ + d)/(s₇ − d²) whenever row m − 1 has margin 𝒯 above ρ; δ₀(𝒯) = (√(𝒯² + 5.512(1 − 𝒯)) − 𝒯)/2. Row 3 has no degenerate part.
   Limitation at r₀(7): margins of row m − 1 below r₀ are needed to cover the wedge r − r₀ ≤ d² < δ₀².
2. **SNAP's own complete reduction is barred (exact barrier, certified; scope: the uniform window test with the low5 homothety).** Row 4,
   regular configuration, every r ∈ [0.282609, 3/8]: X₄(r) = (u + 2√2/3)/(u + 4/3), u = √(1/r − 8/9), decreases in r (proved), so
   X₄(r) < 0.868115 < T*(3, 1/3) = 0.870001, and the window [8r/9, 8r/(9X₄²)] contains 1/3 (8r/9 ≤ 1/3, 0.868115² < 8·0.282609/3).
   Row 5 at its top: k = 4: X_{5→4} < 0.887299 < 0.887512 ≤ T*(4, 3/8); k = 3: X_{5→3} < 0.816476 < √(2/3). Neither splitting nor the actual SNAP
   image of a given K is ruled out. Rows 6–8: not barred for SNAP by certified sets (T*(5) = 0.897502 < X_{6→5} = 0.908248; numerical 0.9080).
3. **The barrier is an artefact of SNAP's centre (main new fact).** At the four adjacent tops a homothety retaining **0.925 / 0.935 /
   0.944 / 0.951** (rows 4 / 5 / 6 / 7 onto the next row) is certified (§6), strictly above the certified floors there (0.870001, 0.887512,
   0.897502, 0.877500) and above every numerical floor (≤ 0.908). Numerically the best homothety retains ≈ 0.926–0.95 at regular
   configurations below the tops, and random fat configurations show no smaller upper bound than 0.927 (row 4). **So no certified set
   bars the chain**: sufficient conditions at the tops are 𝒯₃({1/3}) < 0.925, 𝒯₄({3/8}) < 0.935, 𝒯₅({2/5}) < 0.944, 𝒯₆({5/12}) < 0.951
   (each a margin of the next lower row only).
4. **Numerically predicted obstructions for homotheties (not certified):** the direct reduction of the top of row 7 to row 3 (λ⁺(7→3) ≈
   0.8653 < 0.870001) and the two-step 5 → 4 → 3 at the tops (≈ 0.9369 · 0.9257 = 0.8673); certification needs rigorous upper bounds on
   these optima, and would bar only those uniform tests. Direct 5 → 3 (≈ 0.8942) and 6 → 3 (≈ 0.8766): no demonstrated obstruction.
   Every normalized top-to-row-k co-Lipschitz reduction obeys λ ≤ √(top(k)/top(m)) (§6 table).
5. **Open part of ℝ⁷ after this node:** row 3 (all of it; certified floor 0.870001 at r = 1/3); for m = 4..8 the fat interior
   {d ≥ δ₀(𝒯_{m−1})} of row m and the wedge {r − ρ ≤ d² < δ₀²} near the lower end ρ of the proved margins. The fat interiors are removable
   by SNAP⁺ once (a) the rows reachable by the image (3 ≤ m(J) ≤ m − 1; exactly m − 1 at the tops) have proved margins below the retained
   factor on the windows, and (b) a uniform lower bound for the best factor over all row-m configurations is proved (only the four
   adjacent tops are proved).

## 9. Transfer (numerical unless stated)
- Lemma SNAP(n), SNAP⁺, the X tables and the rig_top certificates are dimension-free (the projection bound holds in every ℝⁿ), so they
  hold in ℝ⁴, ℝ⁵, ℝ⁶, ℝ⁸ verbatim; the numerical λ⁺ are exact for n ≥ m and lower bounds otherwise; only the T* floors depend on n.
- **ℝ⁴ (reopen trigger for low5's 'complete reduction UNREACHABLE').** low5's barrier (needs 𝒯 ≤ 0.854–0.887 vs T* ≥ 0.902793) is the
  SNAP-centre artefact of item 3: the best homothety at regular row-4 configurations retains 0.9260 (r = 0.32), 0.9256 (0.35), 0.925
  (r = 3/8, certified), and ≥ 0.9246 on 5,228 random configurations + descent (§12), all above 0.902793. So Open4 → Open3 with an
  Open3 margin < 0.92 is not barred; it needs (A) of §12 on Open4 ∩ [0.3375, 0.365) — not funded now (§12.4, reopen trigger there).
- ℝ⁵ (6 colours), CEGAR: T*₅(3, 1/3) ≈ 0.890, T*₅(4, 3/8) ≈ 0.9007 (numerical), below λ⁺(4→3) = 0.9257 and λ⁺(5→4) = 0.9369.
- ℝ⁸ (9 colours), CEGAR: T*₈(7, 3/7) ≈ 0.8975, T*₈(8, 7/16) ≈ 0.8845 (numerical).

## 10. Suggested TREE / NOGO / LEDGER lines (for the review)
- TREE n = 7, proof: "SNAP(7) (proved, agents/snap7/SNAP7.md §1–§3): degenerate parts of rows 4–8 reduce to row m − 1; δ₀(𝒯) explicit;
  row 3 has none. SNAP⁺ top lemma (certified): tops of rows 4–7 reduce to the next row with λ = 0.925/0.935/0.944/0.951."
- NOGO (scope: the low5 homothety only): "SNAP complete reduction in ℝ⁷: dead for row 4 on r ∈ [0.2826, 3/8] and at the top of row 5
  (certified T*(3,1/3) ≥ 0.870001, T*(4,3/8) ≥ 0.887512 vs 0.868114, 0.887298). Not a barrier for other homotheties (SNAP⁺ ≥ 0.925)."
- LEDGER § n = 4: amend the SNAP row: "complete reduction dead" → "dead for SNAP's centre; best homothety 0.925 > T* 0.9028 (reopened,
  needs uniform SNAP⁺ on Open4's range)".
- RECORDS (margin floors, ℝ⁷, 8 colours, certified): rows 3–7 at their tops: 0.870001, 0.887512, 0.897502, 0.877500, 0.875000.
- Parked node (reopen trigger §12.4): uniform SNAP⁺ (A): nearest facet gives λ ≥ 0.92 on all row-4 sets of the band (numerical min 0.9246);
  with (C) Open3 margin < 0.92 it yields Open4 ∩ [0.3375, 0.365) (ℝ⁴) and row 4 ∩ [0.3170, 3/8] (ℝ⁷).

## 11. Files (agents/snap7/)
SNAP7.md (this); snap7num.py, xtop.py (thresholds), snap7cert.py (interval checks), k9.py (K₉ floor); cegar8.py (CEGAR-t, ℝ^D, K colours);
plus_socp.py (exact convex form of λ⁺), plus_adv.py (descent), p4/ (P4 runs), p4_drv.sh;
cert8.py (exact certificates: build / check); certs/*.json (+ .cnf; DRAT regenerated by check); snapplus3.py (λ⁺ numerics),
rig_top.py (rigorous SNAP⁺ at the tops), plus_rand.py (screening), affsnap.py, snapplus.py, snapplus2.py (superseded probes);
jobs_*.sh (remote batches), aws/ (logs and runs; *.npy ignored).

## 12. P4 — is a uniform SNAP⁺ theorem worth funding? (numerical unless stated; review 2026-12-04_1613)
**Exact convex form of λ⁺ (proved; plus_socp.py).** Fix the m supporting contacts p_1..p_m of the chosen representation, V their span,
and assume a free direction (dim V < n). For q ∈ V, U(q) := max_{x∈Ω}|x − q|² (Ω = B̄(0, R) ∩ ⋂_i B̄(p_i, 1)) equals the minimum over
μ ∈ Δ_{m+1}, ν ≥ 0 of
  B(q; μ, ν) = |q|² + μ₀R² + (1 − μ₀)(1 − R²) + ν₀R² + (Σ_i ν_i)(1 − R²) + |w − q|²/N,  w := Σ_i(μ_i + ν_i)p_i, N := Σ_{j=0}^m ν_j,
with the closed perspective at N = 0 (value 0 if w = q, +∞ otherwise): the Lagrangian dual of max_y min_j L_j(y) over the balls
(weak duality always; equality by Slater at y = 0). For fixed λ, SNAP⁺'s (i)/(ii) — B(q₀) ≤ R_F²/λ², q₀ = (o_F − c)/λ, and B(q_p) ≤ 1/λ²,
q_p = (p − c)/λ — are jointly convex (second-order cone) in (c, μʲ, νʲ); feasibility is monotone in λ, so λ⁺ is found by bisection.
The reported values are numerical (solver tolerance; every run started from a feasible SNAP point); single cases are made exact as in
rig_top.py. Check: regular top of row 4 gives 0.92569 (= snapplus3 0.925685; certified 0.925).
**Row 4 (images in row 3), random configurations** (p4/L_4_*.jsonl; 13 runs × 400 + 28 = 5,228 configurations; noise 0.15 and 0.35 around a
random regular tetrahedron; minimum of λ⁺ for the **nearest** facet, which was also the best facet in 5,151 of 5,228 cases):

| r | 0.29 | 0.30 | 0.31 | 0.32 | 0.33 | 0.34 | 0.35 | 0.36 | 0.365 | 0.37 (28) |
|---|---|---|---|---|---|---|---|---|---|---|
| min λ⁺ (nearest facet) | 0.9495 | 0.9422 | 0.9332 | 0.9285 | 0.9263 | 0.9253 | 0.9258 | 0.9255 | 0.9259 | 0.9258 |

Worst samples are near-regular (min weight ≈ 0.25). **Adversarial descent** (plus_adv.py, Nelder–Mead over configurations, r = 0.34, best
facet): **0.9246, 0.9253, 0.9247** from three starts, each at a disphenoid with equal weights (e.g. edges 0.901, 0.901, 0.953, 0.953, 1, 1).
**Row 5 (images in rows 3–4: Lemma SNAP⁺ gives 3 ≤ m(J) ≤ 4):** sampled minima 0.9434 (r = 0.32), 0.9395 (0.36), 0.9381 (0.38); at the
regular top λ⁺ ≈ 0.9369 (snapplus3, numerical) and the reviewer's explicit witness shows λ = 0.937 fails there (proved), so the row-5
infimum is < 0.937.
**Decision.**
1. *Target (fixed in advance): λ₄ = 0.92.* Missing theorem (A): "for every row-4 set at r in the band, the **nearest** facet admits a SNAP⁺
   homothety with λ ≥ 0.92". Numerically it holds with room (min 0.9246 over samples and descent; the infimum is ≈ 0.924, not certified).
   For row 5 the corresponding target would be ≈ 0.93 (≤ 0.9369 at the top).
2. *Applicable reduction (conditional; proved given (A) and (C)):* if (A) holds on a band I of radii and (C) every row-3 set J with
   r_J ∈ [ρ, 1/3] has t(J) ≤ 𝒯 < 0.92, then every row-4 set with r ∈ I and r ≥ 9ρ/8 splits with part diameters ≤ 𝒯/0.92 [nearest facet: d_F ≤ R/3 gives
   r_J ≥ R_F² = r − d_F² ≥ 8r/9 ≥ ρ, and R_F² > 1/4 as Lemma SNAP⁺ requires]. Bands: **ℝ⁴, ρ = 0.3: Open4 ∩ [0.3375, 0.365)**;
   **ℝ⁷, ρ = r₀(7): row 4 ∩ [0.3170, 3/8]**. (If (A) is proved only for *some* facet, use R_F ≥ λR, i.e. r ≥ ρ/λ² with λ = 0.92: ℝ⁴ [0.3545, 0.365),
   ℝ⁷ [0.3329, 3/8].)
3. *First unproved link: (A)* — proved only at the regular top (λ = 0.925, rig_top.py); a proof needs a covering of the 5-parameter shape
   space (× r) by SOCP certificates with a Lipschitz bound, or an analytic two-ball argument. *Practical bottleneck: (C)* — Open3 with an
   explicit margin < 0.92 on [ρ, 1/3]; not refuted (certified floors 0.902793 in ℝ⁴, 0.870001 in ℝ⁷), but no Open3 rule in either
   dimension has a proved or numerical margin near 0.92 (current routes: CF 0.95, PLE 0.999, UB √0.999). *Bottom band:* for r < 9ρ/8 the
   image may fall below ρ, where only LOW is proved (margin √(r/r₀) → 1); row-3 margins < 0.92 on [8r/9, ρ) would be a third input
   (in ℝ⁴ Theorem L covers K with r ≤ 0.3042 directly).
4. **Not worth funding now.** (A) would only convert Open4 (or row 4 of ℝ⁷) into "Open3 with margin < 0.92", which is harder than Open3 as
   currently attacked and, in ℝ⁴, lies in a 2 % window above the certified floor. **Reopen trigger (per dimension):** an Open3 rule in ℝⁿ
   (five parts in ℝ⁴, eight in ℝ⁷) whose numerical diameter bound on that dimension's certified adversaries (cex4's 46-point set;
   certs/row3top_*.json) is ≤ 0.92 — then fund (A) on that dimension's band (ℝ⁴: [0.3375, 0.365); ℝ⁷: [0.3170, 3/8]).
5. *A failed rule is not a failed row:* nothing here bars Open4 or row 4 of ℝ⁷. The certified barriers of §8.2 bar only the uniform test
   with SNAP's fixed centre; on the certified (top) configurations SNAP⁺ beats that obstruction.

