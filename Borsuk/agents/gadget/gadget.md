# Gadget Γ₈: an explicit K₉-free colour-forcing gadget in ℝ⁸ (agent gadget, 2026-12-02)

Status: **certified** (exact ℚ(√5) arithmetic + kissat/drat-trim, all checks asserted); human proof below.
Reviewer 1: GAPS (script assertions, rank argument, wording) — fixed; reviewer 2: mathematics
confirmed, only exit-code assertions missing — fixed (kissat 10/20 matched to status, drat-trim exit code 0 asserted).

## Statement
There is a 14-point set Γ₈ = E ∪ C ∪ {w₁, w₂, w₃} ⊂ ℝ⁸ of diameter 1 (Gram rank 8, Gram entries in ℚ(√5)) whose
diameter graph G (71 edges) has clique number 8 (K₉-free), is 9-colourable, and satisfies:
- in every 9-colouring of G, w₁, w₂, w₃ do **not** all get the same colour (DRAT-verified);
- for each pair {w_i, w_j} some 9-colouring gives w_i, w_j the same colour (witnesses checked);
- |w_i w_j|² ≈ 0.551, 0.736, 0.813 (exact values in ℚ(√5) in gadget_K.json), so no pair is adjacent; every non-edge has
  squared length ≤ 873/1000 (checked exactly).
So Γ₈ forces a 3-uniform relation ("{w₁,w₂,w₃} not monochromatic") while every pair {w_i, w_j} admits both equality and
inequality in suitable 9-colourings.

## Construction (exact; gadget_K.py, data gadget_K.json)
- E = {e₀..e₅}: unit regular simplex K₆ in U = ℝ⁵ (centred; ⟨e_i, e_j⟩ = 5/12 or −1/12).
- C = {c₀..c₄}: regular pentagram (c_k ~ c_{k+2}) on a latitude circle of the S² link of E (F = ℝ³ ⟂ U):
  c_k = g + p_k, |g|² = (5 + 6√5)/60, ⟨p_k, p_l⟩ = r² cos(72°(k − l)), r² = (5 − √5)/10 (circle radius r, chord 1 for
  k − l ≡ ±2). Then |e − c| = 1 for all e ∈ E, c ∈ C, so G ⊇ E ∨ C = K₆ ∨ C₅.
- w_i = a_i + μ_i g with a_i ∈ U: w_i is at distance 1 from **all** of C (it lies on the axis sphere Σ_C of C's circle)
  and from the pair E_i = {e_{2i−2}, e_{2i−1}}; E₁ ⊔ E₂ ⊔ E₃ = E. The w_i are made ℚ(√5)-rational by the
  line-through-a-rational-point method: each vertex e_j ∉ E_i satisfies all contact equations of w_i, so a ℚ(√5)-line
  through it meets the quadric N = |w|² in a second ℚ(√5)-point (target: the symmetric family of ansatz.py, μ ≈ −0.22;
  direction rounded with denominator 4).
- Model: a point is (t, μ, P) (t ∈ ℚ(√5)⁶ with Σt = 0, μ ∈ ℚ(√5), P ∈ ℚ(√5)² coefficients of p₀, p₁);
  ⟨x, y⟩ = 2Σ t_x t_y + μ_x μ_y |g|² + Pᵀ_x G_p P_y — an 8-dimensional Euclidean space (positive definite: 2·I on
  {Σt = 0}, |g|² > 0, G_p ≻ 0); over ℝ it is ℝ⁸. The point set has rank 8: E spans the U-part (5 dimensions); C
  spans the F-part (its mean is g, as Σp_k = 0, and p₀, p₁ are independent). Both facts are asserted in gadget_cert.py.
- w₁: t = (−619/3792 + 9√5/1264 [×2], 487/1896 + 9√5/632, 145/1896 − 9√5/632, −1/12, 145/1896 − 9√5/632),
  μ = (75 − 63√5)/316; w₂, w₃ in gadget_K.json.

## Human proof of the forcing
In a 9-colouring: E is a K₆, so it uses 6 colours. Every c ∈ C is adjacent to all of E, so C uses only the other 3
colours, and C is an odd cycle, so it uses all 3 of them. Each w_i is adjacent to all of C, hence c(w_i) ∈ c(E), and to
E_i, hence c(w_i) ∈ c(E ∖ E_i). As E₁ ⊔ E₂ ⊔ E₃ = E, the three lists have empty intersection. ∎
Non-triviality: c(E ∖ E_i) ∩ c(E ∖ E_j) = c(E_k) ≠ ∅, and the SAT witnesses realise each equality.
Clique number: a clique contains ≤ 2 points of C (C₅ is triangle-free) and no two w's; w_i's neighbourhood is
E_i ∪ C; so the maximal cliques are E ∪ (edge of C) (size 8) and w_i ∪ E_i ∪ (edge of C) (size 5); ω = 8.
(The script asserts that the unit pairs are exactly the designed ones and that ω = 8.)

## Certificate (gadget_cert.py; < 3 s, 17 MB)
Independent re-implementation of ℚ(√5) and of the model inner product; recomputes all 91 squared distances, checks
them against the stored values, that all are ≤ 1 and > 0, that the unit pairs are exactly the designed 71, the exact
non-edge bound 873/1000, the rank-8 structure, and (n, |E|, ω) = (14, 71, 8) (Bron–Kerbosch). kissat (exactly-one-colour
encoding; exit codes asserted): 9-colourable (witness checked), each pair-equality SAT (witnesses checked),
triple-equality UNSAT with a fresh DRAT proof cert/triple_equal.drat, **drat-trim: s VERIFIED** (asserted). Reproduce:
  python3 Borsuk/agents/gadget/gadget_K.py -0.22 4 && python3 Borsuk/agents/gadget/gadget_cert.py
(CNF/DRAT files are regenerated, gitignored.)

## Why a triple and not a pair
The natural pair gadget (a virtual edge: two unit spheres covering a colour-complete set) was never short: |w₁w₂| ≥ 1
for the simplex (TSC-Δ, proved) and in all 38 sampled cone patterns (TSC-cone, numerical); in ℝ³ no pair relation of
any kind exists (NVE₃, proved) — tsc.md. Equality gadgets need topologically loose completions (Theorem G, thmG.md).
Pair gadgets in ℝ⁵–ℝ⁸ are not excluded by these results; the triple gadget is the one we could realise.

## The family Γ_d, d = 5, 6, 7, 8 (certified)
gadget_d.py builds the same construction for m = d − 2 (E = unit K_m, same pentagram radius, Σ_C of radius² (5 + √5)/10,
blocks E₁ ⊔ E₂ ⊔ E₃ = E), exact over ℚ(√5); gadget_cert_d.py d (same checks as gadget_cert.py; the displayed upper
bounds on squared non-edge lengths are checked exactly). Reviewer (final): no gap beyond this wording — fixed.
| d | blocks | points | unit pairs | ω | colours | forced: triple not monochromatic | each pair can be equal | non-edges ≤ |
|---|---|---|---|---|---|---|---|---|
| 5 | 1,1,1 | 11 | 41 | 5 | 6 | UNSAT, drat-trim VERIFIED | SAT (witnesses) | 189/250 |
| 6 | 2,1,1 | 12 | 50 | 6 | 7 | UNSAT, VERIFIED | SAT | 3/5 |
| 7 | 2,2,1 | 13 | 60 | 7 | 8 | UNSAT, VERIFIED | SAT | 137/200 |
| 8 | 2,2,2 | 14 | 71 | 8 | 9 | UNSAT, VERIFIED | SAT | 227/250 |
Reproduce: python3 Borsuk/agents/gadget/gadget_d.py 3 1,1,1 1 20 4 (resp. 4 2,1,1 2 20 16; 5 2,2,1 3 20 16; 6 2,2,2 4 20 4;
needs numpy/scipy via uv), then python3 Borsuk/agents/gadget/gadget_cert_d.py d. (gadget_d8.json is a second Γ₈ representative.)

## Generalisation (same proof; realised for k = 3, d = 5..8)
E = unit K_{d−2}, C = regular odd star polygon whose longest chords (its edges) have length 1, on a circle of E's S²
link, and k points on the axis sphere Σ_C adjacent to blocks E₁ ⊔ … ⊔ E_k = E: in every (d+1)-colouring the k points
are not all equal, whenever such points exist within diameter 1. Composition:
compose.md.
