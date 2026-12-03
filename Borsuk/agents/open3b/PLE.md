# PLE — patch list extension at the type-3 crux (open3b, 2026-12-03 12:34 UTC)

Review 2026-12-03_1113 START 1.  Details, runs and history: PATCH.md §8–§10b.  Labels: PROVED (argument), CERTIFIED (outward interval
branch and bound), EXACT (exact arithmetic in Q(√3)), NUMERICAL (float sets / searches; a stalled search excludes nothing).

## Statement
Admissible X: finite, diameter <= 1, inside Ω₃(r) = B(0, √r) ∩ ⋂ B(p_k, 1), containing the three contacts p_0, p_1, p_2 (a triangle with
sides <= 1 inscribed in the circle of radius √r in the plane W, centre inside); row r ∈ [0.301, 1/3].  x = (u, b), u ∈ W, b ∈ Π = W⊥.
T = 0.999, β = 1/4.
- Exterior E = contacts ∪ {non-contacts with |b| <= 1/4}, FROZEN with the W-Voronoi colouring c(z) ∈ {0, 1, 2} (closed cells; any tie rule).
- Patch P = {non-contacts with |b| > 1/4}.  List L(x) = {0, …, 4} minus {c(z) : z ∈ E, |x − z| >= T} (also covers "> T").
- **PLE(1/4, 0.999): G_T[P] has a proper L-colouring.**  PLE + C1 give a proper 5-colouring of G_T(X) for every finite admissible X
  at the same T.  For a compact admissible set on the row, adjoin the contacts to each finite subset and apply graph-colouring
  compactness; each class then has diameter <= T < 1 (compact Open3 with uniform margin).

## Certified / proved
| | statement | status |
|---|---|---|
| C1 | the frozen exterior colouring is proper in G_0.999 | CERTIFIED on the whole row (U1P(0.25), cert_u1p_row.py, directed endpoints, reviewer SOUND) |
| L1 | 3, 4 ∈ L(x) | PROVED (E uses colours 0–2 only) |
| L2′ | c ∈ L(x) for every cell c whose 1/20-thickening contains x (in particular x's own cell) | CERTIFIED on the whole row (THICK = 1/20, reviewer SOUND) |
| L3 | patch edges join b-angles > 90° apart; every patch neighbourhood is bipartite | CERTIFIED at r = 1/3 only (U2(0.25)) |
| K4 | G_0.999 is K4-free in Ω₃ (radius bound s√(3/8) > R); K4-free graphs on <= 5 vertices are 3-choosable (peel degree <= 2; the only core is K1 + C4: colour the hub, the even rim is 2-choosable); with L1 + L2′ (|L| >= 3) an obstruction has >= 6 patch points | PROVED |
| OB | PLE(β, 0.999) fails for β ∈ [1/√12, R) on C15*, and for β = 0.2875, 0.288 on C15*(T) with rational crowns | EXACT (ple_exact.py) |
| OB′ | PLE(β, 0.999) fails for every β ∈ (t*, R), t* = (√3/2)(T² − 2/3) ≈ 0.28694: crowns (ℓ p̂_k, −t e_i) with t = min(β, R/2), ℓ² = R² − t²; crown–crown <= 3R² = 1, crown–contact <= 2R² + ℓR <= 1, crown–own pole 2R² + 2Rt ∈ (T², 1]; the crowns are frozen, so the three mutually adjacent poles keep only {3, 4} | PROVED (for β >= R the patch is empty and PLE holds trivially) |

## Tests (C15* and the 435-point set first)
C15* (EXACT): extends at β = 1/4 (12 patch points, full lists).  435-point Lemma X set (EXACT): max |b| ≈ 0.0627, patch empty, exterior
colouring proper — extends; with patch = all 432 non-contacts it is still list-colourable.  NUMERICAL: no obstruction observed on ≈ 50
sampled float sets (cex4 T* sets, dense stars <= 8,003 points, X96′, adversary outputs, row sets r 0.31–0.33, and r = 0.30 sets
below the row floor).

## Falsification
NUMERICAL: all six deduplicated pool-CEGAR searches (ple_dcegar.py) stalled at SAT instances; this excludes nothing.  No Kempe-greedy
failure observed (decreasing |b|, preference own cell > 3 > 4, one Kempe swap per stuck point; ≈ 45 sets, 80 witness sets, 8 adversary
runs; <= 6 swaps on 5,000-point dense stars).  Margins on the hardest sets ≈ 0.90 (V2 margin = free margin on tstar_r333 0.90279,
cb_r333_f 0.90357).

## What fails (labels)
- RULES: G (one-pass greedy, own > 3 > 4) refuted (float; realisable 10-point witness, stuck on 48 of 80 witness sets); G′ (3 > own > 4)
  refuted (float; stuck on 5 of its 9 witness sets) — every one-pass greedy tried has a realisable bounded failure witness; W (semicircle) down to
  9 % valid rotations on one adversary instance (1° grid); S3, U″, Kempe-greedy: no failure observed.
- CANDIDATES: V2 (lists {own, 3, 4}) refuted (float) at T = 0.91 (points 1e-6 inside the wrong cell; thickening repairs these
  witnesses); no failure observed at 0.95–0.999.  Admissibility lemmas R3, R4 refuted (float).  Claim H: doubtful, open.
- FAMILIES: PLE(β), t* < β < R — refuted (OB, OB′).  Quarter / Theorem-R rules with margin — refuted EXACTLY (X96′, PATCH.md §6).
  NC(β) — refuted for every β (CAP60 PROVED, c15_arcs.py CERTIFIED; NC_BARRIER.md).
- RELAXATION: the angle-only abstraction of (L1)–(L3) is NOT sufficient — it has a 15-point non-colourable instance; NUMERICAL: no
  admissible realisation of it was found (best observed slack −0.072 — not an infeasibility bound).

## Geometric reason found so far (review 1613; PATCH.md §11)
- Exact lists: C15* at β = 1/4 has no forbidden colour; the 435 blocker has an empty patch (max |b| ≈ 0.0627) — EXACT.
- Spectral packing (PROVED, dimension-free): Σ w_e|x_i − x_j|² <= λ_max(L_w)·n·R² in B(0, R); an edge set with
  T² Σ w_e > λ_max(L_w) n/3 (+ diameter terms) cannot be 0.999-far.  CERTIFIED (exact rational SDP duals) for 703 residual
  configurations incl. Π7 (7-antihole, cells 2,2,1,2,2,1,1): all 610/777 (78.5 %) edge-critical uncolourable outer-body configurations
  that the metric SDP excludes, plus 21 earlier ones and 72 from a generator with G1 imposed.  The certificates use only
  the ball, edge and diameter constraints.  The other 167 are solver-reported feasible in the rank-relaxed SDP (OUTER-BODY
  RELAXATION); rank-(2,2) realisability unknown — no realisation found.  No admissible counterexample found.

- Lemma VC (PROVED, reviewed): G_T(X) for X ⊂ B(0, √r) has vector chromatic number χ_v <= 1 + 2r/(T² − 2r) (<= 3.0121 at the
  crux, <= 2.5202 at r = 0.301); ball-and-edge SDP infeasibility is equivalent to exceeding it.  The certificates above use the ball and
  edge constraints plus a few diameter terms.

## Missing lemma
No proof of PLE(1/4).  What is missing is a ROUNDING statement: residual list configurations with χ_v <= 3.0121 and a
2 + 2-dimensional realisation are list-colourable (general rounding fails, e.g. KG(3k, k): χ_v <= 3, χ = k + 2).  Admissibility must enter beyond (L1)–(L3) and Lemma VC.  Tried and useless as convex cuts: U2 on edges, planar W-diameters, a
linearised G1 (same-cell b-angle >= 119.5°) — the relaxation-feasible candidates survive all three; what they violate is presumably
the planarity of Π (a circular order of the b's), which no linear cut on the Gram captures.  Two candidate routes, both open: (a) a separating Kempe pair for
every stuck point of Kempe-greedy (candidate KS: one of (own, 3), (own, 4), (3, 4) always works — observed stuck points have
1–18 working swaps; the adversary reached a single working (own, 3) swap and could not block it in 250 iterations; the static
version for arbitrary proper partial colourings is refuted (float, 12-point witness), so a proof must use the greedy dynamics); (b) a global covering/capacity inequality for a rotation portfolio (the lemma type cap2 owns).
