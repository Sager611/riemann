# PLE — patch list extension at the type-3 crux: FINAL STATUS (open3b, 2026-12-03 21:29 UTC)

Reviews 2026-12-03_1113, _1613, _1913.  Details and runs: PATCH.md §8–§11.  Labels: PROVED (argument), CERTIFIED (outward interval branch
and bound, or exact rational certificate), EXACT (exact arithmetic in Q(√3)), NUMERICAL (float sets and searches; a stalled or timed-out
search excludes nothing).  **Bottom line: PLE(1/4, 0.999) is a CANDIDATE — neither proved nor refuted.  No admissible counterexample found.**

## Statement
Admissible X: finite, diameter <= 1, inside Ω₃(r) = B(0, √r) ∩ ⋂ B(p_k, 1), containing the three contacts p_0, p_1, p_2 (a triangle with
sides <= 1 inscribed in the circle of radius √r in the plane W, centre inside).  x = (u, b), u ∈ W, b ∈ Π = W⊥.  T = 0.999, β = 1/4.
- Exterior E = contacts ∪ {non-contacts with |b| <= 1/4}, FROZEN with the W-Voronoi colouring c(z) ∈ {0, 1, 2} (closed cells; any tie rule).
- Patch P = {non-contacts with |b| > 1/4}.  List L(x) = {0, …, 4} minus {c(z) : z ∈ E, |x − z| >= T}.
- **PLE(1/4, 0.999): G_T[P] has a proper L-colouring.**  PLE + C1 give a proper 5-colouring of G_T(X) at the same T; for a compact
  admissible set adjoin the contacts to each finite subset and apply graph-colouring compactness (each class has diameter <= T < 1).

## Radii a successful PLE lemma covers (review 1913)
- Implication: PLE + C1 give a proper 5-colouring of G_0.999(X), and C1 is CERTIFIED for every r ∈ [0.301, 1/3] and every admissible
  contact triangle (U1P(0.25), ten slices, directed endpoints, reviewer SOUND).  So **PLE(1/4, 0.999) for every finite admissible X at every
  r ∈ [0.301, 1/3] would give compact Open3 on the whole row 0.3042 < r <= 1/3 (indeed on [0.301, 1/3]) with the one uniform T = 0.999.**
- L1 (PROVED) and L2′ (CERTIFIED) are row-wide too.  **L3 / BSEP and the residual-configuration search are established only at r = 1/3**
  (equilateral contacts), as are the exact C15* / 435-set tests.  On the row the 90° rule is not available: at an isosceles r = 0.32
  configuration NUMERICAL U2(0.35) gives 1.00544 > T², and U2(0.35)'s domain is contained in U2(0.25)'s (this is not a PLE
  counterexample).  The SDP exclusions use only ball, edge and diameter constraints, so they persist at smaller radii (a smaller ball),
  but the configurations were generated with the r = 1/3 rule.  Lemma VC holds for every r with 2r < T² (≈ 2.5616 at r = 0.3042).
  Off r = 1/3, PLE has only numerical support (rand_row.py: 1,600 random saturated sets on 8 row configurations, all list-colourable).
- Hence a PLE lemma along the present route would cover **r = 1/3 only**; the row needs a patch argument that does not use the 90° rule.

## Proved / certified
| | statement | status |
|---|---|---|
| C1 | the frozen exterior colouring is proper in G_0.999 | CERTIFIED, whole row [0.301, 1/3] (U1P(0.25)) |
| L1 | 3, 4 ∈ L(x) | PROVED |
| L2′ | c ∈ L(x) for every cell c whose 1/20-thickening contains x (in particular x's own cell) | CERTIFIED, whole row |
| L3 | 0.999-far patch points have b-angle > 90° (U2(0.25)); patch neighbourhoods bipartite | CERTIFIED, r = 1/3 only |
| BSEP | 0.999-far patch points have b-angle > 119.5° if their u's share a closed W-Voronoi cell, > 91° otherwise (numerical optima 119.74°, 91.14°) | CERTIFIED, r = 1/3 only (cert_sep.py: 490,363 / 4,393,829 boxes) |
| ZONE | BSEP refined by closed radial bins of the u's — three bins (cuts 521/3000, 521/1500): same cell 119.5° / 127° / 125° / 178° for bins (≤1,≤1) / (0,2) / (1,2) / (2,2); different cells 115.5° (0,0), 113.5° (0,1), (0,2), 102° (1,1), 94° (1,2), 91° (2,2); also a five-bin table (PATCH.md §11) | CERTIFIED, r = 1/3 only (cert_zone.py, 1,151–376,039 boxes each; reviewer SOUND for the 3-bin logic) |
| K4 | G_0.999 is K4-free; with L1 + L2′ (lists of size >= 3) an obstruction has >= 6 patch points | PROVED |
| VC | for 2r < T²: G_T(X), X ⊂ B(0, √r), has vector chromatic number <= 1 + 2r/(T² − 2r) (<= 3.0121 at 1/3); ball-and-edge SDP infeasibility ⇔ exceeding it | PROVED (reviewed), every such r |
| OB / OB′ | PLE(β, 0.999) fails for every β ∈ (t*, R), t* = (√3/2)(T² − 2/3) ≈ 0.28694 (C15*, C15*(T)) | EXACT / PROVED |

## Tests and exact lists (review 1613 task 1)
EXACT (Q(√3), exterior frozen): C15* at β = 1/4 — no forbidden colour, 12 patch points with full lists, extends.  435-point blocker —
max |b| ≈ 0.0627, patch EMPTY, frozen exterior proper (classes 145/145/145); with β = 0 (432 patch points, lists of size 3–4) still
list-colourable.  C15* at β = 0.29 — the three poles keep only {3, 4} and form a triangle (the exact OB failure).  NUMERICAL (exterior
frozen): ≈ 50 float sets, 1,600 random row sets, pool CEGARs (stalled SAT), Kempe-greedy (never failed): no obstruction observed.

## Geometric reason for residual configurations (review 1613 task 2) — PARTIAL, r = 1/3
Outer-body model: abstract configurations (b-angles on a grid, cells), edges only between b-angles > 90° apart (L3), worst-case lists
{cell, 3, 4}; uncolourable ones reduced to edge-critical cores.  **888 edge-critical uncolourable configurations found (12–44 points).**
1. **Dimension-free reason (Lemma VC / spectral packing):** 705 are excluded on every admissible set by EXACT rational SDP certificates
   (plus Π7 = 7-antihole core of the first one); the certificates use only the ball, edge and diameter constraints.
2. **Planarity of Π (Lemma BSEP + circular embedding):** the other 183 passed the numerical SDP filter (feasible in the rank-relaxed
   SDP).  For 142 of them CP-SAT returned GRID INFEASIBLE for a circular embedding of the b-angles with the BSEP separations (relaxing
   0.01° grid; HiGHS agrees): excluded (CERTIFIED separations + solver outcome).
3. **Certified radial zones (ZONE):** each point picks a closed radial bin; with the CERTIFIED bin-pair separations CP-SAT returned
   GRID INFEASIBLE for 22 of the last 41 (three bins) and for 2 more (five bins): excluded (CERTIFIED separations + solver outcome).
4. **17 lack a proved exclusion:** 5 are rejected only with NUMERICAL 4×4-zone estimates (s103 #15 #86, s104 #82, s206 #18 #37); 12 (35–44 points, ALL from the generator with G1 imposed: s206 #0 #4 #13 #17 #20 #29 #30 #36 #40 #42, s207 #2,
   s202 #0) are excluded by nothing, not even numerically (solver time limits).  All 183 SDP-feasible ones were tried in the true 2 + 2
   geometry (several methods, incl. starts from a zone solution): no realisation found (best slack −0.0457; solver limit).
**Tally: 871 of 888 excluded on every admissible set at r = 1/3 (705 exact SDP certificates, 142 BSEP + circular embedding, 24
certified radial zones; the last two groups via CP-SAT outcomes); 17 open.**
Useless as convex cuts (no SDP-feasible candidate removed): U2 on edges, planar W-diameters, linearised G1, exterior witnesses.

## Classification of failures (review 1613 task 3; frozen exterior: review 1913)
| item | what failed | class | exterior frozen? |
|---|---|---|---|
| PLE(β), β ∈ (t*, R) — C15*, C15*(T) | the lemma itself (β too large) | ADMISSIBLE SET, EXACT | yes (crowns frozen, poles keep {3, 4}) |
| rules G, G′ (one-pass greedy) | rule | admissible set, float witnesses | yes |
| static Kempe lemma KS-any; lemmas R3, R4 | candidate lemmas | admissible set, float | yes |
| residual configurations (888) | no realisation found | OUTER-BODY RELAXATION | frozen-exterior model; worst-case lists, not witnessed lists |
| rank-relaxed SDP (183 feasible) | relaxation too weak | OUTER-BODY RELAXATION | the SDP itself does not enforce freezing |
| realisation of the 17 open configurations; zone CP-SAT time limits; pool CEGARs, kg/pe adversaries | nothing found | SOLVER LIMIT | yes |
| V2 at T = 0.91 (pv5–pv7) | candidate (lists {vor, 3, 4} for points chosen freely) | admissible set, float | no: every point, exterior included, may take vor(x), 3 or 4; T = 0.91 |
| Rules W, S3 | no failure observed (W pushed to 9 % valid rotations) | numerical | yes: W freezes ‖b‖ < 0.28, S3 freezes ‖b‖ <= 0.28 (both contain the PLE exterior) |
| Rule U″ | no failure observed | numerical | no (repairs recolour exterior points) |
| quarter / Theorem-R family | family | admissible set X96′, EXACT | independent of the colours of all other points, frozen or not |
| NC(β) | family (normal-cone rule) | admissible set C15*, EXACT + CAP60 | not a patch statement |
**No admissible failure of PLE(1/4, 0.999) with the exterior frozen is known; the only known exact PLE failures are for t* < β < R
(t* ≈ 0.28694); no exhaustive classification is proved.**

## Open (what a proof needs)
A rounding lemma that uses the 2 + 2 dimensions: residual list configurations with vector chromatic number <= 3.0121 and a realisation
with BSEP-separated b-angles and positions in Ω₃ are list-colourable (general rounding fails: KG(3k, k) has χ_v <= 3, χ = k + 2).
Or a constructive route: a separating Kempe pair for every stuck point of Kempe-greedy (the static version is refuted, float), or a
global capacity inequality.  Refutation side: realise one of the 17 open configurations (with exterior witnesses) in true geometry.
