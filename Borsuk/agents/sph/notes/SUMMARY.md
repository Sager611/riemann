# Agent sph — D13 (finite spherical sets in ℝ⁴): summary (2026-12-02)

Full statements and proofs: notes/edgeplane.md. Every item marked **proved** was refereed by a fresh `reviewer` subagent with statement, full proof and (where used) the exact verifier inline; every verdict was "correct with minor fixes", fixes applied (dates in edgeplane.md). Exact certificates: `python3 code/lp_verify.py out/<file> <mode>` (standard library, rational arithmetic; modes b3, n16, b5, 1/2, c50, c42), all ALL OK.

## Results
| # | statement | status |
|---|---|---|
| B5 | every finite X ⊂ S³ with diametral angle θ ∈ (90°, arccos(−0.4579)] (arccos(−0.4579) = 117.2516…°) splits into 5 parts of smaller diameter | proved; uses the published value F_v(2,2,2,2,2;4) = 16 (Lathrop–Radziszowski 2010, computer-assisted); 11 certificates |
| B⁗ | the same for θ ≤ arccos(−0.445) ≈ 116.4233° (same literature input) | proved; 7 certificates |
| B‴ | the same for θ ≤ arccos(−0.4323) ≈ 115.6136° without literature input (B″: θ < 114.0948° by Welch's bound; B: θ < 110.148°) | proved; 13 certificates |
| V | for every θ ∈ (90°, 180°): if some point of S³ is at angle < θ from all of X (equivalently conv X ⊉ B(0, \|cos θ\|)), X splits into 5 parts; every spherical counterexample is of ssd type (node D14) | proved |
| Min degree 6 | a 6-critical spherical configuration has minimum degree ≥ 6, every θ ∈ (90°, 180°) (Lemma D5; Lemmas 3*, 4* for θ > 120°; Lemma Tri120 at 120°) | proved |
| C60 | θ ∈ [115.47°, 131.81°]: a finite X ⊂ S³ with all pairwise angles ≥ 60° has a point with ≤ 5 diametral partners (weak form of KMW Conjecture 4.23) | proved; 14 certificates |
| C42 | a 6-critical configuration has two points at angle < 50° (θ ∈ [116.42°, 120°]) resp. < 42.004° (θ ∈ (120°, 131.81°]); uses |Y| ≥ 16 resp. ≥ 32 (Goedgebeur arXiv:1707.07581) | proved; 6 + 9 certificates |
| LP6, LP6′ | degree-weighted Delsarte bound on S³: g = d₀ + Σ d_k U_k/(k+1), d_k ≥ 0, g < 0 on [t, s] ⇒ a set with distinct inner products in [t, s] and min degree ≥ 6 at t has N² ≤ N(g(1) + 6g(t)) | proved |
| Lemma 7′ | two back points: refined close-point bound φ₁(θ) (6–8° above Theorem B's φ₀) | proved |
| KMW ⇒ D13 | Katz–Mémoli–Wang Conjecture 4.23 (e ≤ 3\|X\| − 5 on S³) implies Borsuk for all finite spherical sets in ℝ⁴ | proved (conditional) |

## Dependency map (statement ← inputs; Lean obligation)
| statement | inputs | Lean (lean/SphD13.lean) |
|---|---|---|
| V: some point of S³ at angle < θ from all of X ⇒ 5 parts (all θ > 90°) | Lemmas 1, 2, 4 (cap, bilinear minimum on a triangle, quarter colouring); Lemma 3 (θ ≤ 120°) or Lemmas 3*, 4* (θ > 120°); a boundary point of {u : ⟨u,x⟩ > t ∀x} with one active constraint | thmV (sorry) |
| min degree 6 (6-critical, all θ > 90°) | Lemma D5 (azimuth case analysis), Lemmas 4*, Tri120 | mindeg6 (sorry) |
| B‴: θ ≤ arccos(−0.4323) | V-lemmas, Theorem B close-point bound (Lemmas 6–9), min degree 6, LP6 (positive definiteness of U_k on S³: Schoenberg / SU(2) characters), 13 exact certificates | thmB3 (sorry) |
| B⁗: θ ≤ arccos(−0.445) | B‴ inputs + F_v(2,2,2,2,2;4) = 16 (Lathrop–Radziszowski 2010, computer-assisted; named hypothesis) + 7 certificates | thmB4 (sorry) |
| B5: θ ≤ arccos(−0.4579) | B⁗ inputs + Lemma 7′ (spherical trigonometry) + 11 certificates with exact close-point cell checks | thmB5, borsuk_sph (sorry) |
| C60 / C42: close pair < 60° / < 50° / < 42.004° | LP6/LP6′, min degree 6; C42 also |Y| ≥ 16 (Folkman) and ≥ 32 (Goedgebeur 2020, computer-assisted) + 14/6/9 certificates | propC60 (sorry) |
| uncovered | θ ∈ (arccos(−0.4579), arccos(−2/3)): clustered ssd configurations, min degree ≥ 6, ≥ 16 points (≥ 32 above 120°), a pair < 50° (< 42.004° above 120°) | — |

## Open window and structure of a counterexample
θ ∈ (arccos(−0.4579), arccos(−2/3)) ≈ (117.25°, 131.81°). A 6-critical configuration Y is of ssd type, has minimum degree ≥ 6, every directed edge bad (neighbour directions meet every half-open quarter), is K₄-free with ≥ 16 points, triangle-free with ≥ 32 points for θ > 120°, and contains two points at angle < 50° (θ ≤ 120°) resp. < 42.004° (θ > 120°). Closing the window needs a cluster (close-pair) lemma.

## Method
- Edge-plane colouring: for an edge pq (angle θ), colour 5 = the open cap of radius θ/2 around the midpoint of the arc pq, plus p; all other diametral pairs project to obtuse vectors in Π = {p,q}^⊥ (W-components lie in the triangle conv(p, q, t(p+q)/(1+t)), where the inner product is ≥ t); half-open quarters of Π give colours 1–4; q needs a quarter free of its neighbours' directions. A virtual point with a single neighbour gives Theorem V.
- Local-to-global: in a 6-critical configuration a close pair forces a good edge (Theorem B, Lemma 7′), so all angles are ≥ φ₁(θ); minimum degree ≥ 6 with all angles ≥ φ₁ contradicts a degree-weighted Delsarte LP bound (exact rational certificates), optionally with Folkman-number lower bounds on |Y|.

## Barriers (numerical, not proofs)
- Single-vertex close-point arguments + the LP cannot reach θ = 118° (an all-bad 6-direction set in a cap of radius 104.0°, diameter 152.3°, separation 67.9° exists) and give nothing for θ ≥ 120° (near-antipodal directions: circumradius ≈ 92.5°) (code/q1_circ.py).
- Two-point LP bounds cannot see clusters (one close partner per point already reduces the degree condition to 3).
- Fixed 5-partitions of S³: isodiametric lower bound 121.1°; simplex cells 131.81°; local edge reassignments make it worse.
- Every D14 ssd set (503) has a good directed edge (code/tmove.py); single-vertex all-bad configurations exist from ≈ 113° on (code/q1_anneal.py).

## Lean
lean/SphD13.lean: Mathlib statements thmB2, thmB3, thmB4, thmB5, thmV, mindeg6, propC60, borsuk_sph (proofs `sorry`); compiles (leanrun.sh, 47 s, 2.4 GB).

## Novelty checks
Scouts: arXiv listings math.MG 2026-11/12, math.CO 2026-12 — nothing on Borsuk for spherical sets, diameter graphs on S³ or KMW follow-ups; Kupavskii arXiv:1306.3910 (θ < 90°); Horváth–Prok arXiv:2501.16121 (χ ≥ n + 1 only); Katz–Mémoli–Wang arXiv:2301.13076 v2 (conjectures; their Thm 4.21 e ≥ 3n − 5 uses Kalai's g₂ ≥ 0; no theorem of type B5, V, C60). Not checked: Katz, DCG 4 (1989) §5.

## Suggested TREE / NOGO lines
- TREE D13: "proved for θ ≤ arccos(−0.4579) ≈ 117.25° (B5; ≤ 115.61° without Folkman numbers, B‴); every θ > 90° reduced to ssd-type configurations (V) with min degree ≥ 6, ≥ 16 points, and a pair at angle < 50° (< 42.004° above 120°) (C60, C42); open: (117.25°, 131.81°), needs a cluster lemma".
- TREE D14: "D13 ⊂ D14 exactly: spherical counterexamples are ssd type (V)".
- NOGO (proved): "spherical sets with θ ≤ 117.25° — 5 parts (B5)"; "non-ssd spherical sets, any θ > 90° — 5 parts (V)"; "spread spherical sets (all angles ≥ 60°), θ ∈ [115.47°, 131.81°] — a vertex of degree ≤ 5 (C60)".
- NOGO (numerical): "single-vertex close-point lemmas + LP6 stop below 118°; nothing for θ ≥ 120°".
