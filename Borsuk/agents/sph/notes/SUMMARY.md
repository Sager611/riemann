# Agent sph — D13 (finite spherical sets in ℝ⁴): summary (2026-12-02)

Full statements and proofs: notes/edgeplane.md. Every item marked **proved** was refereed by a fresh `reviewer` subagent with statement and full proof inline (verdicts and dates in edgeplane.md; all "correct with minor fixes", fixes applied).

## Results
| # | statement | status |
|---|---|---|
| B‴ | every finite X ⊂ S³ with diametral angle θ ∈ (90°, arccos(−0.4323)] ≈ (90°, 115.6136°] splits into 5 parts of smaller diameter (B″: θ < 114.0948° by Welch; B: θ < 110.148°) | proved (13 exact LP certificates, `code/lp_verify.py`) |
| V | for every θ ∈ (90°, 180°): if some point of S³ is at angle < θ from all of X (equivalently conv X ⊉ B(0, |cos θ|)), X splits into 5 parts. Every spherical counterexample is of ssd type (node D14; Katz "pointwise extremal") | proved |
| Min degree 6 | a 6-critical spherical configuration has minimum degree ≥ 6, every θ ∈ (90°, 180°) (Lemma D5; Lemmas 3*, 4* for θ > 120°; Lemma Tri120 at 120°) | proved |
| C60 | for θ ∈ [115.47°, 131.81°]: a finite X ⊂ S³ with all pairwise angles ≥ 60° has a point with ≤ 5 diametral partners; so a minimal counterexample has two points at angle < 60° | proved (14 exact certificates) |
| LP6 | degree-weighted Delsarte bound on S³: g = Σ d_k U_k/(k+1), d_k ≥ 0, g < 0 on [t, s], g(1) + 6g(t) < 0 ⇒ no Y with inner products in [t, s] and min degree ≥ 6 | proved |
| KMW ⇒ D13 | Katz–Mémoli–Wang Conjecture 4.23 (e ≤ 3|X| − 5 on S³) implies Borsuk for all finite spherical sets in ℝ⁴ | proved (conditional) |

## Open window and structure of a counterexample
θ ∈ (115.6136°, 131.81°). A 6-critical configuration Y is of ssd type (every point of S³ is at angle ≥ θ from some point of Y), has minimum degree ≥ 6, every directed edge is bad (the neighbour directions meet every half-open quarter), is K₄-free, triangle-free for θ > 120°, and contains two points at angle < 60°. Closing the window needs a close-pair lemma.

## Method
- Edge-plane colouring: for an edge pq (angle θ), colour 5 = points in the open cap of radius θ/2 around the midpoint m of the arc pq, plus p; every other diametral pair projects to obtuse vectors in the plane Π = {p,q}^⊥ (W-components lie in the triangle conv(p, q, t(p+q)/(1+t)), on which the inner product is ≥ t); half-open quarters of Π give colours 1–4; q needs a quarter free of its neighbours' directions. Virtual point with one neighbour → Theorem V.
- Global step: in a 6-critical configuration close points force a good edge (angle ≥ φ₀(θ)), and minimum degree ≥ 6 with all angles ≥ φ₀ contradicts a degree-weighted Delsarte LP bound (exact rational certificates).

## Negative / numerical (not proofs)
- Single-vertex arguments fail near 113° (code/q1_anneal.py), still at 114.5° with separation (code/q1_sep.py).
- LP angle needed: 54.7° (116°), 51.3° (120°), 50.8° (122°), 54.8° (128°), 58.5° (131°) (code/lp_smax.py).
- Every D14 ssd set (503) has a good directed edge (code/tmove.py); dual 4-frames fail above 113° (code/kframe.py); spherical contact cells degenerate (code/sphcells.py).

## Lean
lean/SphD13.lean: Mathlib statements (FiveColourable, thmB2, thmV, borsuk_sph), proofs `sorry`; compiles. Needed for proofs: 2-plane projections and half-open sectors, a bilinear minimum over a triangle, positive definiteness of U_k on S³ (SU(2) characters), exact polynomial sign checks.

## Novelty checks
Kupavskii arXiv:1306.3910 (θ < 90°: χ ≤ 4); Horváth–Prok arXiv:2501.16121 (χ ≥ n + 1 only); Katz–Mémoli–Wang arXiv:2301.13076 v2 (conjectures, no theorem of type B‴, V, C60). Not checked: Katz, DCG 4 (1989) §5.

## Suggested TREE / NOGO lines
- TREE D13: "proved for θ ≤ 115.6136° (B‴); every θ > 90° reduced to ssd-type configurations (V) with min degree ≥ 6 and a pair at angle < 60° (C60); open: (115.61°, 131.81°)".
- TREE D14: "D13 ⊂ D14 exactly: spherical counterexamples are ssd type (V)".
- NOGO (proved): "spherical sets with θ ≤ 115.6136° — 5 parts (B‴)"; "non-ssd spherical sets, any θ > 90° — 5 parts (V)"; "spread spherical sets (all angles ≥ 60°), θ ∈ [115.47°, 131.81°] — a vertex of degree ≤ 5 (C60)".
