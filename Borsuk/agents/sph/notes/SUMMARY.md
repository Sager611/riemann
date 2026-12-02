# Agent sph — D13 (finite spherical sets in ℝ⁴): summary (2026-12-02)

Full statements and proofs: notes/edgeplane.md. Every item below marked **proved** was refereed by a fresh `reviewer` subagent with statement and full proof inline (verdicts and dates in edgeplane.md; all "correct with minor fixes", fixes applied).

## Results
| # | statement | status |
|---|---|---|
| B″ | every finite X ⊂ S³ with diametral angle θ ∈ (90°, arccos(−1/√6)) ≈ (90°, 114.0948°) splits into 5 parts of smaller diameter | proved |
| V | for every θ ∈ (90°, 180°): if conv X ⊉ B(0, |cos θ|) — equivalently the closed caps of radius 180° − θ around X do not cover S³, equivalently some point of S³ is at angle < θ from all of X — then X splits into 5 parts. Every spherical counterexample is of ssd type (node D14; Katz "pointwise extremal") | proved |
| D5, D5*, Tri120 | a vertex of degree 1…5 forces 5 parts (θ ≠ 120°; at 120° also via Tri120) ⇒ a 6-critical spherical configuration has minimum degree ≥ 6, for every θ ∈ (90°, 180°) | D5, D5* proved; Tri120 review pending |
| 3*, 4* | θ > 120°: points of X on the great circle through an edge pq lie on the arc opposite the midpoint and have all neighbours in the cap B5 ∪ {p, q}; the edge-plane colouring needs no genericity there | proved |

## Structure of a counterexample (6-critical spherical configuration Y)
θ ∈ [114.0948°, 131.81°); Y is of ssd type (every x has the tangent facet conv N(x) of conv Y through −|t|x, so deg x ≥ 4 and the neighbour directions surround); minimum degree ≥ 6; for every directed edge (q, p) the directions of N(q) \ {p} in the plane {p,q}^⊥ meet every half-open quarter; K₄-free (θ > 109.47°); triangle-free if θ > 120°; for θ < 120° no two points closer than φ₀(θ) (tan(φ₀/2) = sinθ √((1+2t)/(3+2t))/|t|; 65.9° at 114.09°, 35.8° at 118°).

## Conditional
Katz–Mémoli–Wang (arXiv:2301.13076, v2; v3 withdrawn), Conjecture 4.23: e(G(X)) ≤ 3|X| − 5 for every finite X ⊂ S³ of diameter > π/2. With the minimum-degree corollary this conjecture implies Borsuk's conjecture for **all** finite spherical sets in ℝ⁴ (KMW derive only χ ≤ 6). It suffices that every ssd-type set in S³ has a vertex of degree ≤ 5.

## Method (one paragraph)
Edge-plane colouring: for an edge pq (angle θ), colour 5 = points in the open cap of radius θ/2 around the midpoint m of the arc pq, plus p (independent; no neighbour of p, q in it). Every other diametral pair x, y projects to the plane Π = {p,q}^⊥ with ⟨π_x, π_y⟩ ≤ 0 (the components in span(p,q) lie in the triangle conv(p, q, t(p+q)/(1+t)), on which the inner product is ≥ t); half-open quarters of Π give 4 more colours; q needs a quarter free of its neighbours' directions (far-point lemma from a close point, top neighbour in a hemisphere, ≤ 5 neighbours), or q is a virtual point with one neighbour (Theorem V). In the lift to ℝ⁵ (Lemma L) the cap is the half-space where the latitude direction has negative coefficient, and Lemma 2 is the computation of Lemma N′.

## Negative / numerical (not proofs)
- Single-vertex arguments cannot pass ≈ 113°: neighbour-direction configurations on S² with no free quarter at any point exist with 8 points and diameter 130°, 6 points and diameter ≈ 150° (code/q1_anneal.py).
- Generalised Lemma K (4-frame in the dual cone of the lift) fails on ssd sets above 113° (code/kframe.py).
- Spherical contact (Voronoi) cells of 5-subsets fail (angle 180° inside a cell for degenerate subsets; code/sphcells.py).
- Pocket colourings (remove x, add a virtual point) succeed on all 80 D14 ssd sets (code/pocket.py).

## Lean
lean/SphD13.lean: Mathlib statements of B″ (thmB2), V (thmV) and the Borsuk form (borsuk_sph), proofs `sorry`; compiles (20 s, 2.3 GB, leanrun.sh).

## Novelty checks
Scouts (arXiv pages): Kupavskii arXiv:1306.3910 (θ < 90°: χ ≤ 4), Horváth–Prok arXiv:2501.16121 (only χ ≥ n + 1 for ssd polytopes, = Prop. S for large angles), Katz–Mémoli–Wang arXiv:2301.13076 v2 (PDF text read: candidates and edge-count conjectures, no theorem of type B″ or V). Not checked: Katz, Diameter-extremal subsets of spheres, DCG 4 (1989) §5 (not on arXiv).

## Suggested TREE / NOGO lines
- TREE D13: "proved for θ < 114.0948° (B″) and reduced to ssd-type sets for every θ > 90° (V); a 6-critical spherical configuration has min degree ≥ 6; open: ssd-type sets with min degree ≥ 6 in [114.09°, 131.81°)".
- TREE D14: "D13 ⊂ D14 exactly: spherical counterexamples are ssd type (V)".
- NOGO (proved): "spherical sets with θ ∈ (90°, 114.0948°) — 5 parts (B″)"; "non-ssd spherical sets, any θ > 90° — 5 parts (V)".
