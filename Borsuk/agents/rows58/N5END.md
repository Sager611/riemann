# N5END — n = 5, three-contact endpoint r = 1/3: margin ceilings, fixed-rule barriers, rule candidates (agent rows58)

Labels: **proved** (paper proof here), **certified** (exact data + kissat/DRAT + drat-trim, independent re-check),
**numerical**. Notation: ℝ⁵ = W ⊕ Π, W = span of the contacts p₀, p₁, p₂ (unit equilateral triangle, centre 0, |p_i|² = 1/3),
Π = W^⊥ ≅ ℝ³, x = (w, b). Ω₃ = B(0, 1/√3) ∩ ⋂ B(p_i, 1). Admissible set: X ⊂ Ω₃ ∪ {p_i}, diam ≤ 1 (smallest ball B(0, 1/√3)).
β₆(X) = largest t such that the graph {pairs at distance ≥ t} is not 6-colourable: every 6-colouring of X has a
monochromatic pair at distance ≥ β₆(X). A rule with uniform margin T at the endpoint exists ⟺ sup_X β₆(X) < 1 (compactness principle).

## 1. Elementary facts (proved)
- E1. The W-projection of Ω₃ is the Reuleaux triangle of the contacts (|w − p_i| ≤ |x − p_i| ≤ 1).
- E2. For t > √(2/3) no point of Ω₃ is at distance ≥ t from all three contacts: summing |x − p_i|² = |x|² + 1/3 − 2⟨x, p_i⟩ ≥ t²
  over i (Σp_i = 0) gives |x|² ≥ t² − 1/3 > 1/3. Hence the contacts plus a regular tetrahedron of radius 1/√3
  in Π (all pairwise distances ≥ √(2/3), ≤ 1) give **β₆ ≥ √(2/3) = 0.8165** (K₇ at threshold √(2/3)).
- E3. Lemma Q of crux/S120_note.md is dimension-free: a non-contact unit pair has ⟨b(x), b(y)⟩ < 0 (same proof).
- E4. **The n = 4 quarter machinery (Theorem R, S120, D3E) has no 6-colour analogue in ℝ⁵.** It colours non-contact points by
  classes of Π-directions within which Lemma Q forbids unit pairs, i.e. non-obtuse classes. In Π = ℝ³ these need ≥ 7 classes:
  the obtuse graph (⟨u, v⟩ < 0) on the 290 primitive integer directions of [−3, 3]³ is not 6-colourable (acute_cover.py, SAT;
  exact integer inner products; also the spherical isodiametric bound: non-obtuse sets have area ≤ cap(45°), 4π/1.840 > 6).
  In n = 4 (Π = ℝ²) four quarters + one extra colour = 5 exactly; in n = 5 the count is ≥ 7 + 1 > 6.

## 2. Contact-star barrier (proved, all n)
X₀ = {p₀} ∪ Σ₀, Σ₀ = {|x|² = 1/3, ⟨x, p₀⟩ = −1/6} = S^{n−2} of radius ½ (centre −p₀/2; contains p₁, p₂), is admissible, and every
point of Σ₀ is at distance exactly 1 from p₀. A rule with margin T < 1 must cover Σ₀ by n closed parts (all colours but p₀'s),
each of angular diameter ≤ 2 arcsin T. By the spherical isodiametric inequality (caps maximise measure among measurable
sets of given geodesic diameter D < π, all dimensions: E. Schmidt, Math. Nachr. 1948/49; statement and references in
Böröczky–Sagmeister arXiv:2207.03043, Thm 1.2; parts may be taken closed, closures keep the diameter)
n·σ(arcsin T) ≥ 1 with σ(ρ) the normalised measure of a cap of radius ρ in S^{n−2}. Hence **T*_n ≥ m_n**:
n = 4: 0.8660 (cap fraction ¼ on S²: ρ = 60°); **n = 5: 0.8707** (⅕ on S³: ρ ≈ 60.54°); n = 6: 0.8763; n = 7: 0.8820;
n = 8: 0.8873 (values checked by review 1; proof with the compactness step: N5END_proofs.md P5);
m_n → 1 as n → ∞ (caps of measure 1/n on S^{n−2} have radius → 90°). If the regular-simplex Voronoi partition of S^{n−2} into n
parts were optimal, the star would force sin(θ_{n−1}/2) = √((1 + c_{n−1})/2): 0.9129 (n = 5), 0.9239, 0.9354, 0.9420 (n = 6..8),
with θ, c from LOW.md Theorem LR. Numerical (sph_beta.py, SAT on samples; a sample's critical angle is a lower bound for the sphere's): S² with 4 colours
needs angle ≥ 121.4° on 3,000 points (isodiametric 120°, tetrahedral Voronoi 125.26°), so the n = 4 star forces ≥ 0.872;
S³ with 5 colours: 117.06° on 840 points (600-cell + random; too sparse), denser runs on AWS.

## 3. Fixed (contacts-only) rules — certified barriers
A fixed rule is a partition of the body; pairs > 1 may share a class (band version [t, 1]). WLOG frames: F (sign choice:
x₃, x₄, x₅ ≤ ½) and F2 (Π rotated by the intermediate value theorem: |x₃|, |x₄| ≤ ½, x₅ ≤ ½).
- **Certified:** band graph G[0.899994, 1] is not 6-colourable on 179 exact points of Ω₃^F (cert/band090.json; band_cert5.py;
  independent band_check5.py VERIFIED) and on 188 exact points of Ω₃^{F2} (cert/bandF2_090.json). So no fixed partition of Ω₃
  (not even one defined only on the framed body Ω₃^{F2}, framed sets kept in place) is a rule with margin < 0.899994
  (scope: N5END_proofs.md P6).
- **Certified:** band graph G[0.919995, 1] (squared threshold 84639/100000) is not 6-colourable on 287 exact points of
  Ω₃^{F2} (cert/bandF2_092.json; kissat + drat-trim VERIFIED; independent band_check5.py: see STATUS). Fixed rules need
  margin > 0.919995. (0.93, 0.94: runs killed on the shared AWS box; one rerun at 0.93 pending.)

## 4. All rules (X-dependent) — margin ceiling
- **Certified: T*₅ ≥ 0.8999994.** An admissible set of 858 exact points (contacts in ℚ(√3), others rational; diameter 1, smallest
  ball B(0, 1/√3)) every 6-colouring of which has a monochromatic pair at distance ≥ √(809999/1000000) (cert/far090.json:
  far_cert5.py, exact admissibility of all pairs, 104,110 exact far edges, kissat UNSAT + drat-trim VERIFIED; independent
  re-check far_check5.py: see STATUS). Found by cegar5b.py (far CEGAR with structured candidates + greedy extension), 7 runs:
  β₆ = 0.900148 (1,500 points), 0.90001, 0.8956, 0.8951, 0.8929, 0.8900, 0.8815 (numerical).
- Same method at n = 4: 0.8969 (cex4's certified 0.902793), so n = 5 is not easier at the endpoint.
- Stability below the endpoint (equilateral contacts of radius √r): β₆ = 0.900568 (r = 0.33), 0.900041 (0.325), 0.895478 (0.32);
  0.880859 (0.31), 0.880053 (0.30), ≥ 0.875 (0.295, running). No thin layer (unlike n = 4's NC obstruction): the ceiling stays
  ≈ 0.88–0.90 across the whole row 3 window [r₀(5) = 0.2929, 1/3].

## 5. Rule candidates (numerical)
| rule | E_T at T = 0.9 / 0.95 / 0.99 / 0.999 on the far-CEGAR sets | P(good) at 0.95 / 0.99 |
|---|---|---|
| Haar central fan (apex 0) | 5.9 / 4.0–4.4 / 0.72–0.87 / 0.35–0.38 | 0.001 / 0.43–0.50 |
| aligned fan (3 vertices (2/√5)p̂_i + c/√5, 3 in Π), Haar Π-rotation | 5.6 / 2.9 / 0.33 / 0.10 | 0.044 / 0.73 |
| same, W-rotated 60° or 180° | 6.0 / 5.1 / 2.9 / 1.9 | 0 / 0 |
The aligned fan is the best natural family found; effective margin ≈ 0.99 under the union bound, ≈ 0.95 with set-dependent
rotation on these sets. No proof route: a union bound needs a global capacity inequality (as in n = 4).

## Decision (for the orchestrator)
- The three-contact endpoint of n = 5 is as constrained as n = 4's: certified ceilings 0.8999994 vs 0.902793 (same CEGAR method
  at n = 4: 0.8969; n = 6: ≥ 0.895 numerical); fixed rules > 0.919995 certified; the ceiling does not thin out below 1/3.
- Every row top has the same 'excess one' structure: m contacts (a unit regular (m−1)-simplex) need m colours and the
  Π-sphere S^{n−m} needs n − m + 2 (Lusternik–Schnirelmann), m + (n − m + 2) = (n + 1) + 1, so a contact colour must be shared.
- The n = 4 structural route (quarter rules, S120/Theorem R) cannot transfer (E4), and the contact star forces a margin that
  grows with n (§2).
- So the extra colour does not open a route at n = 5's three-contact row; a proof needs a genuinely new rule (or a global UB
  capacity inequality), as for n = 4's Open3.
