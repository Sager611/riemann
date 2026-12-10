# TL.md — what Lemma G adds for the union bound: the thin-layer law and the δ² scaling (agent a research track, 3 Dec 2026)

Labels: PROVED / NUMERICAL / HEURISTIC / CONJECTURE.  Review: fresh reviewer 2026-12-03 ≈14:00 UTC (review_tl_1.md): Lemma TL
PASS; consequences PASS WITH FIXES; note as first written FAIL (unproved covering claim, overstated Hopf comparison) — all fixed
below.  Notation as in agents/ub/M1.md: R² = r = 3/10 + δ, unit chord (x, y), u = x − y, m = (x + y)/2, φ = ⟨m, u⟩ = (|x|² − |y|²)/2.
A chord is *capturable* if x, y ∈ B̄(0,R) and |m|² ≥ 1/20 (necessary for lying in one closed cell of the central fan: M1 Lemma C.2).

## 1. Lemma TL (PROVED; elementary)
For two unit chords (x,y), (x',y') of a set of diameter ≤ 1:
  (G)  |2(φ − φ') + ⟨m + m', u' − u⟩| ≤ |u − u'|²/4 − |m − m'|².
If both are capturable, then |φ|, |φ'| ≤ δ and
  (TL) |⟨m + m', u' − u⟩| ≤ 4δ + |u − u'|²/4 − |m − m'|².
*Proof.* |x − y'| ≤ 1, |x' − y| ≤ 1 with x − y' = (m − m') + (u + u')/2, x' − y = −(m − m') + (u + u')/2 and |u + u'|² = 4 − |u − u'|²
give |⟨m − m', u + u'⟩| ≤ |u − u'|²/4 − |m − m'|² (ub's Lemma G); ⟨m − m', u + u'⟩ = 2(φ − φ') + ⟨m + m', u' − u⟩ exactly.
Capturable: max(|x|², |y|²) = |m|² + 1/4 + |φ| ≤ 3/10 + δ and |m|² ≥ 1/20 give |φ| ≤ δ. ∎
**Consequences (PROVED).** With t = |u' − u|:
- (normal displacement) |⟨m̂, u' − u⟩| ≤ (2δ + t²/4)/|m|  (use ⟨m + m', u' − u⟩ = 2⟨m, u' − u⟩ + ⟨m' − m, u' − u⟩ and
  |m − m'|t − |m − m'|² ≤ t²/4).  The displacement between two capturable chord directions is nearly orthogonal to the midpoint.
- (excluded shell) If |⟨m, w⟩| ≥ a for w = (u' − u)/t and a² > 2δ, then t ∉ (2(a − √(a² − 2δ)), 2(a + √(a² − 2δ))); for a = μ ≈ √(1/20)
  and small δ the excluded interval is ≈ (8.94δ, 0.894).  Uniform sufficient condition (a² ≥ 1/20 − δ²): δ < √1.05 − 1 ≈ 0.0247;
  on the circumsphere (φ ≡ 0, |m|² = r − 1/4) δ < 1/20.  This bounds the thickness of the capturable layer along m̂ by ≈ 4δ/μ; it does
  NOT by itself give a second sheet or an area bound.
- On the circumsphere use (G) directly (no 4δ slack): |⟨m + m', u' − u⟩| ≤ t²/4 − |m − m'|², cap's Whitney condition (SPHERICAL.md §2).
- The Hopf field (HOPF.md; m(u) = c·iu) has ⟨m + m', u' − u⟩ = 2c⟨iu, u'⟩, linear in t except for displacements orthogonal to iu: it
  violates (TL) at every base point (in the directions along iu); its capturable directions fill S³.
- Lower scale cutoff (reviewer's example): fix |m|² = 1/20 and take all endpoints m ± u/2 with |u| = 1, |⟨m,u⟩| ≤ δ; this compact
  admissible set has a 3-dimensional band of capturable directions (thickness ≈ 2δ/|m|). So "2-dimensional" holds only at scales
  ≫ δ/μ; any covering bound N_ε ≲ A/ε² needs ε ≳ δ/μ (below that, N_ε ≲ A·(δ/μ)/ε³).

## 2. Why the scaling changes from δ to δ² (HEURISTIC dimension count; NUMERICAL support)
Deterministic input (from M1's own enclosures, Lemma C): a chord captured by cell 0 via the pairing {ab|cd} has off-support mass
Σμ_k ≤ μ̄ = O(δ) (so x is within O(δ) of the 2-plane P_ab = span(w_a, w_b), y within O(δ) of P_cd), p̄ − λ = O(δ), |p°|² ≤ 4δ.
Of the three p° directions, the σ-direction p° ∝ σ moves (u, m) by (ε v_0, (ε√5/2) d_σ) at first order and changes φ by
ε(s₀ + √5/2) + O(ε² + δ); |φ| ≤ δ bounds it by ≈ δ/1.34. The two others are the along-edge slides
  u = d_σ + α ê_ab − β ê_cd + O(δ),  m = m₀ + (α ê_ab + β ê_cd)/2 + O(δ),
with (both ends on the circumsphere, ends on the two 2-faces) 2R²(1 + (2/3)cos α cos β) = 1, i.e. cos α cos β = 1 − (25/3)δ + O(δ²),
so α² + β² ≈ (50/3)δ to first order.
HEURISTIC count: capture = 5 conditions of tolerance O(δ) with 2 unknowns of range √δ; a chord family of dimension k adds k unknowns,
suggesting P ~ δ^{4−k}·… (k = 3: δ; k = 2: δ²; k = 0: δ⁴). Not a proof: neither the Haar exponent nor a uniform covering bound
follows from counting (see the cutoff above).
NUMERICAL (exact unit pairs, central fan at 0, 1,000–2,000 Haar rotations — sampled, not bounds; e1eval.py / tball.py; q2_scan.out):
| family | r | E₁ | E₁/δ² |
|---|---|---|---|
| translated ball (Σ-sphere, constant width; admissible) | 0.31 / 0.32 / 1/3 | 0.025 / 0.097 / 0.216 | 250 / 243 / 194 |
| same, small δ (20,000 rotations) | 0.3025 / 0.305 / 0.31 | 0.0015 / 0.0063 / 0.0230 | 240 / 252 / 230 |
| fanwit NWC sets (contacts ∪ S(0, 1 − √r)): only contact–antipode unit pairs (one per contact) | 0.3–0.371 | single-chord level | — |
| crux3 E1exact Open4 adversaries | 0.3125 / 0.32 / 1/3 / 0.34 / 0.35 / 0.36 / 0.365 | 0.001–0.015 / 0.018–0.05 / 0.21 / 0.31 / 0.50 / 0.61 / 0.71 | 6–96 / 45–125 / 190 / 196 / 199 / 170 / 167 |
| open3b exact star X₀ (4,000-point grid) | 1/3 | 0.378 | 340 (continuous X₀ ≈ 0.405 → ≈ 364.5) |
| ub38 polar stars | 0.368 / 0.3689 / 0.372 | 0.787 / 0.745 / 0.794 | 170 / 157 / 153 |
| hybrid_rest (hbg_*) | 0.35–0.3689 | 0.34–0.62 | 100–175 |
| two partial Σ's, antipodal centres, compatible (q2probe.py, discretised) | 0.32 | 0.017–0.037 vs 0.062 for one full Σ (same discretisation) | — |
| Hopf field (ordered Lemma-M family; NOT admissible) | 0.305 / 0.31 | 0.709 / 1.32 | 28,000 / 13,000 |

## 3. CONJECTURE Q2 (the capacity inequality in scaling form) and what it would decide
Q2(C) on [3/10, 1/3]: every compact X ⊂ B̄(0, √r) with diam X ≤ 1 and 3/10 ≤ r ≤ 1/3 has E₁(X) ≤ C·(r − 3/10)².
- Q2(C) with C < 900 ⇒ E₁ < 1 on the whole range (δ ≤ 1/30) ⇒ PCF there ⇒ (L14 + FiniteMargin) Open3, and Open4/Open5 below 1/3.
- Status: no observed exceedance of C ≈ 364.5 among the tested admissible examples (the continuous star X₀ at r = 1/3 attains the
  rounded value 0.405 × 900); 364.5 is a numerical candidate, not a proved sharp constant. The (ordered) Hopf field exceeds 364.5δ²
  throughout the tested range 0.0005 ≤ δ ≤ 1/30, so Q2 is a statement about admissibility (Lemma G), not about Lemma M.
- A proof would need (i) the anisotropic Lemma C above (deterministic), (ii) (TL), (iii) a GLOBAL bound on the size of the capturable
  family at scales ≥ δ/μ, and (iv) a sharp per-patch capture bound; with crude constants for (iii)–(iv) the loss is ≈ 10³–10⁴ in C.
