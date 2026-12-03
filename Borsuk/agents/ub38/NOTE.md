# ub38 — the union bound UB(1) on 1/3 < r ≤ 3/8 (m ≥ 4): verdict, transport lemma, extremal structure

Labels: PROVED (proof here + reviewer), NUMERICAL (Monte Carlo over Haar rotations; values are estimates, ± ≈ 0.01 at 20,000
rotations). Notation (ub M1.md, open3b ROW.md): F(r) = {X ⊂ B̄(0, √r) compact, diam X ≤ 1}; closed cells C_k(Q) of the central
regular-simplex fan, Q Haar on O(4); E_T(X) = Σ_k P_Q(C_k(Q) holds x, y ∈ X with |x − y| ≥ T); UB_T(r): E_T < 1 on F(r).
Admissible sets with circumradius √r (any contact type, circumcentre moved to 0) lie in F(r). Open4/Open5 tops: m ≥ 4, r > 1/3.

## Short answer
1. UB(1) holds on every set built (no refutation) but has its LEAST room exactly in this range: best E₁ found rises from 0.27
   (r = 1/3, Open4) to 0.79 (Open4, r → 0.369) and 0.81–0.82 (Open5 / four contacts, r ≈ 0.372): room ×1.2–1.3, against ×2.5 at
   r = 1/3 (Open3's X₀, 0.40). NUMERICAL.
2. The extremal structure is explicit: **polar stars** — each contact with ALL its feasible partners on one side of the contact
   hyperplane H. It matches or beats every adversarial search (crux3, low5) and is saturated (greedy growth adds 0.003). NUMERICAL.
3. Contact geometry does not confine the problem: every X-free (cellwise) bound tested is > 1 — whole outer body 4.2, half-body
   Ω ∩ {x₄ ≥ 0} 1.33–1.67, body cut by four extra witness balls 2.75 — and per-contact one-sided star bounds alone use 85–96 % of the
   budget. A proof needs the same global capacity inequality as cap's M2 at 1/3, with less room. NUMERICAL.
4. Lemma T (PROVED, below): UB_T(r) ⇒ UB_1(r/T²) by homothety, and UB_1(r) ⇒ UB_1(r + δ) for some δ > 0 (compactness). So the
   bottom of the range is the margin version of cap's problem: E_T < 1 on F(1/3) (or on the centred family G(1/3)) at
   T = 0.99 / 0.98 / 0.97 gives UB(1) for every contact type up to r = 0.3401 / 0.3470 / 0.3542.
5. Decision proposed: park plain UB as a proof route at the top (r ≳ 0.345). The extremal UB sets are one-sided and are split X-free
   by a contact-aligned "pole fan" (§4); sets that defeat the pole fans (and T4) have E₁ ≤ 0.45–0.59 found, so a hybrid "pole fans
   first, union bound on the rest" has room ×1.7–2.2, as at r = 1/3 (§4, numerical). Reopen trigger: cap's capacity inequality.

## 1. Lemma T (homothety transport) — PROVED (fresh reviewers 2026-12-02 ≈23:12 UTC: Corollary O and the scaling identity correct, margin
form needed r′ ≥ r — fixed as below; ≈23:14 UTC on the fixed text: CORRECT)
**Lemma T.** Let 0 < T ≤ T′ ≤ 1 and r > 0 (all radii below are positive). For X ∈ F(r T′²/T²) put λ = T/T′. Then λX ∈ F(r) and E_{T′}(X) = E_T(λX).
Hence UB_T(r) ⇒ UB_{T′}(r T′²/T²); in particular UB_T(r) ⇒ UB_1(r/T²). With an explicit bound: if E_T ≤ c on F(r), then every
X ∈ F(r′) has E_{T′}(X) ≤ c with T′ = T √(r′/r) ∈ [T, 1) for r ≤ r′ < r/T², and with T′ = T for r′ ≤ r (F(r′) ⊂ F(r)).
*Proof.* λX ⊂ B̄(0, λ √(r T′²/T²)) = B̄(0, √r) and diam λX = λ diam X ≤ λ ≤ 1, so λX ∈ F(r). Each C_k(Q) is a cone with apex 0,
so x ∈ C_k(Q) ⟺ λx ∈ C_k(Q); and |x − y| ≥ T′ ⟺ |λx − λy| ≥ T. So for every Q and k the cell C_k(Q) holds a pair of X at
distance ≥ T′ iff it holds a pair of λX at distance ≥ T: the bad rotation sets coincide and E_{T′}(X) = E_T(λX). The margin form
is the same identity with λ = √(r/r′) ≤ 1 (r′ ≥ r) and T′ = T/λ. ∎

**Corollary O (upward openness).** If UB_1(r) holds, then UB_{T₀}(r) holds for some T₀ < 1, hence UB_1(r/T₀²) with r/T₀² > r.
*Proof.* F(r) is compact in the Hausdorff metric (Blaschke selection; the ball and diam ≤ 1 are closed conditions). For fixed T,
X ↦ E_T(X) is upper semicontinuous on F(r) (open3b ROW.md (F3): if X_n → X, every limit of bad pairs of X_n in a closed cell is a
bad pair of X in that cell, so limsup B_T(X_n) ⊂ B_T(X), and reverse Fatou gives limsup E_T(X_n) ≤ E_T(X)); and E_T(X) ↓ E_1(X) as
T ↑ 1 (a rotation bad for all T < 1 has, by compactness of X², a pair at distance ≥ 1 in one closed cell). For each X ∈ F(r) pick
T_X < 1 with E_{T_X}(X) < 1; the sets N_X = {Y ∈ F(r) : E_{T_X}(Y) < 1} are open and cover F(r); take finitely many and
T₀ = max T_{X_i}; E_T is nonincreasing in T, so E_{T₀} < 1 on F(r). Lemma T finishes. ∎

**Centred version (same proof).** Let G(r) = {X compact : the smallest enclosing ball of X is B̄(0, √r), diam X ≤ 1} (admissible sets
of the rows, with diameter ≤ 1 instead of = 1; G(r) is Hausdorff-compact since circumcentre and circumradius are continuous). Scaling
maps smallest balls to smallest balls, so for X ∈ G(r T′²/T²) we get λX ∈ G(r) and E_{T′}(X) = E_T(λX): UB_T(G(r)) ⇒ UB_{T′}(G(r T′²/T²))
for T ≤ T′ ≤ 1, and E_T ≤ c on G(r) gives E_{T′} ≤ c on G(r′) with T′ = T√(r′/r) for every r′ ∈ [r, r/T²). The G(r) are not nested,
so Corollary O reads: UB_1(G(r)) ⇒ UB_{T₀}(G(r)) (compactness, as above; any T₀ if G(r) is empty) ⇒ UB_1(G(r′)) for all
r′ ∈ [r, r/T₀²). (Reviewer ≈00:00 UTC, 2026-12-03: CORRECT WITH MINOR FIXES — r > 0, empty family, at most five parts — applied.) The F-version is
stronger: off-centre sets have larger E₁ (crux3: shifting the apex by 0.1 raises E₁ from 0.715 to 0.750 at r = 0.368 and from 0.21 to
0.41 at r = 1/3), so cap's M2 transfers into this range already in its centred form G(1/3).

**Consequences.**
- UB(1) is never "lost at" a radius: {r : UB_1(r)} is an interval [0, r*) open at r*, and every explicit proof at one radius with
  margin T covers [r, r/T²] for free.
- Bottom of this range = cap's problem with a margin: E_T < 1 on F(1/3) gives UB(1) (every contact type, every X) for
  r ≤ (1/3)/T²: T = 0.999 → 0.33400, 0.99 → 0.34010, 0.98 → 0.34708, 0.97 → 0.35427. Without an explicit margin, UB_1 on F(1/3)
  still gives some δ > 0 (Corollary O).
- M1-T (E_{√0.999} ≤ 0.686 on F(0.301), ub) gives explicit margins T′ = √(0.999 r′/0.301) on F(r′) for 0.301 ≤ r′ < 0.30130.
- Converse direction (lower bounds for cap): sup_{F(1/3)} E_T ≥ sup_{F(1/(3T²))} E_1. With §2: E_T on F(1/3) reaches ≥ 0.40 at
  T = 0.990, ≥ 0.48 at 0.983, ≥ 0.69 at 0.962, ≥ 0.81 at 0.947 (NUMERICAL lower estimates, polar stars rescaled). Read with
  Lemma T: a margin T at 1/3 is the same problem as UB(1) on (1/3, (1/3)/T²], not an easier one.

## 2. Extremal structure: polar stars — NUMERICAL
Construction (onesided38b.py). Four contacts p_a spanning the hyperplane H = n^⊥ (regular tetrahedron, or the short-edge vertex of
crux3 m4_structure §C); X = {p_a} ∪ Y_1 ∪ … ∪ Y_4 with Y_a = all sampled feasible partners p_a + u (|u| = 1, |p_a + u| ≤ √r,
|p_a + u − p_b| ≤ 1 for all b) on ONE side ⟨y, n⟩ ≥ 0, trimmed greedily to diameter ≤ 1 (almost nothing is removed: at r = 0.372 the
four whole one-sided partner regions are already mutually ≤ 1 apart). Admissible: contacts on the sphere with positive weights,
diam = 1; for r > 1/3 a four-contact set has no three-contact representation, so these are Open4 sets for r < 0.369.
| configuration | r | partners kept | E₁ (20,000 rotations) | per-star captures | P(good fan) |
|---|---|---|---|---|---|
| regular | 1/3 | 2,551 | 0.27 (4,000 rot.) | 0.07 each | 0.75 |
| regular | 0.34 | 2,470 | 0.40 (4,000 rot.) | 0.10–0.12 | 0.64 |
| regular | 0.345 | 1,946 | 0.479 | 0.13 | 0.59 |
| regular | 0.36 | 1,575 | 0.694 | 0.19 | 0.45 |
| regular | 0.368 | 1,321 | 0.780 | 0.22 | 0.40 |
| regular | 0.3689 | 1,292 | **0.789** | 0.22–0.23 | 0.39 |
| short-edge vertex | 0.368 | 1,320 | 0.766 | 0.19–0.23 | 0.40 |
| regular (four contacts; T4 covers it) | 0.372 | 1,214 | 0.816 | 0.23–0.24 | 0.38 |
| Open5: regular four + light fifth contact λ₅ = 0.02 at the pole on the partner side | 0.372 | 1,122 | **0.805** | 0.22–0.23, fifth 0 | 0.39 |
| same, λ₅ = 0.08 | 0.372 | 769 | 0.74 (3,000 rot.) | 0.20, fifth 0 | 0.43 |
Previous best (fresh samples): crux3 0.573 (regular 0.36), 0.715 (short-edge 0.368), 0.35 (0.345); low5 0.806 (Open5, 0.372).
- Why one side: sphere partners on opposite sides of H are up to 1.13 apart (same contact) and 1.21 apart (different contacts),
  while the one-sided partner regions of all four contacts are mutually within 1.009 (regular r = 0.368; ≤ 0.998 at r = 0.372):
  a diameter-1 set keeps essentially one side (partreg38.py, onesided38.py).
- Anatomy of all previous worst sets agrees (anat38.py, percontact38.py, 10,000 rotations): bad cells without a contact carry
  0.2–4 % of E₁; E₁ ≈ Σ_a (star capture of contact a) minus cell sharing; each star 0.18–0.26. A light fifth contact keeps no partners
  (its partners conflict with the one-sided ones), so Open5 at the top behaves like four polar stars.
- Saturation (grow38.py, prediction "adds ≤ 0.05" HELD): greedy growth by interior and sphere partners of any point raises the polar
  set at r = 0.368 from 0.7625 to 0.7658 and runs out of feasible candidates after 14 rounds.

## 3. Barriers for proofs by local or X-free bounds — NUMERICAL
| bound (regular four contacts, r = 0.368 unless stated) | value | needed |
|---|---|---|
| X-free: E_Q #{k : diam(C_k ∩ Ω) ≥ 1}, Ω = B̄(0,√r) ∩ ⋂ B̄(p_a,1) | 4.2 (crux3: 3.1–4.7 on 1/3–0.365) | < 1 |
| X-free on the half-body Ω ∩ {x₄ ≥ 0} (contains every polar star) | 1.33 (regular 0.368), 1.67 (short-edge 0.365); lower estimates, 200 rotations | < 1 |
| X-free on Ω ∩ four witness balls (a set defeating both pole fans, §4; short-edge 0.365) | 2.75 | < 1 |
| per-contact one-sided star sum Σ_a F_a⁺ (X-free bound for contact stars that keep one side; regular / short-edge) | 0.85 / 0.85 (0.36), 0.91 / 0.89 (0.365), 0.955 / 0.917 (0.369) | already 85–96 % of the budget before any non-contact structure |
| two-sided Σ_a F_a (crux3's rigorous per-contact bound) | 1.44–1.61 (0.36–0.369) | < 1 |
| contact-adapted twist family (v₀ = ±n, Haar twist on H) | 0.27–0.33 on one-sided sets but 0.65 on crux3's two-sided reg036 set (Haar 0.57) | uniformly < Haar |
Reading: contact confinement removes one side, not the capacity problem; the coupling between different hubs (diam X ≤ 1) carries
the factor 1.4–5 between these bounds and the true maximum, as at r = 1/3 (ub MACHINERY §3).

## 4. Lead for set-dependent rules (for crux3 / the orchestrator) — NUMERICAL
Pole fan: v₀ = n (normal of H) and the four other axes v_a = −n/4 + (√15/4) t_a with t_a the regular tetrahedron Procrustes-aligned
to the contact directions (polefan38.py, cell diameters by stratum sampling + SLSQP, bodydiam38.py).
- On Ω ∩ {x₄ ≥ −β}: all five cells < 1 for β ≤ 0.4 at r = 0.365 (short-edge: north cell 0.997, lower cells ≤ 0.962; regular: 0.985 /
  0.950; numerical lower estimates of the diameters — the north cell is within 0.3 % of 1 at the short-edge vertex); lower cells 1.013–1.026 at β = 0.5, 1.085 on the whole body. So every Open4 set at these configurations with no point below
  x₄ = −0.4 (or, mirrored, above 0.4) is split X-free by one pole fan; this includes all polar stars.
- The whole-body failure pairs are (point near the south pole, point above a contact at x₄ ≈ 0.37) — distance 1.085.
- Both pole fans (±n, aligned) fail on one diameter-1 set: dich38.py finds a, b (in one lower cell of the +n fan, |a − b| ≥ 1) and c, d
  (mirror) with all cross distances² ≤ 1 − 0.15 (short-edge 0.365). A complete rule needs a third member (T4 or a twist).
- Hybrid lead (UB on what the contacts-only rules leave; hybrid38.py, witness38.py, dich38b.py, grow38L.py = greedy + large-
  neighbourhood search, fresh 10,000-rotation E₁, short-edge vertex r = 0.365): unrestricted LNS 0.714 (polar stars 0.73); sets that
  defeat both pole fans (8 witness tuples): 0.30–0.59; sets that also defeat T4 (one tuple, case B): 0.45. Prediction "≤ 0.6 ⇒
  recommend the hybrid" HELD narrowly. So "pole fans (+ T4) first, Haar union bound on the rest" needs a capacity inequality with room
  ×1.7–2.2 at the top — comparable to r = 1/3 — instead of ×1.25. Still unproved (same missing global lemma).
- Three rules are not enough on their own: one diameter-1 set (7 points, slack 0.073) defeats pole fan +n, pole fan −n and T4 (cap pair
  at x₄ = C = −7/32) at the short-edge vertex r = 0.365 (dich38b.py, prediction "blocked" HELD).

## 5. What a UB proof on this range would need
- A global capacity inequality bounding the coupled star captures of four or five hubs plus every non-contact structure, sharp to
  20–30 % at r ≈ 0.365–0.372, with Haar capture probabilities known to the same accuracy (6-dimensional; certified box methods are
  out of reach at that accuracy, so the bounds must be analytic as in ub's Lemma K).
- Its r = 1/3 end is exactly cap's M2; Lemma T transfers any margin proved there into this range.

## 6. The unifying target over the whole Jung range — PROVED reduction + NUMERICAL profile
- Every set of diameter 1 in ℝ⁴ has circumradius ≤ √0.4 (Jung), so (closure, circumcentre at 0) it lies in G(r) for one r ≤ 0.4 ⊂ F(0.4).
  Hence **UB_1 on F(0.4) ⇒ Borsuk(4)** (the closed-cell traces, ties to the least index, give at most five parts of diameter < 1,
  restricted to the original set), and also UB_1(G(r)) for all r ∈ [3/10, 2/5] ⇒ Borsuk(4); with Corollary O (compactness of
  F(0.4)) even with one uniform margin T₀ < 1 for all finite sets (the input of Lean's FiniteMargin). No contact case analysis is
  needed for these implications.
- Profile of the best E₁ found (polar stars unless noted): 0.27 (r = 1/3, Open4) and 0.40 (Open3's X₀) → 0.48 (0.345) → 0.69 (0.36)
  → 0.79 (0.3689) → 0.82 (0.372, four contacts) → 0.74 (0.374, light fifth contact λ₅ = 0.05) → 0.58 (0.378, λ₅ = 0.1) → 0.24
  (0.39, regular simplex shape) — above 3/8 a heavy fifth contact destroys the one-sided partner regions (onesided38b.py
  reg5:λ). low5 measured E ≤ 0.73 at 0.375–0.3795 on its adversaries.
- So the binding case of the unifying UB target is r ≈ 0.365–0.375 (polar stars, E₁ ≈ 0.8: room ×1.25), not the r = 1/3 crux
  (×2.5). A capacity inequality that does not beat polar stars at r ≈ 0.37 cannot give UB(1) on the needed rows.

## Files (Borsuk/agents/ub38/)
anat38.py (E₁ split by contact cells / star pairs), percontact38.py (per-contact star captures), partreg38.py and geo38.py (contact
configurations, partner regions), polar38.py (sphere-only polar stars), onesided38.py / onesided38b.py (full one-sided polar stars,
four or five contacts), fplus38.py (X-free one-sided star bounds), grow38.py (greedy growth), twist38.py (contact-adapted family),
bodydiam38.py (diameters of ball/half-space bodies), efreed38.py / efreew38.py (X-free bounds on half-bodies and witness-cut bodies),
polefan38.py, dich38.py, dich38b.py, witness38.py, hybrid38.py, grow38L.py (pole fans, T4, hybrid), export38.py and sets/ (polar-star
sets as JSON for crux3's measureE.py: polar_reg_0.3689 E₁ 0.784, polar_short_0.368 0.784, polar_reg5-0.02_0.372 0.800 there);
efree38.py and efreec38.py are superseded (sampling misses corners; cert4 too slow per cell).

