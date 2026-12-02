# ub38 — the union bound UB(1) on 1/3 < r ≤ 3/8 (m ≥ 4): verdict, transport lemma, extremal structure

Labels: PROVED (proof here + reviewer), NUMERICAL (Monte Carlo over Haar rotations; values are estimates, ± ≈ 0.01 at 20,000
rotations). Notation (ub M1.md, open3b ROW.md): F(r) = {X ⊂ B̄(0, √r) compact, diam X ≤ 1}; closed cells C_k(Q) of the central
regular-simplex fan, Q Haar on O(4); E_T(X) = Σ_k P_Q(C_k(Q) holds x, y ∈ X with |x − y| ≥ T); UB_T(r): E_T < 1 on F(r).
Admissible sets with circumradius √r (any contact type, circumcentre moved to 0) lie in F(r). Open4/Open5 tops: m ≥ 4, r > 1/3.

## Short answer
1. UB(1) holds on every set built (no refutation) but has its LEAST room exactly in this range: best E₁ found rises from 0.27
   (r = 1/3, Open4) to 0.77 (Open4, r → 0.369) and 0.81–0.83 (Open5 / four contacts, r ≈ 0.372): room ×1.2–1.3, against ×2.5 at
   r = 1/3 (Open3's X₀, 0.40). NUMERICAL.
2. The extremal structure is explicit: **polar stars** — each contact with ALL its feasible partners on one side of the contact
   hyperplane H. It matches or beats every adversarial search (crux3, low5) and is saturated (greedy growth adds 0.003). NUMERICAL.
3. Contact geometry does not confine the problem: every X-free (cellwise) bound tested is > 1 — whole outer body 4.2, half-body
   Ω ∩ {x₄ ≥ 0} 1.39, body cut by four extra witness balls 2.75 — and per-contact one-sided star bounds alone use 85–96 % of the
   budget. A proof needs the same global capacity inequality as cap's M2 at 1/3, with less room. NUMERICAL.
4. Lemma T (PROVED, below): UB_T(r) ⇒ UB_1(r/T²) by homothety, and UB_1(r) ⇒ UB_1(r + δ) for some δ > 0 (compactness). So the
   bottom of the range is cap's problem: a proof of E_T < 1 on F(1/3) at T = 0.99 / 0.98 / 0.97 gives UB(1) for every contact
   type up to r = 0.3401 / 0.3470 / 0.3542.
5. Decision proposed: stop funding UB as a proof route at the top (r ≳ 0.345); there, the extremal UB sets are one-sided, and
   one-sided sets are split X-free by a contact-aligned "pole fan" (§4, lead for set-dependent rules).

## 1. Lemma T (homothety transport) — PROVED (fresh reviewers 2026-12-02 ≈23:15 UTC: Corollary O and the scaling identity correct, margin
form needed r′ ≥ r — fixed as below; ≈23:20 UTC on the fixed text: CORRECT)
**Lemma T.** Let 0 < T ≤ T′ ≤ 1 and r > 0. For X ∈ F(r T′²/T²) put λ = T/T′. Then λX ∈ F(r) and E_{T′}(X) = E_T(λX).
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

**Consequences.**
- UB(1) is never "lost at" a radius: {r : UB_1(r)} is an interval [0, r*) open at r*, and every explicit proof at one radius with
  margin T covers [r, r/T²] for free.
- Bottom of this range = cap's problem with a margin: E_T < 1 on F(1/3) gives UB(1) (every contact type, every X) for
  r ≤ (1/3)/T²: T = 0.999 → 0.33400, 0.99 → 0.34010, 0.98 → 0.34708, 0.97 → 0.35427. Without an explicit margin, UB_1 on F(1/3)
  still gives some δ > 0 (Corollary O).
- M1-T (E_{√0.999} ≤ 0.686 on F(0.301), ub) gives explicit margins T′ = √(0.999 r′/0.301) on F(r′) for 0.301 ≤ r′ < 0.30130.
- Converse direction (lower bounds for cap): sup_{F(1/3)} E_T ≥ sup_{F(1/(3T²))} E_1. With §2: E_T on F(1/3) reaches ≥ 0.40 at
  T = 0.990, ≥ 0.46 at 0.983, ≥ 0.67 at 0.962, ≥ 0.83 at 0.947 (NUMERICAL lower estimates, polar stars rescaled).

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
| X-free on the half-body Ω ∩ {x₄ ≥ 0} (contains every polar star) | 1.39 (lower estimate, 100 rotations) | < 1 |
| X-free on Ω ∩ four witness balls (a set defeating both pole fans, §4; short-edge 0.365) | 2.75 | < 1 |
| per-contact one-sided star sum Σ_a F_a⁺ (X-free; regular / short-edge) | 0.85 / 0.85 (0.36), 0.91 / 0.89 (0.365), 0.955 / 0.917 (0.369) | leaves ≤ 4–15 % for all non-contact structures |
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

## 5. What a UB proof on this range would need
- A global capacity inequality bounding the coupled star captures of four or five hubs plus every non-contact structure, sharp to
  20–30 % at r ≈ 0.365–0.372, with Haar capture probabilities known to the same accuracy (6-dimensional; certified box methods are
  out of reach at that accuracy, so the bounds must be analytic as in ub's Lemma K).
- Its r = 1/3 end is exactly cap's M2; Lemma T transfers any margin proved there into this range.

## Files (Borsuk/agents/ub38/)
anat38.py (E₁ split by contact cells / star pairs), percontact38.py (per-contact star captures), partreg38.py and geo38.py (contact
configurations, partner regions), polar38.py (sphere-only polar stars), onesided38.py / onesided38b.py (full one-sided polar stars,
four or five contacts), fplus38.py (X-free one-sided star bounds), grow38.py (greedy growth), twist38.py (contact-adapted family),
bodydiam38.py (diameters of ball/half-space bodies), efreed38.py / efreew38.py (X-free bounds on half-bodies and witness-cut bodies),
polefan38.py, dich38.py (pole fans); efree38.py and efreec38.py are superseded (sampling misses corners; cert4 too slow per cell).

