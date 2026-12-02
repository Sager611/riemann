WORKING
2026-12-02 18:44 UTC (date -u)
Node: Open4 (m = 4, r ∈ [0.3, 0.369)). Scope (reviews 2026-12-02_0420, _0820): X-dependent, non-equivariant rules; test against exact
compatible (diameter-1) adversaries; compact/uniform-margin bridge for every finite-only result; prediction + stop trigger first.
crux4 := regular contacts q_i = ⅓(±1,±1,±1) (even), r = 1/3, Ω₄ = B̄(0,1/√3) ∩ ⋂B̄(q_i,1) ∩ {x4 ≤ ½}; admissible X: X ⊂ Ω₄, diam ≤ 1, q_i ∈ X.

CLAIMS (margin η on X: all monochromatic distances < 1 − η; reviews ≈10:40 and ≈12:10 UTC, fixes applied)
- PROVED (Lean; reviewer: a faithful stronger sufficient target, not an equivalent; rc 0, axioms propext/Classical.choice/Quot.sound; defs identical to lean6/Route6.lean): lean/FiniteMargin.lean —
  Open3 ⟸ Open3Fin η, Open4 r₄ ⟸ Open4Fin r₄ η, Open5 r₅ ⟸ Open5Fin r₅ η (η > 0): the compact obligations follow from FINITE
  statements (finite F, diam ≤ 1, same min ball/contact conditions, a 5-colouring with margin η). Notes lean/FINITE_MARGIN.md.
- PROVED (reviewer ≈10:40 UTC: CORRECT): (i) band fact — every pair of Ω₄ at distance ≤ 1 lies in the admissible set {q₁..q₄, x, y},
  so a FIXED rule c : Ω₄ → {1..5} has margin η on all admissible sets ⟺ no monochromatic pair at distance in [1 − η, 1]; (ii) UM
  bridge (finite margin ⟹ compact splits; also in Lean above); (iii) L11 Lemma Q4 (CORRECT WITH MINOR FIXES, applied).
- CERTIFIED (exact rationals; kissat + drat-trim VERIFIED; independent re-check):
  C1 every T_d-equivariant closed 5-cover of Ω₄ has a part of diameter ≥ 1.009 (relaxed covers; NOT a barrier for band rules);
  K6 an admissible crux4 set (4 contacts + 30 points, unit graph = 15 disjoint pairs) whose sign-class quotients (26 and 60 closed
     classes) contain K6 ⇒ X-dependent colourings of FIXED classes fail (Lemmas SQ, SQ′ false; reviewer: valid);
  B95 1,200 exact points of Ω₄ whose band graph [0.94999, 1] is not 5-colourable ⇒ no fixed rule splits all admissible crux4 sets
     with margin ≥ 5.001 % (cert4.py + cert4_check.py).
- NUMERICAL (CEGAR on ≈ 42k samples; UNSAT is exact-able):
  fixed rules at crux4: band UNSAT at 0.97 (⇒ margin < 3 %; certificate running), 0.99 undecided (8k points, fails → 23);
  the barrier lives at the circumsphere: sphere-only band UNSAT at 0.97 (114.3°); finite spherical Y with diam 1 through the regular
     contacts (no centred equilateral unit triangle) are Open4 sets at r = 1/3 with diametral angle 120° — sph's open window — and
     fixed rules fail near them (certificate running; near-spherical, points within 10⁻⁷ of the sphere);
  elsewhere in Open4: short-edge vertex r = 0.36 (just below T4) band UNSAT at 0.95 and 0.97; regular r = 0.32 UNSAT at 0.95 ⇒
     fixed rules have < 3–5 % room across the band;
  one-anchor X-dependence (a = topmost point, fixed rule on Ω₄ ∩ B̄(a,1) ∩ {x4 ≤ a4}; equivalence proved for feasible anchors):
     a = top centre UNSAT at 0.95 and 0.97 ⇒ margin < 5 %; anchors with a4 ≤ 0.3 COL ⇒ hard admissible sets reach the top cap;
  full X-dependence (UM): near-complete crux4 bodies (≈ 34k points) 5-colourable at 0.95–0.995; diameter-constrained CEGAR STALLs at
     0.99 (5/5) ⇒ UM plausible with margin ≥ 1 % (weak: greedy adversaries);
  relaxed covers (diameter form): β₅(Ω₄) ≥ 0.985 (32,938 samples; certificate running).
  Anatomy: band obstructions are global (CaDiCaL cores 1,200 → 1,144) with more over-unit pairs than band edges; moving them to an
  admissible set fails at 0.95 (repair.py).

ORCHESTRATOR (review 1617, START 2): Open4 needs a set-dependent, symmetry-breaking rule tested against exact admissible adversaries
over the whole row 0.3 ≤ r < 0.369 incl. degenerations; shared target with low5: which contact shapes disappear for each PROVED margin
(conditional SNAP coverage does not count). RULE UNDER TEST (2026-12-02 16:31 UTC): CF0₄ — central simplex fan at the circumcentre with a
set-dependent rotation Q ∈ O(4) (breaks the tetrahedral symmetry; the low-regime cone rule made set-dependent); proof route UB₄(T):
E_Q[#cells containing a pair at distance ≥ T] < 1 for every admissible X (open3b's Lemma UB, any Open4 configuration). Tool ub4.py
(Haar sample of rotations; greedy admissible adversary blocking the most good rotations).
PREDICTIONS (before compute): (U1) UB₄(0.999): adversaries keep E < 1 for r ≤ 1/3 (regular 0.30, 0.32, crux4, near-degenerate,
pyramid λ₄ = 0.04) but reach E ≥ 1 at the short-edge vertex r = 0.365 (circumsphere unit chord 111.6°, single-pair blocking
probability ≈ 3 % vs 0.33 % at 120°); (U2) CF0₄ at 0.95 survives (some rotation good) at r = 0.365. STOP: measured — 1,500 greedy
steps per run or all sampled rotations blocked (then a 100,000-rotation re-check and an exact attempt).
FOR AGENT ub (orchestrator 2026-12-02 18:44 UTC: ub owns the general UB lemma; crux3 posts Open4 adversaries): EXACT Open4 adversaries with
measured E are in Borsuk/agents/crux3/ub_exact/ (README.md: format, configurations, E(0.95/0.99/0.999/1)). Largest: short-edge vertex
r = 0.365 (R2 = 73/200), 168 exact points, E(0.999) = 0.671, E(0.99) = 0.726 (20,000 Haar rotations, seed 12345); r = 0.368: 0.607;
r = 0.36: 0.628 (regular 0.536); r = 1/3 incl. degenerations ≈ 0.21; r = 0.32: 0.025. None has exact unit pairs (E(1) = 0).
Certified far-graph obstructions (cert/um_*.json) are also exact Open4 sets (E(0.999) ≤ 0.146).
NEXT (stated before compute; row-specific falsification for ub's M3): sphere-only candidate pools (pairs on S(0,R) have the smallest
angle per distance, hence block most) at the short-edge vertex r = 0.36/0.365/0.368 and regular r = 0.36, T = 0.999. PREDICTION:
E(0.999) rises above 0.8 but stays < 1 (UB₄ survives in the Open4 row). STOP: measured stalls (10).
RESULT (2026-12-02 18:52 UTC): sphere-only pools give E(0.999) = 0.525–0.674 (prediction "above 0.8" FAILED; the diameter constraint kills sphere
candidates fast: alive pool 556–6,299). NEXT (stated before compute): large-neighbourhood search (ub4.py LNS: drop the 20 % least
useful points, regrow; 8 rounds) at the short-edge vertex r = 0.365 (2 seeds), 0.368, 0.36. PREDICTION: max E(0.999) ≤ 0.85.
STOP: 8 rounds measured.
UB₄ / CF0₄ ACROSS THE ROW (2026-12-02 18:37 UTC; ub4.py greedy admissible adversaries, 4,000 Haar rotations; numerical): max E(0.999) found —
regular r = 0.30: 0 (no same-cone pair ≥ 0.999 found); regular 0.32: 0.047; crux4 (1/3): 0.247; near-degenerate (1/3, λ₄ ≈ 0.01): 0.256;
pyramid λ₄ = 0.04 (1/3): 0.258; short-edge vertex r = 0.36: 0.656, 0.365: 0.721, 0.368: 0.646. CF0₄ at 0.95: P_good stays ≈ 0.10–0.12 at
r = 0.365/0.368 (E(0.95) ≈ 1.8). Prediction U1 (E ≥ 1 at 0.365) FAILED; U2 (CF0₄ at 0.95 survives) HELD. Reading: UB₄(0.999) has room
×4 for r ≤ 1/3 (degenerations included) but only ×1.4 at the upper endpoint (short-edge vertex). For r > 1/3 no weight can tend to 0
(a centred triangle with circumradius R > 1/√3 has a side > 1), so the row's degenerations live in [0.3, 1/3].
NEXT (stated before compute): U3 — strengthened adversaries (NCAND 4,000, 60 targeted, 10 stalls allowed, 3,000 steps) at the
short-edge vertex r = 0.36/0.365/0.368 and the regular shape r = 0.36. PREDICTION: E_max(0.999) ∈ [0.75, 1.0) at the short-edge vertex
(UB₄ survives with room < ×1.3), < 0.6 at the regular shape. STOP: measured stalls.
CF0₄ / UB₄ ON THE CERTIFIED EXACT ADVERSARIES (2026-12-02 16:37 UTC; evalcf.py: best central fan by 2×2,000 rotations + Nelder–Mead; E, P_good on
20,000 Haar rotations; numerical):
| certified set (configuration, points, certified T*) | best central fan | E(0.95) | E(0.99) | E(0.999) | P_good(0.95) |
|---|---|---|---|---|---|
| crux4, 168, ≥ 0.875 | 0.8751 | 0.93 | 0.13 | 0.054 | 0.45 |
| near-degenerate (family), 154, ≥ 0.8869 | 0.8870 | 1.34 | 0.16 | 0.076 | 0.30 |
| near-degenerate, 385, ≥ 0.9029 | 0.9030 | 2.13 | 0.28 | 0.104 | 0.11 |
| type-3 crux (Open3 by-product), 418, ≥ 0.9044 | 0.9060 | 2.14 | 0.31 | 0.116 | 0.11 |
| crux4, 886, ≥ 0.9006 | 0.9240 | 2.48 | 0.40 | 0.140 | 0.069 |
| near-degenerate, 1,206, ≥ 0.9094 | 0.9216 | 2.77 | 0.44 | 0.146 | 0.023 |
Reading: CF0₄ at 0.95 survives every certified adversary (best fan ≤ 0.924); the union bound UB₄ fails at T = 0.95 (E > 1) but has
large room at T = 0.999 (E ≤ 0.146), like open3b's type-3 numbers. New certificates (2026-12-02 16:37 UTC): near-degenerate 1,206 points at
9094/10000 and crux4 886 points at 9006/10000 (cert4u + cert4u_check VERIFIED) ⇒ Open4Fin(r₄, η) false for η > 0.0906.
ORCHESTRATOR (review 1218): only a quantitative margin valid over the FULL Open4 parameter space (degenerations, endpoints) counts;
isolated configurations count only if they decide a threshold stated in advance. Upper bounds on a uniform margin are decided by ONE
configuration in the regime; lower bounds need the whole space. THRESHOLDS STATED IN ADVANCE (2026-12-02 12:30 UTC):
- Θ1 (fixed rules, uniform): is the uniform margin of per-configuration fixed rules over Open4 < 2.5 %? Decide by transporting crux's
  certified type-3 band obstruction (2,203 exact points, band [0.9799, 1]) into an exact NEAR-DEGENERATE Open4 configuration (r = 1/3,
  crux triangle tilted by δ, fourth contact next to a vertex, all weights > 0), points shrunk by 1 − κ. PREDICTION: YES (margin < 2.03 %).
  2026-12-02 13:55 UTC: first run (no symmetry breaking) killed after 75 min measured (DRAT 3.6 GB) — crux's refutation of the same graph took
  16 min WITH 5-clique symmetry breaking; restarted with it (transport_T2).
  Run (transport.py): δ = 10⁻⁴°, ε = 10⁻²°, κ = 1/1000 ⇒ exact weights (0.3234, 0.3333, 0.3333, 0.0099) — the weight → 0 degeneration;
  exact checks passed locally (contacts on the sphere, pairwise ≤ 1, points strictly inside and within 1 of all four contacts);
  band [0.9789, 1] (T′ ≤ 0.9799(1 − κ)) → kissat + drat-trim on AWS. A YES gives margin < 2.11 % (still decides Θ1 at 2.5 %).
- Θ2 (any rules, Open4Fin): does Open4Fin(0.369, η) fail for η = 15 %, i.e. is there a finite Open4-regime set whose far graph at
  t = 0.85 is not 5-colourable? Decide by an exact six-point clique (pairwise ≥ 0.85, diameter ≤ 1) plus contacts. PREDICTION: YES.
  RESULT (clique6.py, numerical): six-point cliques reach only t = √(2/3) ≈ 0.8165 (two orthogonal unit triangles) ⇒ cliques cannot
  decide Θ2. Second attempt (stated before compute): far graph of the greedy near-complete crux4 bodies (≈ 34k points, admissible,
  constant-width-like; Theorem SR makes such bodies the natural worst case) at t = 0.85 — PREDICTION UNSAT (decides Θ2: YES), and
  t = 0.88, 0.90 recorded (0.90 decides Θ3).
  RESULT (2026-12-02 12:54 UTC): near-complete crux4 bodies are 5-colourable at t = 0.85 (s1) and 0.90 (s3): no decision; even a ROTATED SIMPLEX
  FAN from the centre gives max monochromatic distance 0.834–0.848 on them (best of 3,000 rotations; median 0.92–0.93; fanY.py) —
  random near-complete sets have ≥ 15 % margin, unlike fixed rules (< 3 %). Third attempt (stated before compute): adversarial
  diameter-constrained CEGAR (cex4 dcegar.py, X-dependent re-colouring) at crux4, t = 0.85/0.88/0.90, and at the near-degenerate
  configuration of Θ1, t = 0.85/0.90. PREDICTION: STALL everywhere (Θ2, Θ3 undecided; evidence T* < 0.85 at these configurations).
  RESULT (2026-12-02 13:00 UTC, numerical, exact certificate next): dcegar UNSAT at t = 0.85 at crux4 (238 points, max distance ≤ 1 − 4·10⁻¹³) and
  at the near-degenerate configuration (160 points); STALL at 0.88 and 0.90 ⇒ Θ2 YES pending the exact certificate (cert4u.py: exact
  contacts, all pairwise distances ≤ 1, only the contacts on the sphere, far graph at T′ = 0.85 − 10⁻⁶ refuted by kissat + drat-trim).
  Next (stated before compute): push the uniform X-dependent bound — dcegar at t = 0.86, 0.87 (crux4, near-degenerate) and t = 0.88
  at the endpoint-side configurations regular r = 0.30 and short-edge r = 0.36. PREDICTION: UNSAT at 0.86 somewhere, nothing at 0.88.
  CERTIFIED (2026-12-02 13:03 UTC; cert4u.py + independent cert4u_check.py, kissat + drat-trim VERIFIED twice): 238 exact points at crux4 and 160 at
  the near-degenerate configuration (weights 0.323/0.333/0.333/0.0099), each a finite Open4-regime set (R² = 1/3, only the contacts
  on the sphere, diam ≤ 1) with far graph at 0.849999 not 5-colourable ⇒ Θ2 DECIDED: Open4Fin(r₄, η) fails for η > 0.150001 (r₄ > 1/3).
  CERTIFIED (2026-12-02 13:05 UTC): near-degenerate configuration, 312 exact points, far graph at 0.859999 not 5-colourable (both checks VERIFIED)
  ⇒ Open4Fin(r₄, η) fails for η > 0.140001: UNIFORM MARGIN CEILING 14 % for any proof of Open4 via uniform margins.
  CERTIFIED (2026-12-02 13:15 UTC): lift.py (vertex core + maximise the minimum far-edge length keeping diam ≤ 1, L-BFGS penalty bisection) pushes
  the crux4 set to 168 points with far graph at 875/1000 not 5-colourable (cert4u + cert4u_check VERIFIED) ⇒ CEILING 12.5 %
  (Open4Fin(r₄, η) false for η > 0.125). Next (before compute): grow-and-lift — lift the near-degenerate 0.86/0.87 sets, reseed dcegar
  with lifted sets at t = 0.88–0.90, lift again. PREDICTION: ceiling ≤ 11 % (t ≥ 0.89) at the near-degenerate configuration; Θ3
  (t = 0.90) 50/50. STOP: only on measured stalls (two grow-and-lift rounds without a gain ≥ 0.002).
  CERTIFIED (2026-12-02 13:30 UTC; reviewer ≈13:35 UTC: ceiling logic CORRECT, "persistence to the degeneration" needed a family — now done):
  near-degenerate set lifted with slack σ = 1.2·10⁻⁴ (all point–contact distances ≤ 1 − σ, every far edge at a contact ≥ T + σ;
  contact–contact pairs not used), 154 points, far graph at 8869/10000 not 5-colourable (cert4u family mode + cert4u_check VERIFIED).
  Family lemma (triangle inequality; chord ≤ R·angle): for EVERY configuration q₁₋₃ = crux triangle tilted by δ, q₄ = p₁ tilted by ε,
  with 0 < δ ≤ 10⁻⁴°, 4.2δ < ε ≤ 10⁻²° (weights > 0, contacts pairwise ≤ 1, contact moves ≤ R·10⁻²° = 1.008·10⁻⁴ < σ), the same points
  with these contacts are an Open4-regime set whose far graph at 0.8869 contains the refuted graph. ⇒ CEILING 11.31 % along a family
  reaching the three-contact degeneration (two distinct limits: δ/ε → 0 gives λ₄ → 0 even at fixed ε; ε → 0 gives q₄ → q₁).
  Reviewer (2026-12-02 14:19 UTC): family lemma CORRECT WITH MINOR FIXES (1.0077·10⁻⁴ is a rounded upper bound; the two limits are distinct) — applied.
  numerical (2026-12-02 13:11 UTC): near-degenerate UNSAT at 0.87 (1,283 points; exact certificate running on AWS); r = 0.30 regular and the
  ball-seeded runs at 0.88/0.90 still growing (N ≈ 2,000–2,550).
  numerical: near-degenerate UNSAT at 0.86 (certified above); crux4 STALL at 0.86, 0.87; r = 0.36 STALL at 0.88. Next (before
  compute): ball-seeded dcegar (contacts + points of S(0,½) inside the contact balls — cex4's growing seed type) at crux4 and the
  near-degenerate configuration, t = 0.88, 0.90. PREDICTION: UNSAT at 0.88 at the near-degenerate one (type-3-like), STALL at 0.90.
- Θ3: the same for η = 10 % (t = 0.90). DECIDED YES (2026-12-02 13:33 UTC; prediction "not decided" FAILED): grow-and-lift (growlift.py: dcegar
  seeded with the lifted set UNSAT at 0.8935, 541 points; lifted to 0.90297, 385 points) — CERTIFIED (cert4u + cert4u_check, kissat +
  drat-trim VERIFIED): 385 exact points at the near-degenerate configuration, far graph at 9029/10000 not 5-colourable ⇒ Open4Fin(r₄, η)
  false for η > 0.0971. CEILING 9.71 %.
- BY-PRODUCT for the Open3 lane (CERTIFIED 2026-12-02 14:35 UTC; cert3u.py with Q(√3) sign tests + independent cert3u_check.py, kissat + drat-trim
  VERIFIED twice): the family set with q₁, q₄ merged into p₁ is an exact type-3 crux set (contacts p₁..p₃ in Q(√3), R² = 1/3, weights
  1/3, 150 rational points strictly inside, diam ≤ 1), far graph at 0.8869 not 5-colourable ⇒ Open3Fin(η) false for η > 0.1131
  (Open3Fin as in lean/FiniteMargin.lean). A grow-and-lift at the type-3 crux (body3_crux.json) runs alongside.
- Θ4 (stated before compute): η = 8 % (t = 0.92). PREDICTION: YES by further grow-and-lift rounds (running, gains ≈ 0.01 per round).
- (2026-12-02 13:55 UTC) bulk-only crux4 at 0.97: TIME at 8,500 points (undecided; killed). Grow-and-lift: crux4 lifted to 0.8925 (530 points),
  dcegar UNSAT at 0.8955 (1,226), lifting; near-degenerate UNSAT at 0.906 (1,949), lifting; short-edge r = 0.365 UNSAT at 0.88 (2,761)
  from ball seeds (Θ7 YES pending certificate); r = 0.30 dcegar at 0.88 running.
- Θ6/Θ7 (endpoints; stated before compute, 2026-12-02 13:33 UTC): grow-and-lift from ball seeds at the regular configuration r = 3/10 (exact
  certificate with contacts on R² = 3/10) and at the short-edge vertex r = 0.365 (next to T4's 0.369), threshold t = 0.88 (η = 12 %).
  PREDICTION: YES at both (the ceiling is not a r = 1/3 phenomenon).
- Θ5 (stated before compute): η = 5 % (t = 0.95). PREDICTION: NO (plateau below 0.95). Decided only by measured rounds. PREDICTION: NOT decided by the deadline (no admissible 6-chromatic structure beyond cliques
  is known; repair.py failed at 0.90).
STOP: decide Θ1–Θ2 once each, record; no sweeps.
RUNNING (AWS) + PREDICTIONS/TRIGGERS (written before compute)
- WHERE IS THE DIFFICULTY (2026-12-02 12:11 UTC): band4 on the bulk only (ball radius R − 0.02, contacts kept) at crux4 and at the short-edge vertex
  r = 0.36, and on the sphere only at r = 0.36; T = 0.95, 0.97. PREDICTION: bulk COL at 0.97 at both; sphere-only r = 0.36 UNSAT at
  0.97. STOP TRIGGER: if both hold, the fixed-rule barrier is near-spherical at both points; write the hybrid plan (X-dependent
  spherical colouring — sph's B5 covers exact spherical sets at r = 0.36, angle 112.9° — + fixed bulk rule + a gluing lemma) as the
  next Open4 lemma, no sweep; if the bulk is UNSAT, record "bulk barrier" and stop this line.
- band4 crux4 T = 0.98/0.985/0.99: PREDICTION UNSAT at 0.98, none at 0.99 (STOP: record; certify the best UNSAT).
- sph4 T = 0.98, 0.99 (sphere only): trigger already met (UNSAT at 0.97) — finishing for the record.
- bmap reg 0.32 T = 0.97: record only.
- certificates: cert4_band_097, cert4_sph_097, cert4_far_0985 (kissat DRAT running).
- bandcore deletion phase; repair.py at T = 0.9/0.88/0.85/0.8 (PREDICTION: success only at T ≤ 0.90; STOP: certify the best success
  as a lower bound for T* := sup β₅ over admissible crux4 sets, then stop).

READING
- Ladder at crux4 (margin = 1 − threshold): relaxed covers < 1.5 %; T_d covers impossible; fixed rules < 5 % (cert), < 3 % (num), and
  already on the sphere; one-anchor rules < 5 %; class-colouring rules impossible; full X-dependence ≥ 1 % (num). So a proof of Open4
  near r = 1/3 needs genuinely X-dependent arguments, and at r = 1/3 it must contain a (restricted) solution of sph's D13 window at
  120° — sph's tools (Theorem V ssd reduction, LP) stop at 117.25°.
- m = 4 reduces to type 3 only at the level of rule shape (lifted triangle, proved); suggestion: state type-3 lemmas for a lifted
  triangle (one lemma family for m = 3 and m = 4).

SUGGESTED NOGO LINES
- Open4 at r = 1/3 (regular contacts): fixed rules have margin < 5.001 % (certified B95; < 3 % numerical, already on the sphere);
  T_d-equivariant relaxed covers ≥ 1.009 (certified C1); fixed-class X-dependent colourings impossible (certified K6).
- T4's cap family below 0.355 (regular) / 0.3685 (short-edge) — numerical; Theorem L on lens-vertex pairs — proved.

FILES: m4_structure.md (§A–H), lemmas.md (L0–L11), notes.md, anatomy.md; lean/FiniteMargin.lean (+ FINITE_MARGIN.md, axioms, defcmp.py),
lean/EndpointT.lean (paused); cert/ (sym_third_1009.*, k6_exact.json); certificates cert4_*.json on AWS (aws/); scripts band4.py,
cert4.py, cert4_check.py, bandcore.py, repair.py, mk_anchor.py, k6exact.py, k6check.py, sqadv.py, k6adv.py, pieces4b.py, symcert*.py,
beta5*.py, mk_inst4.py, mk_third.py and earlier rule scanners (capscan4, conescan4, facerule4, powopt4, partopt, partcegar …).
