WORKING
2026-12-02 12:30 UTC (date -u)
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

ORCHESTRATOR (review 1218): only a quantitative margin valid over the FULL Open4 parameter space (degenerations, endpoints) counts;
isolated configurations count only if they decide a threshold stated in advance. Upper bounds on a uniform margin are decided by ONE
configuration in the regime; lower bounds need the whole space. THRESHOLDS STATED IN ADVANCE (2026-12-02 12:30 UTC):
- Θ1 (fixed rules, uniform): is the uniform margin of per-configuration fixed rules over Open4 < 2.5 %? Decide by transporting crux's
  certified type-3 band obstruction (2,203 exact points, band [0.9799, 1]) into an exact NEAR-DEGENERATE Open4 configuration (r = 1/3,
  crux triangle tilted by δ, fourth contact next to a vertex, all weights > 0), points shrunk by 1 − κ. PREDICTION: YES (margin < 2.03 %).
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
  numerical: near-degenerate UNSAT at 0.86 (certified above); crux4 STALL at 0.86, 0.87; r = 0.36 STALL at 0.88. Next (before
  compute): ball-seeded dcegar (contacts + points of S(0,½) inside the contact balls — cex4's growing seed type) at crux4 and the
  near-degenerate configuration, t = 0.88, 0.90. PREDICTION: UNSAT at 0.88 at the near-degenerate one (type-3-like), STALL at 0.90.
- Θ3: the same for η = 10 % (t = 0.90). PREDICTION: NOT decided by the deadline (no admissible 6-chromatic structure beyond cliques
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
