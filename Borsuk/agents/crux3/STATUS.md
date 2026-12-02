WORKING
2026-12-02 19:09 UTC (date -u)
Node: Open4 (m = 4, 0.3 ≤ r < 0.369). Scope (reviews 0820, 1218, 1617 + orchestrator notes): set-dependent, symmetry-breaking rule
tested against exact admissible adversaries over the whole row incl. degenerations; quantitative margins valid over the FULL parameter
space; shared target with low5 (SHAPES.md); exact UB adversaries for agent ub (ub_exact/). Margin η on X: monochromatic distances < 1 − η.

HEADLINES
1. PROVED (Lean; rc 0; axioms propext/Classical.choice/Quot.sound; defs identical to lean6/Route6.lean; reviewer: faithful stronger
   sufficient target): lean/FiniteMargin.lean — Open3 ⟸ Open3Fin η, Open4 r₄ ⟸ Open4Fin r₄ η, Open5 r₅ ⟸ Open5Fin r₅ η (η > 0).
2. CERTIFIED UNIFORM CEILING (exact rationals; kissat + drat-trim VERIFIED; independent cert4u_check VERIFIED; logic reviewed CORRECT):
   Open4Fin(r₄, η) is FALSE for every r₄ > 1/3 and η > 0.0906 — 1,206 exact points at a configuration next to the three-contact
   degeneration (weights 0.323/0.333/0.333/0.0099), far graph at 9094/10000 not 5-colourable. Along a two-parameter family reaching the
   degeneration (δ ≤ 10⁻⁴°, 4.2δ < ε ≤ 10⁻²°; family lemma reviewed CORRECT WITH MINOR FIXES): ceiling 11.31 % (154 points, slack
   1.2·10⁻⁴). crux4 (regular, r = 1/3): 886 points at 9006/10000. Found by grow-and-lift (dcegar + lift.py). Open3 by-product (Q(√3)
   contacts; cert3u.py + cert3u_check.py VERIFIED): Open3Fin(η) false for η > 0.0956 (418 points at the type-3 crux, 9044/10000).
3. CERTIFIED fixed-rule barriers at r = 1/3: B95 (no fixed rule with margin ≥ 5.001 %); band 0.97 (margin < 3.001 %: first check
   VERIFIED, independent check running) and already on the circumsphere (sphere-only band 0.97, first check VERIFIED); K6 (colourings
   of fixed classes fail: SQ, SQ′); C1 (T_d-equivariant relaxed covers ≥ 1.009). Fixed rules = band colourings (proved, reviewed).
4. SET-DEPENDENT RULE CF0₄ (central simplex fan at the circumcentre, rotation chosen per set; open3b's CF0/UB for Open4), numerical
   measurements on EXACT sets: best central fan ≤ 0.924 on every certified obstruction (CF0₄ at 0.95 unrefuted); UB₄ — E₁ on exact
   unit-pair sets, fresh 20k-rotation sample — max 0.715 at the short-edge vertex r = 0.368 (0.693 at 0.365, 0.573 regular 0.36),
   0.21 at r = 1/3 incl. the near-degenerate configuration, 0.015 at r = 5/16, 0 at r = 0.3; UB(0.99) ≤ 0.852, UB(0.97) fails (1.17)
   at r ≥ 0.36. Room ×4.8 for r ≤ 1/3, ×1.4 at the upper end; E₁ is carried by partial contact stars (anatomyE.py);
   for r > 1/3 no weight can tend to 0, so the row's degenerations lie in [0.3, 1/3].
5. SHARED TARGET (SHAPES.md): no Open4 shape in 0.3 ≤ r < 0.369 disappears by a PROVED, EXPLICIT margin today (cones stop at 0.3, the
   Theorem T/E neighbourhood of 0.3 is non-explicit, T4 starts at 0.369 with ≈ 0 slack); UB(1) up to 0.369 (agent ub) would remove all.

FOR AGENT ub — anatomy (anatomyE.py): at r = 0.365 the exact adversary's E1 = 0.673 comes from unit pairs at 111.8–114° (minimal angle
θ_r = 111.7°), 172 of 192 through a contact (partial contact stars); overlap factor Σp/E1 ≈ 5.4. At r = 1/3: angles ≈ 120–122°, E1 0.21.
FOR AGENT ub: exact Open4 adversaries in ub_exact/ (README.md; re-checked by ubx_check.py): *_E1exact.json (exact unit pairs; max E1
0.707 at R2 = 73/200) and *_E0999.json (max E(0.999) 0.671); certified obstruction sets in cert/um_*.json.

RUNNING (AWS) + PREDICTIONS (written before compute)
- DONE 2026-12-02 19:18 UTC: ub4x LNS — prediction E1 ≤ 0.85 HELD. Fresh 20k-rotation measurements of the exact sets: E1 = 0.715 (short-edge
  r = 0.368), 0.693 (0.365), 0.573 (regular 0.36), 0.210 (crux4), 0.204 (near-degenerate), 0.015 (r = 5/16); E(0.99) ≤ 0.852 but
  E(0.97) ≈ 1.17 at r = 0.36–0.368 (UB(0.97) fails on exact Open4 sets: ub's Dini margin must exceed 0.97 there). ub_exact/README.md.
- Θ1 (fixed rules, uniform) DECIDED YES (2026-12-02 19:10 UTC) by REDUCTION to crux's certificate (transport_check.py): the regenerated crux band
  CNF matches crux's SHA256SUMS (207b2bef…; crux: kissat UNSAT + drat-trim VERIFIED), 82,156 edges, and every crux edge lies in the band
  [9789/10000, 1] after the shrink by 999/1000; transport.py's exact checks put the shrunk points in an exact near-degenerate Open4
  configuration (rational contacts: a near-unit equilateral triangle, side cos δ, at latitude −δ = −10⁻⁴°, and a fourth contact 10⁻²°
  from a vertex; weights 0.323/0.333/0.333/0.0099) ⇒ no per-configuration fixed rule there has margin > 1 − 0.999·0.9799 = 2.108 % ⇒
  uniform fixed-rule margin over Open4 < 2.108 % (prediction held; reviewer ≈19:30 UTC: CORRECT WITH MINOR FIXES, applied). Independent kissat + drat-trim rerun of the regenerated CNF on AWS (transport_check.txt).
  The 6-hour direct run (different CNF) was replaced by this reduction (measured: crux's CNF refuted in 16 min).
- Θ7 (endpoint r = 0.365): exact certificate of a 2,761-point dcegar set at T = 0.8799 (cert4u, kissat running).
- independent checks of the band/sphere 0.97 certificates (drat-trim).
Decided thresholds (stated in advance): Θ2 (η = 15 %) YES, Θ3 (10 %) YES (prediction "not decided" failed), Θ4 (8 %) and Θ5 (5 %)
not reached (grow-and-lift stalls at 0.909–0.924).

SUGGESTED NOGO / LEDGER LINES
- Open4 uniform margins: Open4Fin(r₄, η) false for η > 9.06 % (certified, near the three-contact degeneration; 11.31 % persistent along a
  family reaching it); Open3Fin false for η > 9.56 % (type-3 crux, certified).
- Fixed rules at the regular four-contact configuration r = 1/3: margin < 5.001 % (certified; < 3.001 % pending the second check);
  colourings of fixed classes: impossible (certified K6); T_d relaxed covers ≥ 1.009 (certified).
- CF0₄/UB₄: numerical only (no refutation; E ≤ 0.71 across the row).

FILES: m4_structure.md (§A–J), SHAPES.md, lemmas.md (L0–L11), lean/FiniteMargin.lean (+ FINITE_MARGIN.md, axioms, defcmp.py),
cert/ (um_*.json, u3_*.json, k6_exact.json, sym_third_1009.json; DRAT files deleted, regenerate with the scripts), ub_exact/;
scripts cert4u.py, cert4u_check.py, cert3u.py, cert3u_check.py, lift.py, growlift2.py, ub4.py, ub4x.py, exactify.py, ubx_check.py,
evalcf.py, fanY.py, band4.py, cert4.py, cert4_check.py, transport.py, k6exact.py, k6check.py, mk_inst4.py, mk_anchor.py.
