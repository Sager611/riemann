WORKING
2026-12-03 07:49 UTC (date -u) — FOCUS (review 0413): genuinely SET-DEPENDENT Open4 rules at the REGULAR configuration crux4 (r = 1/3); main document
REG.md. Running: exact separation certificates (sepcert.py, band-0.97 pool, t = 0.95 / 0.96: kissat + drat-trim), fan-SAT CEGARs.
Node: Open4 (m = 4; open row 0.3 ≤ r < 0.365 since t4dep's Lean T4Rule(365/1000)). Margin η: every part has diameter ≤ 1 − η.

HEADLINES
0. REGULAR CONFIGURATION crux4 (REG.md; reviewer fixes applied). Ceilings (certified): fixed rules < 3.001 % (band 0.97), any rule
   ≤ 9.94 % (886-point obstruction). Set-dependent rule CF0₄ (central fan, rotation chosen per set):
   - EXACT split certificates (splitcert.py): explicit rational 5-cone partitions split um_crux4_0900 (886 points; no colouring has
     margin > 9.94 %) with margin 7.95 %, um_crux4_0875 12.49 %, um_crux4_085 12.97 %, the UB adversaries 19.5 % / 24.2 %, K6 25.1 %;
   - every tested exact adversary (also polar stars, E_T-greedy sets): margin ≥ 7.95 % (numerical best rotation);
   - every admissible subset of the pooled 2,828 adversarial points is split at 0.94 by one of 300 random fans (SAT: UNSAT);
   - SEPARATION on the fixed-rule obstruction itself: every admissible subset of the certified band-0.97 point set (2,200 exact points;
     no fixed rule reaches 3.001 % on it) is split by one of 300 explicit rational fans into parts of diameter < 0.96 — CERTIFIED
     (2026-12-03 08:04 UTC; sepcert.py: exact integer geometry, closed cones, kissat UNSAT + drat-trim VERIFIED; independent sepcheck running);
     < 0.95 numerically (UNSAT, exact certificate running). Set-dependence beats the fixed-rule ceiling on that very point set.
   Open: a uniform margin. Obligations: a good rotation at T ≈ 0.95 for EVERY admissible set (beats fixed rules; the first-moment union
   bound cannot certify ≥ 3 %, est. E_{0.97} = 1.26), or E₁ < 1 on all compact crux4 sets (some margin; L13 + compactness; numerically
   ≤ 0.27). Finite fan families (≤ 8, CEGAR-built) were blockable; pole fans have ambient north cell 1.035 here.
1. PROVED (Lean): lean/FiniteMargin.lean — Open_k ⟸ Open_kFin η (η > 0); lean/ContactWeight.lean — L12 (four contacts, r > 1/3:
   every weight ≥ s/(1+s), s = √(1 − 1/(3r))). Standard axioms only.
2. CERTIFIED uniform ceilings (CEILINGS.md): Open4Fin(r₄, η) false for η > 12.01 % (r₄ > 3/10; 3,977 points at r = 3/10), η > 9.06 %
   (r₄ > 1/3; 1,206 points next to the three-contact degeneration), η > 12.01 % at r = 73/200; Open3Fin false for η > 9.56 %.
   With ub's M1-T: optimal margin on r ≤ 0.301 lies in [5·10⁻⁴, 0.1201].
3. CERTIFIED fixed-rule barriers: uniform over Open4 ≤ 2.108 % (Θ1, reduction to crux's certificate); crux4: B95, band 0.97, sphere-only
   0.97, K6, C1.
4. UB₄ (CF0₄ with the first-moment union bound) across the row, numerical: best E₁ found 0 (0.3) … 0.21 (1/3) … 0.762 (0.368); ub38's
   polar stars 0.79 at 0.3689. Hybrid "pole fans first, union bound on the rest": rest E₁ ≤ 0.60 at the top (room ×1.66). L13 (proved,
   reviewed): the hybrid's proof obligation is E₁ < 1 on the REST only. Negatives: X-free bounds, contact-aligned measures, apex shifts,
   Lenz arcs, triangle moves, finite-family CEGARs (blockable up to |F| = 11), E1-CEGAR (rest E₁ stays ≈ 0.5).
5. SHAPES.md (shared target with low5): ub's M1-T removes every Open4 shape with r ≤ 0.301; nothing proved removes a shape in
   (0.302, 0.365).

FOR AGENTS ub38 / cap / t4dep: ub_exact/README.md (exact UB adversaries, profile, anatomy, hybrid rest sets); CEILINGS.md (fixed-rule
ceilings for t4dep's configuration-dependent rules); REG.md (crux4).

RUNNING (AWS)
- sepcert t = 96/100: VERIFIED (sepcheck running); t = 95/100: kissat running. PREDICTION: both VERIFIED.
- fansat on the band pool at 0.92 / 0.93 (SAT on samples, candidates split by other fans; CEGAR running) and 0.94 (solving).
- fansat CEGAR on the rich pool at t = 0.925 / 0.93 (no candidate above t̂ 0.905 after 17 / 6 rounds); sphere-only pool at 0.95.

SUGGESTED NOGO / LEDGER LINES
- crux4: every fixed rule < 3.001 % (certified), yet on the same band-0.97 point set set-dependent central fans reach > 5 % (certified
  finite statement, pending DRAT) and CF0₄ ≥ 7.95 % on every exact adversary (exact split certificates) — set-dependence is necessary
  and numerically sufficient up to ≈ 8 %; proof open.
- Open4 uniform margins ≤ 12.01 % for r₄ > 3/10, ≤ 9.06 % for r₄ > 1/3 (certified); fixed rules over Open4 ≤ 2.108 % (certified).
- UB variants (numerical): cellwise X-free bound, per-contact star accounting above r ≈ 0.348, contact-aligned measures, random apex
  shifts — all weaker than Haar + circumcentre; finite fan families of ≤ 11 CEGAR fans are blockable.

FILES: REG.md, CEILINGS.md, SHAPES.md, m4_structure.md (§A–L), lemmas.md (L0–L13), lean/ (FiniteMargin, ContactWeight), cert/ (um_*,
u3_*, k6, sym, splits/), ub_exact/ (README + hybrid_rest/); scripts: evalrule.py, splitcert.py, fansat.py, sepcert.py, sepcheck.py,
famblock*.py, famseed.py, e1cegar.py, hybrid4*.py, anchor2.py, halfbody.py, ub4.py, ub4x.py, tri4.py, measureE.py, cert4u*.py,
cert3u*.py, cert4*.py, band4.py, lift.py, growlift2.py, transport*.py and the rest listed in m4_structure.md.
