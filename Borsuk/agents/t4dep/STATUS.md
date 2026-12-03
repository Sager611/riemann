WORKING
2026-12-03 06:05 UTC (date -u)
Goal reviewer (05:42): INCOMPLETE — (1) certified cover only to r₁ = 0.365 > 1/3; (2) no failure region proved. Continuing:
(a) Hardest configurations (cfgscan.py, numerical, r = 1/3): short-edge limit s₂₃ → 1 (four contacts → equilateral triangle of side 1)
    best PD value 1.016–1.023; regular 1.0076; two opposite short edges 1.008–1.013. Short-edge family (1,1,1,1,1,q): value rises from
    ≈ 1.000 at q = 0.5 (r = 0.35) to ≈ 1.02 at q → 0 (r → 1/3); these have r > 1/3.
(b) Certified barrier attempt (tilecegar.py, AWS tcg2): exact rational configurations cfg/short_q{0.04,0.1,0.25}.txt (five edges² 0.9995,
    r = 0.3343, 0.3360, 0.3407; mkcfg.py) + regular r = 1/3. Claim if UNSAT: every partition of Ω (z ≤ ½ frame) into 5 convex parts has a
    part with two points at distance exactly 1 ⇒ no contact-dependent rule with convex parts (T4 family, power diagrams) works there ⇒
    r₁ ≤ 1/3 impossible for that family. Certificate: exact points, far + Radon (Kirchberger) + at-least-one clauses, DRAT.
    PREDICTION: UNSAT at q = 0.04 with ≤ 3000 points. STOP TRIGGER: no UNSAT at q = 0.04 by 14:00 UTC → park with CEGAR evidence.
(c) r₁ below 0.365 with PD rules: practical limit ≈ 0.3625 (short-edge margin 0.5 %, regular family fails at 0.355): low value, not run.
Node: Open4 top, contact-dependent T4 family. Orchestrator review 0413 START 2 (independent check + Lean): both done.

CLAIMS
1. **T4Rule (365/1000) — PROVED IN LEAN.** T4P.T4Rule_365 : Settle4.T4Rule (365/1000) (lean/T4PFinal.lean; axioms propext,
   Classical.choice, Quot.sound + 30 native_decide, one per cone certificate). Route: **Settle4.borsuk4_iff_open_365 :
   Borsuk4 ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8)** (uses lean7's Settle4.band5, L7F.P7Rule_759; replaces
   borsuk4_iff_open_38_final, which had Open4 (369/1000)). AWS build rc=0 for all 34 modules (aws/lean/BUILD.txt, *.log).
   Fresh reviewer R3 (review/R3_lean365.md): OVERALL NO GAPS (statements, no hidden hypotheses, no sorry/axiom besides native_decide).
   Content (lean/LEAN.md): generalized Lemma D4 (lemmaD4P), Sylvester, φ-bound r ≤ Σβ_v r_v, main lemma pd_dist_lt, cone lemma
   cone_bary (Jung, outer r_v < 73/200), rational checker coneOK + soundness cone_sound, 30-chain Kuhn cover (cover30),
   relabelling (exists_canon), five power cells, T4Rule_of_cones.
2. **Theorem B(0.365) — CERTIFIED** (BAND.md), independently checked three ways: t4pd.c interval certificates; exact_check.py
   (rational, reviewers R1 + R2: no gaps); exact_check2.py in the Lean semantics on the regenerated certificates (30/30 OK,
   496,480 leaves, aws/band0365/exact2_c*.log); and now the Lean checker (same 496,480 leaves, data sha256 aws/lean/DATA_SHA256.txt).
3. **Power-diagram rules below ≈ 0.36 — PARKED (numerical map, not a proof).** Best PD/coloured-PD value (max cell diameter,
   K ≤ 12 sites): short-edge 0.3625 → 0.9946, 0.36 → 0.9982, 0.35 → ≥ 1; regular 0.355 → 1.0014, 1/3 → 1.0071. Certification at
   r₁ = 0.3625 fails on cone c11 (one multiplier set shared over the 7 cone vertices; joint multipliers did not rescue it; stop
   trigger met). Cannot reach 1/3 or 0.354 (ub38 Lemma T). Reopen trigger: a rule family with configuration-dependent sites
   (c varying over the cone) or a certification scheme without the multiplier-sharing loss.
4. Convex-tiling barrier pilot (tilemip.py, tilebar.py): separable 5-colourings exist on 100–200 sampled points at regular
   r = 0.35, T = 1 — no barrier found; parked.

FILES
lean/: T4PRed.lean, T4PChk.lean, T4PAsm.lean, T4PFinal.lean, T4PC_07.example.lean.txt (template of the 30 generated cert modules),
  gen_mods.py, lean_cert.py, aws_lean.sh, LEAN.md. Data (215 MB, not committed): AWS ~/l7lean/t4p/data and
  Borsuk/.scratch/t4lean/data, sha256 in aws/lean/DATA_SHA256.txt. Builds: aws/lean/.
Certificates/engine: t4pd.c (Lean semantics: candidates on 2⁻⁴⁰, dyadic r_v), exact_check.py, exact_check2.py, cover_check.py,
  aws_exact.sh, band.py, BAND.md, ENGINE.md; aws/band0365 (inputs, outputs, exact + exact2 logs).
Reviews: review/R1_band0365.md, R2_band0365.md, R3_lean365.md. Map/tools: pdcf.py, cpd.py, cpdsearch.py, ruleopt*.py, hullcover.py,
  jointmult.py, tilemip.py, tilebar.py; aws/cs1, cs2, band03625b, tilemip.

SUGGESTED LINES
TREE (Open4): "Top of Open4 lowered 0.369 → 0.365 in Lean: T4P.T4Rule_365 (t4dep; contact-frame 5-site power diagrams on 30 Kuhn
  cone-simplices, 496,480 certificate leaves, 30 native_decide). Route: Settle4.borsuk4_iff_open_365 : Borsuk4 ↔ Open3 ∧
  Open4 (365/1000) ∧ Open5 (3/8)."
LEDGER: "2026-12-03 t4dep: T4Rule (365/1000) Lean-proved (Borsuk/agents/t4dep/lean/T4PFinal.lean, reviewer R3 no gaps); route
  theorem borsuk4_iff_open_365 replaces borsuk4_iff_open_38_final."
NOGO (parked, numerical scope): "Contact-dependent power-diagram rules (K ≤ 12 sites, per-cone constant): numerical max cell
  diameter ≥ 1 at regular r ≤ 0.355 and short-edge r ≤ 0.35; certification fails at 0.3625 (multiplier sharing) — cannot reach 1/3
  or 0.354. Reopen: configuration-dependent sites or a sharing-free certification."
