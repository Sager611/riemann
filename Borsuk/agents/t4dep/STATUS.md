WORKING
2026-12-03 07:22 UTC (date -u)
Goal reviewer (07:25): INCOMPLETE again. New attempt at gap 2: seed the exact convex-partition barrier with the CRITICAL SET of the
optimal (T4-shaped) rule at the regular configuration (r ≈ 0.35, optimum 1.0084) and its S₄ images instead of random points.
PREDICTION: UNSAT at T = 1 with ≤ 200 points (critical corners force a far pair). STOP: SAT after 2 h of CEGAR from the seed →
fallback = literal T4 family B&B (cap depth + power shifts) with exact witnesses.
Goal reviewer (07:00, again): INCOMPLETE. Tested whether NON-CONVEX contact-dependent rules beat the polyhedral optimum
(rulecegar.py, surgery.py, surgopt.py; GAPS.md): no — every search returns to it (regular 0.355: 1.00144; regular 1/3: 1.0071 with
≤ 80 pieces); at the regular 0.355 optimum every critical endpoint is ≥ 1.00144 from every other part. Stop trigger reached early.
Node: Open4 top, contact-dependent T4 family. Goal reviewer (05:42): INCOMPLETE — gaps (1) r₁ ≤ 1/3, (2) proved failure map.
Both gaps worked 05:45–07:00 and PARKED with numerical scope (GAPS.md): (1) unreachable for polyhedral contact-dependent rules
(best rules ≥ 1 at r ≤ 0.355); (2) a certified barrier needs ≥ 10⁴ points because the best rules miss 1 by only 0.03–0.84 %.

CLAIMS
1. **T4Rule (365/1000) — PROVED IN LEAN.** T4P.T4Rule_365 : Settle4.T4Rule (365/1000) (lean/T4PFinal.lean; axioms propext,
   Classical.choice, Quot.sound + 30 native_decide, one per cone certificate). Route: **Settle4.borsuk4_iff_open_365 :
   Borsuk4 ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8)** (lean7's Settle4.band5, L7F.P7Rule_759; replaces borsuk4_iff_open_38_final,
   which had Open4 (369/1000)). AWS build rc=0, 34 modules (aws/lean/). Reviewer R3 (review/R3_lean365.md): OVERALL NO GAPS.
2. **Theorem B(0.365) — CERTIFIED** three ways (t4pd.c intervals; exact_check.py, reviewers R1/R2 no gaps; exact_check2.py in the
   Lean semantics, 30/30 OK, 496,480 leaves) and by the Lean checker (same leaves; data sha256 aws/lean/DATA_SHA256.txt).
3. **Polyhedral and coloured (≤ 80 pieces) contact-dependent rules below ≈ 0.357 — PARKED (numerical map, GAPS.md).** Best max part diameter (current
   library, AWS cs3/cs4, 24 runs, K = 5–20 pieces): regular 1/3 1.0074, 0.35 1.0084, 0.355 1.0014, 0.36 0.9944; short edge
   0.3343–0.355 plateau 1.0000 ± 3·10⁻⁴, 0.36 0.99956, 0.3625 0.99542, 0.365 0.98852; all 15 shapes tested at r = 1/3 (6 structured + 9 random, cfgscan.py) ≥ 1.0000.
   The literal T4 family (cap depth + power shifts) equals the best power diagram at the regular configuration. So contact-dependent
   polyhedral rules cannot reach 1/3 or ub38's 0.354; the band [0.354, 0.357] needs set-dependent methods. Reopen: a family that beats
   1.0014 at regular r = 0.355 (curved walls, configuration-dependent sites), or a shape with convex optimum ≥ 1.05.
4. **Barrier for convex parts — attempted, not obtained (PARKED).** tilecegar.py (exact points, far + Radon/Kirchberger clauses,
   CEGAR; claim if UNSAT: every 5-partition of Ω into convex sets has a cell with two points at distance exactly 1 ⇒ every
   contact-dependent rule with convex parts fails there): satisfiable after 500–830 points / 2·10⁵ Radon clauses (regular 1/3,
   0.347, 0.355; exact short-edge shapes cfg/short_q*.txt). Non-convex repairs (richpd.py) gave no improvement.
   Note: earlier cs1/cs2 maps agree with cs3 on optimum values; some individual stored cs1 rules re-evaluate higher (older solver).

FILES
lean/: T4PRed.lean, T4PChk.lean, T4PAsm.lean, T4PFinal.lean, T4PC_07.example.lean.txt, gen_mods.py, lean_cert.py, aws_lean.sh, LEAN.md.
  Data (215 MB, not committed): AWS ~/l7lean/t4p/data, Borsuk/.scratch/t4lean/data; sha256 aws/lean/DATA_SHA256.txt.
Certificates/engine: t4pd.c, exact_check.py, exact_check2.py, cover_check.py, aws_exact.sh, band.py, BAND.md, ENGINE.md, aws/band0365.
Gaps: GAPS.md; tilecegar.py, mkcfg.py, cfg/short_q*.txt, cfgscan.py, richpd.py, t4fam.py, rulecegar.py, surgery.py, surgopt.py;
  aws/tcg, tcg2, cfg, cs3, cs4, rc.
Reviews: review/R1_band0365.md, R2_band0365.md, R3_lean365.md. Earlier map/tools: pdcf.py, cpd.py, cpdsearch.py, ruleopt*.py,
  hullcover.py, jointmult.py, tilemip.py, tilebar.py; aws/cs1, cs2, band03625b, tilemip.

SUGGESTED LINES
TREE (Open4): "Top of Open4 lowered 0.369 → 0.365 in Lean: T4P.T4Rule_365 (t4dep; contact-frame 5-site power diagrams on 30 Kuhn
  cone-simplices, 496,480 certificate leaves, 30 native_decide). Route: Settle4.borsuk4_iff_open_365 : Borsuk4 ↔ Open3 ∧
  Open4 (365/1000) ∧ Open5 (3/8)."
LEDGER: "2026-12-03 t4dep: T4Rule (365/1000) Lean-proved (Borsuk/agents/t4dep/lean/T4PFinal.lean, reviewer R3 no gaps); route
  theorem borsuk4_iff_open_365 replaces borsuk4_iff_open_38_final."
NOGO (parked, numerical scope): "Contact-dependent rules made of power-diagram pieces (convex, and non-convex coloured with ≤ 80
  pieces; literal T4 family = optimum at the regular shape): best max part diameter ≥ 1 for r ≤ 0.355 (regular 1.0014–1.0084, short
  edge plateau 1.0000); at the regular 0.355 optimum no local non-convex change helps. They cannot reach 1/3 or 0.354. Certified
  barrier out of reach (margins ≤ 0.84 %). Reopen: a family (e.g. curved walls) beating 1.0014 at regular r = 0.355."

