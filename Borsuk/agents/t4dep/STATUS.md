WORKING
2026-12-03 04:27 UTC (date -u)
Node: Open4 top, contact-dependent T4 family.

MAIN RESULT
**Theorem B(0.365)** (BAND.md): compact K, diam K = 1, smallest ball B(o, √r), r ≥ 0.365, four affinely independent contacts with
o = Σ w_a p_a, w_a > 0, Σ w_a = 1 ⇒ K splits into 5 parts of diameter < 1, by a contact-frame power-diagram rule chosen per
cone-simplex of configuration space. Status: CERTIFIED — interval engine t4pd.c (30/30 cones ALL OK) + independent exact rational
re-check exact_check.py (30/30 EXACT CHECK OK, 496,480 leaves, exact cone check F/4 < 73/200) + exact cover check cover_check.py
(COVER CHECK OK). Reviewer R1 (review/R1_band0365.md): no mathematical gap ((A)–(F) OK); (G) gaps fixed (all exact logs; exact
threshold check). Reviewer R2 on the fixes: running. Consequence: T4Rule(0.369) → T4Rule(0.365), i.e. Open4(0.369) ⟸ Open4(0.365).
Compact bridge: none needed (statement for compact K; finitely many certified leaves give a uniform margin).

MAP (numerical; where contact-dependent rules fail)
- Best power-diagram rule value (max cell diameter on Ω₄ = B(0,√r) ∩ ⋂B(q_i,1) ∩ {z ≤ ½}; AWS cs1/cs2, K ≤ 12 sites):
  short-edge vertex 0.365 → 0.9896, 0.3625 → 0.9946, 0.36 → 0.9982, 0.355 → 0.99915, 0.35 → ≥ 1;
  regular 0.355 → 1.0014, 0.35 → 1.0084, 0.34 → 1.0081, 1/3 → 1.0071 (C₃ face colourings as power diagrams: 1.020 at 1/3).
  Regular 0.355 optimum = T4's symmetric bottleneck (antipodal lens vertices at z ≈ −0.22; cylinder tops ↔ far lens vertices).
- Sampled covers are optimistic: crux3's C₃ colouring at regular r = 0.32 (threshold 0.98) has class hulls of diameter 0.98, but the
  hulls leave 1.5 % of Ω's interior and 97.8 % of its boundary uncovered; covering needs facet slack ≈ 0.01 (hullcover.py) — so the
  sampled β₅ ≈ 0.97–0.99 does not show that fixed covers with diameter < 1 exist below ≈ 0.357.
- Certification gap at r₁ = 0.3625: depth-0 cone rules reach 0.9965–0.998 numerically but the certificate fails; the loss is the
  sharing of one multiplier set over the 7 cone vertices (heuristic candidates +7·10⁻⁵ at the worst direction; jointly optimised
  multipliers −0.0052 there, jointmult.py) — not the patch size (σ = 1/1024 fails the same way).
READING: contact-dependent polyhedral rules end at r ≈ 0.36; they cannot reach the decision thresholds 1/3 or 0.354 (ub38 Lemma T reach).

r₁ = 0.3625 attempt (joint multipliers implemented in t4pd): STOPPED by its trigger — c11 still fails (per-vertex β: polyhedral
directions with vertex-dependent ζ; constant rules: 1.0004–1.0012 even after 2 splits). B(0.365) is the PD result. Reviewer R2 on
B(0.365): OVERALL NO GAPS (review/R2_band0365.md). Convex-tiling barrier pilot (tilemip.py, MILP): separable 5-colourings exist on
100–200 sampled points at regular r = 0.35, T = 1 — no quick barrier; stopped for the Lean task.

CURRENT TASK (orchestrator review 0413, START 2): Lean checker for the power-diagram certificates ⇒ T4Rule (365/1000) in Lean ⇒
Borsuk4 ⟺ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8). Plan (LEAN_IFACE.md): (1) t4pd rounds candidates to 2⁻⁴⁰ and uses dyadic
r_v ≥ F_v/4 (Lean semantics); regenerate the 30 certificates + exact check (AWS); (2) T4PRed.lean: generalized Lemma D4 for
contact-frame halfspaces, vertex reduction with lean7's phi3 r-bound, DirGood ⇒ PDCell; (3) T4PChk.lean: checker + soundness
(lean6 T4Chk pattern); (4) 30 certificate modules (native_decide, AWS ~/l7lean); (5) cover: canonical relabelling, Kuhn cones,
barycentric coordinates, Σβ ≤ 1 from r ≥ 0.365; T4Rule (365/1000); (6) final route theorem.

Files: BAND.md, ENGINE.md, t4pd.c, exact_check.py, cover_check.py, exact_band.sh, aws_exact.sh, band.py, band2.py, cones.py, pdcf.py,
ruleopt*.py, aws_band*.sh, t4d_lib.c, t4dlib.py, pdopt.py, cpd.py, cpdsearch.py, facecpd.py, hullcover.py, jointmult.py, anat.py,
twist.py; aws/band0365 (inputs, outputs, exact logs), aws/cs1, cs2, band03625b; review/R1_band0365.md.
