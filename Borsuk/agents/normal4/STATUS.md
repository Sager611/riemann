WORKING
2026-12-02 12:59 UTC (date -u)
Node (re-assigned by orchestrator after review 2026-12-02_1218): P2 — infinite singular closures of constant-width bodies in the
Open3–Open5 regimes (structure of V̄; goal: a uniform-margin theorem or a reduction of infinite closures to finite ones, with crux SR/FS).
Done before the re-assignment:
- FIXED_FAMILY.md (PROVED, reviewer NO GAPS): fixed normal families ⟺ closed parallel-chord-free 5-colourings; they imply β₅(Ω₃′) < 1.
  12 AWS CEGAR chains (fixA/fixF, final 4,203–5,465 points, two hit MAXN 6,000; aws/fixed_final.txt): all 5-colourable ⇒ budget-exhausted.
- STRUCTURE.md (PROVED, reviewer NO GAPS after repair): Lemma AC, Proposition C, Lemma U, Theorem LW, Proposition NC.
- U_RULE.md: U-rule PARKED (overlaps open3b's CF; U is margin-free, CF has a uniform 0.95 margin; neither implies the other — paragraph
  "U versus CF"). Last U evidence: uadv2 (6 AWS chains) STALLED with 87–96 % of 1,000 rotations still good; s21 crashed. Stopped 12:35 UTC.
  Prediction P-U survived only as "not falsified" (random-search failure proves nothing). Reopen trigger: a uniform-margin U-version.
Now: P2 — SINGULAR.md written (NM, QN, NFR, SR-E, E1; reviewer 1: GAP as written → repairs applied, re-review pending).
P-NM (13:17) HOLDS: all hard finite crux sets have normal margin ≥ 15° (sound superset test) and ≈ 45–57° (SLSQP angles):
tstar_r333 50.8°, tstar_s10 49.7°, tstar15 44.6°, C15* 53.6°, o3b_fanadv2 56.8° (position margins of these sets ≤ 0.097).
Prediction P-NM2 (written 2026-12-02 13:38 UTC, before the AWS runs): the adversary xadv.py (add/delete moves, SLSQP-verified edges) cannot push the
normal margin of a finite crux set below 30° — 6 AWS chains × 2 h measured (starts tstar15, tstar_r333, C15*, contact triangle ×2,
tstar_s10). Falsifier: a set with verified margin < 30°. Stop trigger: 2 h wall per chain (measured) or 40 non-improving rounds.

Prediction P-NM (written 2026-12-02 13:17 UTC, before any run): normal-margin finite statement H′ (SINGULAR.md §3: colour a finite crux set X so that
no monochromatic pair has X-relative pessimistic cells L_X(y), L_X(y′) within angle ε of antipodal) holds at ε = 0 (5-colourable) on all
known hard diameter-1 crux sets (cex4 tstar_r333 [T* ≥ 0.9028], C15*, tstar15, tstar_s10, d3b_sub600, o3b_fanadv2_092; open3 lemmaX435),
with normal margin ε(X) ≥ 2° on each. Falsifier: UNSAT at ε = 0 on any of them (H′ dead; exact check of the conflict edges + DRAT).
Stop trigger (measured): a set not finished after 30 min wall → move it to AWS.
