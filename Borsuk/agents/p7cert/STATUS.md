WORKING
UTC 2026-12-02 05:24 (date -u)
Scope (orchestrator, review 2026-12-02_0420): five contacts below 0.3795 — structural reduction to four-contact rules, exact/certified steps, falsify first. P7 threshold polishing stopped.
Current claim: PROVED — R5 reduction (R5_reduction.md): for 3/8 < r ≤ 0.38305, a five-contact K whose contact weights have λ_min ≤ 0.0915, or a pair with λ_m|p_m − p_k| ≤ 13/256 (split apex), splits into 5 parts of diameter < 1 by crux's T4h (cap + four cylinders on the other four contacts). Open: the 'deep' rest (λ_min > 0.0915 and min(λ_a, λ_b)|p_a − p_b| > 13/256 for all pairs) for r < 0.3795.
Results:
- PROVED: Lemma R (light contact or split apex ⇒ T4h hypotheses: −13/256 ≤ h ≤ 1/16, o′ ∈ conv of the other four). Exact identities Σ_b λ_b|p_a − p_b|² = 2r and Σ_{a,b≠m} λ_aλ_b q_ab = r(1 − 2λ_m) give the edge bounds; certified tetrahedron-height lemma (tet_height_cert.py: squared edges in [0.6919, 1] ⇒ heights² ≥ 0.3081; in [0.9372, 1] ⇒ heights ≥ ½; exact rational branch and bound). Reviewers: 05:12 GAPS (rounding, fixed), fresh 05:14 NO GAPS.
- PROVED (refereed here): T4h (crux, T4h_note.md): fresh referee 05:21 UTC NO GAPS (re-derived dual bound G_h = G_0 + (ζΘ′/Θ)h + (θ₀²/Θ)h², endpoint + vertex reduction, S4 defect values); the three interval certificates rerun independently on AWS: ALL OK (19,744 / 13,120 / 19,648 patches).
- NUMERICAL (falsification, adversary t5cap_adv.py = crux_adv5.py + region TD, no frame witnesses; aws/deep1.jsonl, red5b.jsonl, t4h1.jsonl):
  - On the deep rest, power cells powd:β fail for r ≤ 0.378 on two boundary families: split apex just outside T4h (λ = 0.133, pair 0.38: β = 0.3 → 1.036 at r = 0.376) and V-shape just outside (λ_min = 0.0915, two edges ≈ 0.78: β = 0.35 → 1.014). At r = 0.379 powd:0.25 gives 0.989.
  - Merged-pair cap (mcap, C = −0.22) handles pairs ≤ 0.45 for r ∈ [0.3752, 0.378] (≤ 0.996), pairs ≤ 0.6 for r ≥ 0.377 (≤ 0.986).
  - T4h relaxation without the dropped contact (t4h_adv.py) at the parameters of Lemma R with λ* = 0.06: 0.991; λ* = 0.08: 1.002 (fails); so Lemma R's thresholds are near T4h's limit.
  - Earlier: power cells fail at r = 0.37–0.374 on doubled contacts (1.21); the light-contact cap rule fails at r = 0.37 once λ_min ≥ 0.06.
- Earlier deliverables (unchanged): P7Cell(0.38302), P7Pow(0.3795, ¼) certified + reviewed, Lean-ready exact certificates (LEAN_CERT.md); exact falsifier at r = 3807/10000; Lemma REG.
Files (Borsuk/agents/p7cert/): R5_reduction.md, tet_height_cert.py, t4h_adv.py, t5cap_adv.py (copy of crux_adv5.py + TD), adv5deep.py, deepdepth.py, aws_red5.sh, aws/{deep1,red5b,t4h1,depth1}.jsonl, aws/t4h_rerun/; earlier files as listed in LEAN_CERT.md and P7_note.md.
Next: measure how deep the uncovered rest is (deepdepth.py: max over R5 configurations of the T4h-slack, per r; AWS depth1); if it is empty or thin near 3/8, enlarge T4h (more h-pieces / C per piece) to cover it there, and certify power cells or mcap on the rest above.
Suggested TREE line: Mid5 (R5) — light-contact / split-apex configurations reduce exactly to the four-contact cap rule T4h (Lemma R, proved); open: deep five-contact configurations for 3/8 < r < 0.3795.
Suggested NOGO line: R5 deep rest — power cells powd:β fail at r ≤ 0.378 on the boundary families (split apex λ·δ ≈ 13/256, V-shape λ ≈ 0.0915) (numerical).
