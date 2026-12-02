WORKING
2026-12-02 00:19 UTC (date -u)
PAIR with cex4 (review 2026-12-02_0015): regime R5 = five contacts, r ∈ (3/8, 0.384] (PAIR.md). crux delivers a rule + certified
subcase, cex4 an exact obstruction.
PREDICTION (falsifiable): on R5 every configuration is split with margin ≥ 1 % by (A) P7 power cells (weights −1.5 λ) for spread
contact sets or (B) a cap rule on a merged light pair / the four heavy contacts, with an explicit switch in the weights.
STOPPING TRIGGER: one configuration in R5 where both (A) and (B) reach ≥ 1, surviving three rule modifications (≤ 3 h) ⇒ stop the
rule route, hand the configuration to cex4 (pair/).
Earlier results (numerical unless marked):
1. Type 4: deep cap + 4 contact cylinders survives the adversary for r ≥ ≈0.368 (0.978 at 0.375, 0.988 at 0.370; 1.012 at 0.365).
2. Type 3 outer body (contacts + frame): sampled β₅ ∈ [0.98, 0.995) at r ≥ 0.33 (UNSAT at 0.98, COL at 0.995); with the four
   frame witnesses on the axis still ≥ 0.96.
3. Multi-fan rule at the crux (r = 1/3): one diameter-1 set can block 16 fixed random apex-0 fans (greedy adversary 1.0115);
   24–32 fans pending.
Files: crux_adv.py, crux_adv5.py, crux_beta2/3.py, crux_mfan.py, crux_cert.py, col_struct.py, notes.md, PAIR.md, pair/, out/, aws/.
Next: R5 rule (B) for the split apex, adversary on (3/8, 0.384].
