WORKING
2026-12-02 02:22 UTC (date -u)
PAIR with cex4: regime R5 = five contacts, r ∈ (3/8, 0.384] (PAIR.md, AGREED).
PREDICTION (falsifiable): on R5 every configuration is split with margin ≥ 1 % by (A) power cells or (B) a frame cap rule (facet cap /
merged-pair cap), with an explicit switch. STOPPING TRIGGER: one R5 configuration where (A) and (B) both reach ≥ 1, surviving three
rule modifications (≤ 3 h) ⇒ stop, hand it to cex4 (pair/). Trigger status: not reached — (A) any power weights fail on the split
apex F2 at r ≤ 0.3753 (1.006), but (B) merged-pair cap handles F2 there (0.983); three-region switch under test (AWS p8).
Results (numerical unless marked):
1. R5 ≥ 0.3795: power cells with weights affine in the squared edges, w_a = 0.25·Σ_b(1 − |p_a − p_b|²): adversary max 0.979 (0.3795),
   0.975 (0.38), 0.961 (0.382); 0.989 at 0.379. Handed to p7cert for vertex-method certification (HANDOFF_p7cert.md; p7cert's own
   pow_adv.py uses the same rule).
2. R5 near 3/8: power diagrams of the contacts (ANY weights) fail on F2 at r = 0.3752 (best 1.006, all five cells equal) ⇒ rules
   must use the frame there; merged-pair cap ≤ 0.988 when the two lightest contacts are ≤ 0.3 apart.
3. Type 4 (four contacts): cap rule survives for r ≥ 0.368 (0.978 at 0.375).
4. Crux (type 3, r = 1/3): β₅(Ω₃^frame) ∈ [0.99, 1.0] on samples (UNSAT at 0.99 on 10–13k samples, COL at 1.0 on 25k) — option (ii)
   'β₅ > 1' is not supported; the obstruction sits on the circumsphere (three half-2-spheres H_k). Knowing Q = disc of radius ½
   still leaves ≥ 0.97. One diameter-1 set blocks 24 random apex-0 fans (greedy adversary).
Running (AWS): R5 three-region switch (p8); core minimisation + kissat of the 0.99 UNSAT sets (core1) for an exact certificate
β₅(Ω₃^frame) ≥ 0.99; denser 0.995 runs (x1).
Files: crux_adv.py, crux_adv5.py, crux_powopt.py, crux_beta2/3.py, crux_core.py, crux_rationalize.py, crux_cert.py, crux_mfan.py,
ucirc*.py, col_struct.py, notes.md, PAIR.md, HANDOFF_p7cert.md, pair/, out/, aws/.
Next: finish the R5 switch; certificate of the crux lower bound; then a K-adapted (contact-set) fan rule at the crux.
