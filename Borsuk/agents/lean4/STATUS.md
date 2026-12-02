WORKING
2026-12-02 04:23 UTC
TASK: Lean-check O5 = P7Cell r0 (r0 = 1957/5000 first, then lower). With lean5 (reduction, DONE). Interface FROZEN v1 + integration plan: p7lean/INTERFACE.md.
MILESTONE — PROVED IN LEAN (native_decide for the certificate run): P7Cell (1957/5000).
- p7lean/P7Cell_1957.lean (assembled by lean5/assemble_p7.py from p7lean/P7Check_1957.lean + lean5/P7Red.lean): theorem P7Cell_final : P7Red.P7Cell (1957/5000); 298 s, 3.0 GB, 0 errors, no sorry. Axioms: propext, Classical.choice, Quot.sound, P7Chk.cert_ok._native.native_decide.ax_1_1 (p7lean/P7Cell_1957.axioms.txt). P7Red.P7Cell is textually Settle4.P7Cell (Borsuk4Obligations.lean), so Settle4.borsuk4_route now needs only Mid4 ∧ Mid5(1957/5000).
- lean4 half: P7Chk.cover_1957 (certificate ⇒ DirGood on ∂[−1,1]⁴) + Tmat_surj; own certificate cert_1957_5000.txt (1,542 leaves; gen_cert.py, exact Python check); checker run 31 s.
Running: certificate for r0 = 193/500 = 0.386 (D = 35/79): facets 0–3 done, 429 leaves each, no fails (gen_193_500.log).
PREDICTION/TRIGGER (lower r0): masked-Q certificates need ≤ 10^4 leaves at 0.386; stop this rule at > 10^5 leaves, any FAIL at max depth, or > 1 h, then switch to p7cert's B/Q/V data (corner checks + lean5's DirGoodB).
Next: reviewer verdict; build/assemble P7Cell (193/500); then 0.384, 0.3835, 0.3832, 0.3831, 0.38305.
UPDATE: P7Cell (193/500) PROVED IN LEAN (p7lean/P7Cell_386.lean, 300 s; native_decide axiom only). r0 = 0.384 certificate: 7,328 leaves (588 s, exact check passed). Leaf counts so far: 0.3914 → 1,542; 0.386 → 3,432; 0.384 → 7,328.
PREDICTION (0.3835, D = 165/301): ≤ 15,000 leaves, ≤ 25 min. TRIGGER: > 10^5 leaves or > 2 h per run ⇒ stop this rule; switch to p7cert's B/Q/V data.
UPDATE: P7Cell (48/125) = P7Cell (0.384) PROVED IN LEAN (p7lean/P7Cell_384.lean). 0.3835 certificate: 10,400 leaves (exact check passed); P7Cell_3835.lean compiling. Leaf counts: 0.3914 → 1,542; 0.386 → 3,432; 0.384 → 7,328; 0.3835 → 10,400.
PREDICTION (0.3832, D = 105/187): ≤ 25,000 leaves, ≤ 1.5 h. TRIGGER: > 10^5 leaves or > 3 h ⇒ stop this rule; switch to p7cert's B/Q/V data.
UPDATE: P7Cell (767/2000) = P7Cell (0.3835) PROVED IN LEAN (p7lean/P7Cell_3835.lean, 376 s). Symmetry speed-up for generation: facet 0 only + sym_expand.py (exact sample check OK on 0.3835: same tree shape, 240 sampled leaves pass). Running 0.3832 (full) and 0.38305 (facet 0).
PREDICTION (0.38305, D = 1695/2983): ≈ 35,000 leaves (leaves ∝ (r0 − r*)^(-1/2) so far); facet 0 in ≤ 40 min. TRIGGER: exact rejections or FAIL at max depth near the critical direction ⇒ raise the multiplier precision (2^-32) before anything else.
UPDATE: P7Cell (7661/20000) = P7Cell (0.38305) PROVED IN LEAN (p7lean/P7Cell_38305.lean, 585 s; 19,696 leaves, prediction ≈ 35,000 met). Compiling P7Cell (19151/50000 = 0.38302) (23,696 leaves) = p7cert's lowest contact-cell certificate; contact cells fail below r* = 0.3830014, so this ends the P7Cell route.
NEXT (Interface v2, proposed in INTERFACE.md): power cells P7Pow(759/2000, 1/4) (p7cert certified + reviewed) → Lean threshold 0.3795. lean4: checker check_pow.txt + soundness sound_pow.txt (compiling), generator gen_pow.py. PREDICTION: my fixed-multiplier rule certifies β = 1/4 at r0 = 0.3795 with ≤ 50,000 leaves (8 × facet 0). TRIGGER: any FAIL at depth 30 or > 2 h for facet 0 ⇒ add p7cert's rule M (per-corner multipliers) instead.
