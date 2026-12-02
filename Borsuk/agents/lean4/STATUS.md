DONE
2026-12-02 07:59 UTC
TASK: Lean-check O5 = P7Cell r₀ (1957/5000 first, then lower). Split with lean5 (reduction, DONE); interface p7lean/INTERFACE.md (v1 frozen; v2 = v1 + power cells, lean4 wrote both v2 halves).
CLAIM — PROVED in Lean 4 + Mathlib, no sorry; axioms propext, Classical.choice, Quot.sound + one native_decide axiom (the exact-rational certificate run):
1. P7Cell (19151/50000): contact cells, r ≥ 0.38302 = p7cert's lowest contact-cell threshold (sharp r* = 0.3830014). p7lean/P7Cell_38302.lean, P7Cell_final.
2. P7Pow (759/2000) (1/4): power cells (weights D_a/4), r ≥ 0.3795 = p7cert's certified power-cell theorem. p7lean/P7Pow_3795.lean, P7Pow_final.
3. End to end: Settle4.borsuk4_iff_mid_pow : Borsuk4 ↔ Mid4 ∧ Mid5 (759/2000) (Borsuk4_Pow.lean, 3233 s). Open band now r ∈ [0.3, 0.3795).
Standard axioms only: reductions P7Red.P7Pow_of_dirGoodP, P7Red.dirGoodP_of_cover (lean4, p7lean/pow_red.txt; reuses lean5's P7Red lemmas), checker soundness P7Chk.certOK_sound / certOKP_sound, Settle4.high_regime_pow, borsuk4_of_P7Pow_mid (obl/pow_route.txt).
REVIEWS (fresh reviewer subagents, statement fidelity): v1 P7Cell_final FAITHFUL; v2 definitions (P7Pow, powerCell, Dp, GbP, ValidP, DirGoodP, cvec) vs p7cert LEAN_CERT FAITHFUL; end-to-end statement FAITHFUL.
TRUST: native_decide trusts the Lean compiler + runtime for one Boolean evaluation per certificate (certOK / certOKP over ℚ). Certificates are also CERTIFIED in Python: exact Fraction check of every generated leaf (gen_cert.py / gen_pow.py), sampled exact re-check after symmetry expansion (exactcheck.py, exactcheck_pow.py).
RESULTS (all P7Cell_<tag>.lean also Lean; P7Cell.mono makes 0.38302 imply the others):
| r₀ | cells | D | leaves | Lean compile |
| 1957/5000 = 0.3914 | contact | 215/871 | 1,542 | 298 s |
| 193/500 = 0.386 | contact | 35/79 | 3,432 | 300 s |
| 48/125 = 0.384 | contact | 10/19 | 7,328 | 708 s |
| 767/2000 = 0.3835 | contact | 165/301 | 10,400 | 376 s |
| 7661/20000 = 0.38305 | contact | 1695/2983 | 19,696 | 585 s |
| 19151/50000 = 0.38302 | contact | 4245/7453 | 23,696 | 1104 s |
| 759/2000 = 0.3795 | power, β = 1/4 | 205/277 | 92,184 | 4268 s |
PREDICTIONS: P7Cell leaf counts all within prediction (leaves ≈ ∝ (r₀ − r*)^(-1/2)); P7Pow ≤ 50,000 leaves FALSIFIED (92,184), its stop trigger (fail at depth 30, > 2 h for facet 0) not hit.
FILES (Borsuk/agents/lean4/): p7lean/ — check_defs, sound1, sound2 (v1 checker), check_pow, sound_pow, pow_red, header_pow (v2), gen_cert.py, gen_pow.py (generators; ONLY0=1: facet 0), sym_expand.py (8 facets by S₄ × (d ↦ −d)), exactcheck*.py, build_check.py, assemble_pow.py, cert_*.txt, P7Cell_<tag>.lean + .axioms.txt, P7Pow_3795.lean + .axioms.txt, INTERFACE.md; assemble_settle_pow.py, obl/pow_route.txt, Borsuk4_Pow.lean + .axioms.txt, DEPMAP.md.
SIZE NOTE: cert_pow_759_2000.txt, P7Pow_3795.lean and Borsuk4_Pow.lean each hold the 7.7 MB certificate. Regenerable: f0_pow_759_2000.txt (1 MB) → sym_expand.py → cert → assemble_pow.py → assemble_settle_pow.py. Commit all or only f0 + scripts + .axioms.txt (orchestrator's choice).
NEXT (if re-tasked): Lean checkers for new five-contact rules below 0.3795 (p7cert R5 reduction, crux T4h). Any cell constraint affine in the squared distances fits the v2 pattern (per-vertex offsets cvec, extra multipliers); only the offsets and the cell definition change.
