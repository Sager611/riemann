WORKING
2026-12-02 20:11 UTC
Role (review 1617, START 1; orchestrator 18:4x): independent falsifier of the full-row attempt on Open3 (central simplex fans + union bound UB(1)); post exact large-E adversaries for agent ub (ub_adversaries.md). Current claim: NO counterexample to UB(1) on the Open3 row in sight — the extremal structure is the exact family X_0(r) with E_1 ≤ 0.40 (r = 1/3); every alternative tested (mixtures, 3-parameter lens families, continuum blocking) stays below it.

RESULTS — Open3 falsifier phase (2026-12-02)
- NUMERICAL (exact compact family; ub_adversaries.md §1, star_family.py, x0r_points.py): X_0(r) = {p, q, r} ∪ S_p(r) ∪ ∂Cap(−p̂, θ_r/2) (θ_r = 2 arcsin(1/(2√r))) is admissible on the whole row; E_1 = q*(θ_r) + s*(θ_r) = 0 / 0.007 / 0.028 / 0.068 / 0.140 / 0.235 / 0.333 / 0.400 at r = 0.30 / 0.305 / 0.31 / 0.315 / 0.32 / 0.325 / 0.33 / 1/3 (exact per-sample tests, 50,000 directions). At r = 1/3 = contact star: E_1 = 0.405 ± 0.003 (star_exact.py, 40,000 Haar fans). Best known row profile; ≈ 300 (r − 0.3)² near 0.3.
- EXACT (elementary; ub_adversaries.md §1): at r = 1/3 a diameter-1 cap sphere fits the contacts only centred at −p̂, −q̂ or −r̂; two cap spheres or two full corner stars never coexist; for r < 1/3 the full cap excludes every partner point of q and r. 
- NUMERICAL, P-MIX HOLDS (atoms_search.py; 6 spheres × 60 patches, 2,000 training fans, 12 restarts seeded with two contacts, swap local search): best = X_0(r) at one contact at r = 0.31, 0.32, 0.325, 0.33, 1/3; mixed restarts lower (e.g. 0.27 vs 0.37 at 1/3).
- NUMERICAL, 3-parameter families (lens_family.py; X_c = contacts ∪ B(c, ½) ∩ Ω₃, antipodal chord family through c): E_1 rises to the star as c → −p̂/√12 (0.24 / 0.27 / 0.31 / 0.35 at |c| = 0.25 / 0.27 / 0.28 / 0.286); other directions lower (≤ 0.21). Interior chords have angles > 120° and are rarely captured.
- NUMERICAL, continuum blocking: rot_block.py stuck at fresh P(good) 0.80–0.93; stuck_check.py: 24–28 of 30 good rotations unblockable by any admissible point or pair. E(0.999) ≤ 0.253 on all earlier hard sets. Report: falsifier_fans.md.
- CERTIFIED (exact, DRAT, independent re-check tstar_check.py): T* ≥ 0.902793 at r = 1/3 (46 points; sets/tstar_r333.npy, out/tstar_r333_cert.json); 0.897478 (39), 0.87208 (15). Crosses SNAP's thresholds (ledger).
- CERTIFIED independent check of open3's Lemma X counterexample (x_check.py).
- CERTIFIED independent checks (2026-12-02 20:09 UTC; check_low5.py, check_low5_star.py) of low5's exact adversaries at r = 0.372: ub_drq0372(_w3).json admissible, E_0.99 = 1.160 / 1.226 (NUMERICAL; UB with a 1 % margin fails there); star2_drq0372.json admissible with exactly 354 unit pairs, E_1 = 0.779.
- PROVED (elementary, in open3b/UB.md): shell bound ρ(T) = √(T² − 5R²/9) − 2R/3 (0.5178 at T = 1); rim lemma (capturable diametral pairs come from rims and corners of K ∩ S(0, R)).
- FIXED: Haar sampler (QR sign fix, 17:55) and machine-dependent SVD simplex (15:20) — closed-form simplex everywhere.

PREDICTIONS (written before the runs) → outcome
- P-ROT (no full block, P(good) ≥ 0.5): HOLDS. P-CF (no fan barrier at 0.95): HOLDS. P-T*: HOLDS (0.9036). P-T*(r): partly FALSIFIED.
- P-MIX (19:35): HOLDS (above).
- P-M3C (written 2026-12-02 20:11 UTC, before the AWS runs; for agent ub's M3 = UB(1) up to r = 3/8): continuum partial corner stars (atoms5.py: partner caps S(p_a, 1) ∩ Ω of every contact, 80 patches each, greedy + restarts + swaps, 2,000 training / 6,000 fresh Haar fans) give fresh E_1 ∈ [0.80, 1.0) on low5's DRq contacts at r = 0.372 (low5's finite set: 0.78) and ∈ [0.6, 1.0) on the regular tetrahedron / regular simplex contacts at r = 3/8. Falsifier (decisive for M3): fresh E_1 ≥ 1 (6σ) at r ≤ 3/8 → exact rational version + report 'UB(1) fails below 3/8'. Trigger: 4 configurations × 1 run, 2 h measured.
- P-SYM (18:27; continuum Π-rotation family not blocked, coverage ≤ 90 %): FALSIFIED in spirit by open3b's gap-filling adversary (98.9 % coverage; Lemma SYM dropped by open3b 18:57); my SAT runs reached 93.6 % and were stopped 20:00 (no decision left).
- P-FF (CEGAR family size 40–400 at T = 0.99): UNDECIDED, stopped 20:00 — FF route declared infeasible by open3b (box sizes ~10⁻³, CERT.md). Measured: random families blocked up to 14 members (T = 0.99) / 12 (T = 0.999); the 36-family is 'UNSAT among candidates' at T = 0.999 with a 28-fan solver core (evidence only); at T = 0.99 round 0 undecided after 3.7 h.
- P-LB (Lemma B at ε = 0.01 survives the band CEGAR to 20,000 points; crux's pre-named stop): running, 18,400–18,800 points at 4.8 h, no UNSAT, no STALL (kill points g ≈ 0.9988–0.9991 every round). Trigger: 25,000 points or 8 h (≈ 23:20 UTC).

EARLIER RESULTS (kept): barriers B1–B7, Theorem E, Corollary E1 (PROVED, reviewed; barriers.md, thmE.md); band barrier ε = 0.05 for Lemma B (CERTIFIED, 391 points); R5 β₅ ≥ 0.96999 (CERTIFIED); details in t3_crux.md, pair_r5.md, profile.md.

FILES (cex4/): ub_adversaries.md (for ub), falsifier_fans.md (verdict), star_family.py, star_exact.py, x0r_points.py, atoms_search.py, lens_family.py, qstar_check.py, ub_eval.py, ub_max(2).py, rot_block.py, stuck_check.py, pirot_csp.py; T*: crux_beta.py, cert_tstar.py, tstar_check.py; FF: block_csp.py, ff_cegar.py, ff_core.py, block_check(_machine).py; data sets/ (X0r_*.npy, star_p0_*.npy, tstar*), out/, aws/.

NEXT: (1) P-LB to its trigger, then report (UNSAT ⇒ exact band_cert certificate; else record survival + crux's 'not COL' reading); (2) falsification-test ub's M1/M2 lemmas on the Open3 row when M1.md appears (exact chord families of X_0(r)); (3) re-check any certificate others export (DRAT).
