# Open5 below 3/8 — the residual five-contact row R5 (agent open5)

Labels: **proved** (proof + fresh reviewer), **certified** (exact computation, named verifier), **numerical** (floating point, local search;
values are lower or upper bounds as stated). Setting as in low5/NOTE.md: K compact, diam K = 1, smallest ball B(0, √r), five affinely
independent contacts p_a, 0 = Σ λ_a p_a (λ > 0), Ω₅ = B(0, √r) ∩ ⋂ B(p_a, 1), d = dist(0, ∂ conv p) = min_m λ_m h_m.

## Short answer
1. **Theorem KKM (proved, reviewer NO GAPS after one wording fix; KKM.md).** For any fixed frame v_0..v_4 (power diagrams of the contacts;
   fans with a fixed rotation) with offsets chosen AFTER seeing K: the rule fails on K (every offset leaves a far pair in a closed cell)
   iff one offset b* puts a far pair of K into ALL five cells, iff it fails on a subset of at most 10 points. So set-dependent offsets have
   an exact finite failure criterion: an admissible blocking set of ≤ 10 points; and the rule works on every admissible K of a
   configuration iff no such blocking set exists (a contact-level, finite-dimensional statement).
2. **Theorem PowK (certified + reviewed; KKM.md).** At all twelve of low5's PowAll configurations (r = 0.3000000119 … 0.3705: near-regular,
   bulk, adversarial, deep rest DRq) an explicit exact 15-point set K* (diameter 1, five exact unit pairs, exactly the five contacts on the
   sphere, no 3-/4-contact representation) on which EVERY power diagram of the contacts — weights chosen after seeing K*, any tie-breaking —
   has a part of diameter 1. Certificates kkm/certx_pow_*.json, verifier kkm_verify.py (12 VERIFIED, also under python -O).
   Strengthens PowAll (configuration-dependent weights) and Petersen (regular contacts, ties only, r ≤ 0.32033): **power diagrams of the
   contacts are dead in R5 up to r = 0.3705, even with set-dependent weights.**
3. **Numerical: fixed frames with set-dependent apex are dead near r = 0.31.** At fr031 (r = 0.31, near-regular) kkm_block.py finds blocking
   sets at T = 1 (robust, score gap 0.002) for the Procrustes-aligned fan, the anti-aligned frame and five random rotations; atlases of 2–4
   random rotations (frame and apex chosen per K) are jointly blocked at τ ≥ 0.9945 (kkm_atlas.py). The rotation must depend on K.
   The aligned fan with set-dependent apex has room at r ≥ 0.345: τ = 0.995 (fr0345), 0.986 (adv0355), 0.980 (adv036), 0.978 (fr037),
   0.997 (drq03705) (local search; τ is a lower bound of the exact threshold).
4. **Numerical: a free apex cuts the union-bound failure 3–7×** (freeapex.py; Haar rotations, failure = no apex found by local search, an
   UPPER bound): low5's worst UB adversary ub_drq0372_w3 (r = 0.372): T = 0.999: E = 0.873, P(central fan bad) = 0.607, P(no apex works)
   ≤ 0.22; T = 0.99 (where UB fails, E = 1.317): ≤ 0.36. ub_adv036: 0.12 (T = 0.999), 0.22 (T = 0.99); ub_fa0345: 0.06; b0333_610: 0.027 (T = 0.99).
   By KKM a rotation fails with a free apex iff X holds a ≤ 10-point blocking set for it (one far pair per cell at a common apex).
5. **Falsified (numerical): contact-determined piecewise-convex rules of lens type.** E1: power diagrams with 15 sites (5 contacts + 10 lens
   sites at the lens points L_ab), best of all 4368 Petersen list colourings, any scanned weights: ≥ 1.06 at fr031 (lpd.py). Coarse zone
   colouring with set-dependent colours (zonecol.py, 15 zones): Ω₅ at fr031 contains antipodal pairs (e.g. directions ±(p̂_a + p̂_b − p̂_c −
   p̂_d)/√5, |⟨x̂, p̂_e⟩| ≤ 0.559 < 0.613 for all e), 83 zone conflicts, the pairwise-realizable conflict sets are not 5-colourable.
6. **Band B (running, AWS): dr5's certified power-diagram pipeline for r_B ≈ 0.374494 ≤ r ≤ 3/8** (COVERAGE_B.md case split, dr5 code read-only,
   outputs aws/bandB). Status in STATUS.md.

## Region map of R5 (what is known after this agent)
| region | power diagrams of the contacts | fixed frames, apex per K | fans per K (rotation + apex) |
|---|---|---|---|
| r ≤ 0.301 | — | — | proved (ub M1-T, contact-free) |
| near-regular 0.3 < r ≤ 0.32 (Petersen) | dead even per K (PowK, Petersen) | dead at fr031 (numerical) | E ≈ 0.004–0.06, room ≈ 10 % (numerical) |
| bulk / near-regular 1/3 ≤ r ≤ 0.345 | dead per K (PowK) | τ_al = 0.995 at 0.345 | room ≈ 8–15 % (low5 CEGAR) |
| 0.355 ≤ r ≤ 0.3705 | dead per K (PowK at 0.355, 0.36, 0.37, 0.3705) | τ_al 0.978–0.997 | numerical room |
| 0.372 ≤ r < r_B (DRq) | ≤ 0.9995 at 0.372, ≤ 0.987 from 0.373 (low5, contact-determined) | — | — |
| r_B ≤ r < 3/8 | certified if band B completes (dr5's rule family) | — | — |
Light configurations (small d) need SNAP with proved Open3/Open4 margins (low5 SHAPEMAP.md); they are not Open5-specific.

## Reading for the orchestrator
- Every contact-level rule family tested so far is either dead in the core (power diagrams: certified, even per K) or numerically dead near
  r = 0.31 (fixed frames with per-K apex). Only families whose ROTATION depends on K survive there. The only rigorous tool for those is the
  union bound (UB, parked); the free apex is a 3–7× better union-bound target than UB(1) on the worst known sets (point 4).
- KKM gives an exact, finite failure criterion for every "fixed frame + set-dependent offsets" rule: a uniform margin T for such a rule on a
  region of configurations is equivalent to "no admissible ≤ 10-point blocking set at level T", a finite-dimensional statement (44 real
  variables per configuration) that can be refuted exactly (as in PowK) or, in principle, certified.

## Suggested lines
- NOGO (proved/certified): "Set-dependent power diagrams of the contacts in Open5 — every weight vector chosen after seeing K fails, any
  tie-breaking: exact 15-point sets with five unit pairs at twelve configurations r = 0.3–0.3705 (Theorem PowK, kkm_verify.py; reviewer
  NO GAPS) — agents/open5/KKM.md".
- TREE/LEDGER tool: "Theorem KKM: fixed-frame rules with set-dependent offsets fail on K iff some ≤ 10-point subset blocks one offset in all
  five cells (proved, reviewed) — agents/open5/KKM.md".
- NOGO (numerical): "Fixed rotations with per-K apex at r = 0.31 (near-regular): blocked at T = 1 for 7 frames; atlases of 2–4 rotations
  jointly blocked at ≥ 0.9945 — agents/open5".
