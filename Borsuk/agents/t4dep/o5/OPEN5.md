# a research track bulk — set-dependent colourings: which families can be certified (agent a research track, review 0813 START 2)

Labels: **proved** (proof here + reviewer), **certified** (exact computation, named checker), **numerical** (floating point; a FEASIBLE
adversary witness gives a lower bound on a rule's threshold, i.e. an upper bound on its room; learner/optimiser values are upper bounds
of the best value on their pool; unchecked floating-point candidates are estimates only). Setting: low5/NOTE.md (K compact, diam K ≤ 1,
five contacts p_a on the sphere of radius √r, Ω₅ = B(0, √r) ∩ ⋂ B(p_a, 1)). A rule "works at level T" on K if every part has diameter < T.

## Short answer
1. The exact blockers of R086/R091/R092 (95 sets) do not constrain families with a free rotation: fans with rotation and apex per K
   split all of them, the worst at ≈ 0.905 (E1, numerical). They are the right admission test only for restricted selections.
2. **Lemma KKM′ (proved below; reviewer checked):** for ANY continuous contact-determined landscape g = (g_0..g_4) on Ω₅, the rule
   "choose a shift β per K, colour x by argmax_k g_k(x) + β_k" fails on K at level T with CLOSED classes iff one shift β* puts a far
   pair of K into each of the five closed classes — a witness of at most 10 points (+ the contacts). If every witness point wins its
   class strictly at β*, the witness defeats every tie-breaking too (as in open5's KKM(iii)). This covers fans with apex per K (g
   linear), power diagrams with weights per K, curved diagrams.
3. **Single landscapes look dead in the bulk (E3, numerical):** a CEGAR over landscapes g = frame + 30/80 Gaussian bumps at three
   configurations where every tested linear frame is blocked (fr031 r 0.31, nearreg0333 r 1/3, E1b r 0.3485): floating-point searches
   returned candidate witnesses (strict class margins 10⁻⁴) scoring ≈ 1 for each tested landscape (23–40 rounds each), while the
   learner's margin fell to 10⁻⁵ or its LP became infeasible.
4. **Finite atlases look promising (E2, numerical):** m regular fans with apex per K (rule: pick a fan and its apex after seeing K;
   failure witness ≤ 10m points). Greedy CEGAR atlases: τ_m (best joint-blocking level found; a lower bound on the atlas threshold) 1,
   0.993, 0.986, 0.980, 0.964, 0.967, 0.952, 0.953 at E1b (m = 1..8); 0.962 at m = 8 (fr031); 0.975 at m = 8 (nearreg0333). The search
   found no stronger blocker (a pool-and-combine adversary, atlas_adv2.py, stayed below: 0.948–0.962; 32-start rechecks of the final
   atlases, first batches: 0.940 E1b m 10, 0.963 fr031 m 9, 0.967 nearreg0333 m 10); the true thresholds are unknown, so the room
   (≤ 3–5 % with 8–10 frames) is an estimate. Two frames are not enough: the best of 40 random relative rotations R in {U, UR} gave
   τ_2 ≈ 0.988 with 6 starts but 0.993–1.000 on 24-start rechecks (atlas2opt.py; E1b and nearreg0333).
   **Candidate rule A8** (explicit, contact-determined): the 8 frames U(P)·M_j, j = 1..8 (U(P) = Procrustes-aligned regular frame,
   M_j fixed rotations learned at E1b; aws/o5tr/E1b_frames8.json), frame and apex chosen per K. Transferred to 35 other R5
   configurations r = 0.300–0.3745 (PowK, EQ+, AL-R5, D5 sets' configurations): best joint blockers found 0.954–0.986 (mean 0.967;
   > 0.98 only at E3, E4, E5, E6, r ≥ 0.3625), while the aligned frame alone is blocked (≥ 0.999) at 26 of them (atlas_transfer.py).
   A8 also splits every exact blocker at its own configuration (a8_admit.py: 70 small sets ≤ 0.707; crux5 0.90278 = the ceiling;
   b0333_610 0.921).
5. **Decision (methodological, not an impossibility theorem):** among the tested families with finite witnesses, only atlases (m ≥ 2–3)
   showed numerical room;
   excluding their witnesses means proving infeasibility of a 44m-dimensional (≥ 220 for m = 5) non-convex system, for which no exact
   method is known to this project (ESTIMATES: a piece-SAT relaxation needs piece size ≈ (1 − T)/4, i.e. ≥ 10⁹ pieces of Ω₅'s shell in
   4D; Shor/SDP relaxations lose the dimension 4, so they admit high-dimensional "solutions"; interval B&B is hopeless at that dimension;
   pairwise decompositions would need T above τ_2 ≈ 0.993–1; the 44m count describes this formulation, not a proved cost). Fans with a free rotation have no finite witness
   at all (Theorem NW, R091). Hence **no finite-witness computation known to this project can certify the Open5 bulk**; it needs an
   analytic argument (free-apex union bound with correlation
   control, open5 THEORY.md Conjecture F; or a packing bound "an admissible set hosts KKM witnesses for at most N(T) separated
   rotations"), or a new exact method for high-dimensional joint-blocking infeasibility.

## Lemma KKM′ (proved; generalises open5's Theorem KKM from linear to arbitrary continuous landscapes)
Let Ω ⊂ ℝ⁴ be compact, K ⊆ Ω compact, g_0..g_4 continuous on Ω, A_k(β) = {x ∈ Ω : g_k(x) + β_k = max_l (g_l(x) + β_l)} (closed classes).
Say β fails if some A_k(β) contains x, y ∈ K with |x − y| ≥ T. Then every β ∈ ℝ⁵ fails iff some β* has a far pair of K in every A_k(β*).
(⇐) Given β, take k maximising β_k − β*_k. For x ∈ A_k(β*) and every l: g_k(x) + β_k = g_k(x) + β*_k + (β_k − β*_k) ≥ g_l(x) + β*_l +
(β_l − β*_l) = g_l(x) + β_l, so A_k(β) ⊇ A_k(β*), which holds a far pair. (⇒) F_k = {β : A_k(β) holds a far pair} is closed (limits of
far pairs in K are far pairs, and the argmax condition is closed by continuity). Put β = Mλ, λ in the standard simplex Δ, M > 5·osc(g)
with osc(g) = max_{x,k,l} (g_l(x) − g_k(x)). If λ lies on the face Δ_I (λ_k = 0 for k ∉ I), some i ∈ I has λ_i ≥ 1/5, so g_i(x) + β_i ≥
g_i(x) + M/5 > g_k(x) + β_k for all k ∉ I and all x: A_k(β) = ∅, β ∉ F_k. Let H_k = {λ ∈ Δ : Mλ ∈ F_k} (closed). Since the F_k cover
ℝ⁵, Δ_I ⊆ ⋃_{i∈I} H_i for every face; the KKM lemma gives λ* ∈ ⋂_k H_k; β* = Mλ*. ∎
Consequence: rules of this form have exact finite failure witnesses (at most 10 endpoints + the contacts, which carry g). The lemma is
about closed classes (worst-case tie-breaking): with g ≡ 0 and K = two far points every shift fails with closed classes although a
tie-breaking separates them; a witness whose points win their classes strictly at β* defeats every tie-breaking.

## E1 — admission (o5/blockers.py, o5/adm.py, o5/adm_summary.py; results aws/o5adm/)
Prediction: FAN < 0.95 on every blocker (held). Result: COL (best 5-colouring found by SAT bisection in floating point; its max
monochromatic distance re-checked in exact arithmetic — an exact UPPER bound of β₅; optimality not certified) / FAN
(rotation + apex per K) / PD (5-cell affine-max diagram per K), max monochromatic distance:
| blockers | n | COL | FAN | PD |
|---|---|---|---|---|
| R091/R092: PowK 13, open5 d5 AL/EQ 21, AL-R5 9, EQ+ 24, ATLAS2 3 | 15–25 | 0.50–0.69 | = COL | = COL |
| low5 crux5_r333 (certified ceiling 0.90277) | 48 | 0.902784 | 0.902784 | 0.902784 |
| low5 b0333_610 (β₅ ≥ 0.87 DRAT) | 610 | 0.871968 | 0.905093 | 0.905093 |
| low5 ub_nr0333 | 425 | 0.812218 | 0.818790 | 0.818790 |
| the other 22 low5 sets | 200–2119 | < 0.8 | < 0.81 | < 0.81 |
Decision taken: FAN admitted; generalise via certifiable restrictions (E2, E3). The E2 atlases also pass the blockers at their own
configurations (atlas_admit.py: 0.50–0.68).

## E2 — finite fan atlases (o5/atlas_cegar.py; aws/o5ac/)
Adversary: open5's kkm_atlas (SLSQP joint blocking of all frames, 8 starts); learner: best fan on the adversary's union set. Prediction
was τ ≥ 0.99 at m = 10 (route not viable); the search found no blocker at that level beyond m = 5 (τ_7 = 0.952 at E1b), so the
prediction is not supported. Named decision "τ ≤ 0.97 at m ≤ 10 ⇒ fund certification" is triggered, but see Short answer 5: no exact
method is known to fund. Transfer test (atlas_transfer.py, E5): DONE, see Short answer 4 (A8). Named E5 decision: "τ ≤ 0.98 at every target ⇒ uniform
candidate; τ ≥ 0.99 at most targets ⇒ configuration-local": neither — A8 is uniform up to 0.986 (35 configurations); a multi-configuration
CEGAR (atlas_multi.py, E7) is improving it.

## E3 — shifted landscapes (o5/kkmrule.py; aws/o5kr2/)
Prediction: dead (τ stays 1). Result as predicted (Short answer 3). Decision: single-landscape rules (the tested classes) are parked in
the bulk; reopen trigger: an exact refutation of ALL landscapes (SMT over overlapping admissible sets — needs
sets sharing points, since a landscape is free on disjoint sets) or a landscape family the E3 adversary cannot block at τ = 1.

## E6 — contact-free atlases near r = 0.3 (atlas_cegar.py free:r; aws/o5free/)
Every set of diameter ≤ 1 in B(0, √r) (no contacts): τ_2 = 1.0 at r = 0.302, 0.305, 0.31; τ_6 = 0.983, 0.986, 0.990 (8 starts).
Named decision "margin ≥ 2 % at r ≥ 0.305 with m ≤ 4 ⇒ try a certified contact-free atlas theorem extending M1-T": not met — PARKED
(reopen: an atlas with τ_4 < 0.98 at r ≥ 0.305).

## Files (Borsuk/agents/t4dep/o5/)
blockers.py, adm.py, adm_summary.py, atlas_cegar.py, atlas_adv2.py, atlas_admit.py, atlas_transfer.py, atlas2opt.py, atlas_recheck.py,
atlas_multi.py, a8_admit.py, kkmrule.py, e4_smt.py, e4_verify.py; ext/ = copies of
open5's kkm_atlas.py (contact count generalised), kkm_block.py, geom5.py. Blocker copies for remote: [local file] (gitignored).
