# a research track upper residual: the aligned fan with per-K apex (agent a research track)

Labels: **proved** (proof + fresh reviewer), **certified** (exact rational computation, two independent verifiers), **numerical**.
Setting as open5 (KKM.md, KKM_ALIGNED.md): five contacts p_t, |p_t|² = R, 0 = Σλ_t p_t (λ > 0), model H = {Σx = 0} ⊂ ℝ⁵,
U_t = e_t − 𝟙/5. FS_al = Procrustes-aligned regular fan of the contacts, apex (offsets) chosen after seeing K. R5 = low5's residual
(NOTE.md §4): five-contact configurations with 0.301 < r < r_B minus the two SNAP strips and, for r > 77/208, the T4h′ covers (frontier.py
in_DRp); for 0.301 < r < 0.369 every five-contact configuration is in R5. d = dist(0, ∂conv p).

## Decision (brief): FAILURE — FS_al cannot be certified on [0.345, r_B)
**Theorem AL-R5 (certified).** At eight five-contact configurations of R5 with R ≈ 0.3485 … 0.3705 (exact rational R in each file) there is
an exact 15-point set K* (diameter 1, exactly the five contacts on the sphere) on which FS_al — every apex, every tie-breaking — has a part of
diameter 1. Hence FS_al has no uniform margin on any part of R5 containing one of these configurations: not on R5 ∩ [0.345, r_B), and not
on R5 ∩ [r₁, r_B) for any r₁ ≤ 0.3705 (the DRq witness has R ≈ 0.370500000059 > 0.3705). It is NOT claimed that FS_al fails at every radius.
| certificate | R | d | λ_min | R5 |
|---|---|---|---|---|
| certs/al_cont_d0.140.json | ≈ 0.348475 | 0.140 | 0.199 | yes (r < 0.369) |
| certs/al_front_d0.14.json | ≈ 0.349765 | 0.140 | 0.200 | yes |
| certs/al_cont_d0.100.json | ≈ 0.357786 | 0.100 | 0.175 | yes |
| certs/al_cont_d0.060.json | ≈ 0.359482 | 0.060 | 0.123 | yes |
| certs/al_cont_d0.040.json | ≈ 0.364296 | 0.040 | 0.119 | yes |
| certs/al_front_d0.04.json | ≈ 0.365960 | 0.040 | 0.120 | yes |
| certs/al_front_d0.03.json | ≈ 0.369273 | 0.030 | 0.121 | yes (r − d² < 0.369: no SNAP strip) |
| certs/al_drq_03705.json | ≈ 0.370500000059 | 0.025 | 0.120 | yes: DRq (r > 77/208), exact check drq_exact.py |
| certs/al_cont_d0.020.json | ≈ 0.370663 | 0.020 | 0.131 | NO (Lemma P / direct T4h′ cover): not counted |
Each certificate: contacts on |p|² = R, λ > 0, contacts pairwise ≤ 1; ten points strictly inside the ball, within 1 of every contact,
pairwise ≤ 1; unit pairs x_s, y_s strictly inside cell s of U for one offset b*; and M = Σ_t p_t U_tᵀ symmetric positive definite on H,
so by **Lemma AL′** (THEORY.md: tr(QM) ≤ tr M with equality only at Q = id) the FS_al frame is exactly U. Theorem KKM (iii) finishes.
Verifiers: kkm_verify_gen.py (Fractions) and kkm_verify_gen2.py (integers, independent code; both require T2 = 1 and check shapes): 9/9
each under python -O; mutate.py: 14 mutations rejected by both (incl. the reviewers' midpoint/T2 = 1/4, 6th-coordinate and JSON-number examples). R5 membership: r5member.py (float, low5's in_DRp) and drq_exact.py (exact) agree.
Pipeline: joint.py (frame fixed to U WLOG by Lemma AL′'s polar normal form; SLSQP over contacts + offsets + 10 points, analytic
Jacobians), run_cont.py / run_seed.py / run_drq.py (searches), cert_gen.py (exact contacts p_t = A′U_t − c with A′ = ΠSΠ rational
symmetric and c the exact circumcentre; rational unit pairs).

## Stronger: every canonical regular-fan selection fails on the upper residual (Theorem EQ+, certified; Lemma EQ+ proved)
At an S3×S2-symmetric configuration (contacts {0,2,4} and {1,3} orbits) exactly four regular frames are invariant (Lemma EQ+, THEORY.md);
an equivariant frame selection (FS_al included) must pick one of them. All four have exact blockers at each of five R5 configurations (for
every equivariant rule and each configuration there is an admissible K, depending on the selected frame, that defeats it; no common K is
claimed; these need not be the only such configurations):
| set | R | d | λ_min |
|---|---|---|---|
| certs/eq/E1b_cert_*.json | ≈ 0.3485 | 0.100 | 0.160 |
| certs/eq/E2_cert_*.json | ≈ 0.3565 | 0.083 | 0.142 |
| certs/eq/E3_cert_*.json | ≈ 0.3625 | 0.030 | 0.141 |
| certs/eq/E5_cert_*.json | ≈ 0.3686 | 0.020 | 0.133 |
| certs/eq/E6_cert_*.json | ≈ 0.3700 | 0.012 | 0.130 (light; outside both SNAP strips by exact check) |
(E4, R ≈ 0.37445, d = 0.01, is in a SNAP strip: not counted.) verify_sym.py (explicit frame list) and verify_sym2.py (integers; frame
regular and G-invariant as a set; four frames different modulo a common positive factor per configuration); both require T2 = 1 and exit
with status 1 on an incomplete configuration group: 24/24 each; mutate_sym.py: all 14 mutations and the scaled-copies group test rejected.
This extends open5's Theorem EQ (D5 configurations; last witness R = 8523/25000 = 0.34092) to R ≈ 0.3700. Across the S3×S2 scan (symscan.py, 12 radii, 920
grid configurations, remote) the three non-aligned invariant frames were blocked at EVERY configuration (numerical); the aligned one is
the binding frame.

## Also certified: the 2-frame atlas {FS_al, power diagram} with per-K choice fails (Theorem ATLAS2)
Rule: after seeing K choose EITHER the aligned fan U OR the power diagram of the contacts (frame v_t = p_t), and its offsets. By KKM (iii)
applied to each frame it fails on K* = contacts ∪ B_0 ∪ B_1 when B_0 (10 points, unit pairs strictly inside the cells of U for one offset)
and B_1 (the same for the power frame) form an admissible union (all 25 points pairwise ≤ 1). Exact witnesses (joint2.py → cert_atlas.py):
| certificate | R | d |
|---|---|---|
| certs/atlas/atlas_d0.10.json | ≈ 0.357676 | 0.100 |
| certs/atlas/atlas_d0.06.json | ≈ 0.359416 | 0.060 |
| certs/atlas/atlas_d0.03.json | ≈ 0.367330 | 0.030 |
All in R5 (0.301 < R < 0.369). verify_atlas.py (Fractions) and verify_atlas2.py (integers, independent; both check the ordered labels ['U', 'contacts']): 3/3 each under
-O; mutate_atlas.py: 12 mutations rejected by both. Numerical: the best-found 2-atlas frontiers (0.3577 / 0.3594 / 0.3673 at d ≥ 0.10 /
0.06 / 0.03) are close to the best-found FS_al frontiers (0.3578 / 0.3613 / 0.3693); the true difference is not bounded.

## Numerical: largest radii where FS_al blockers were found, and fixed rotations in general
- FS_al frontier (largest r FOUND with a T = 1 blocker; local joint search, so lower estimates of the true frontier): at d ≥ 0.14: 0.3498; 0.13: 0.3504; 0.12: 0.3527; 0.10: 0.3578; 0.08: 0.3589;
  0.06: 0.3613; 0.04: 0.3660; 0.03: 0.3693; 0.02: 0.3724; 0.01: 0.3748; 0.005: 0.3751 (the light configurations found resemble a unit
  regular tetrahedron with one split vertex). The found configurations at d ≥ 0.02, 0.01, 0.005 are NOT in R5 (T4h′ covers; SNAP strip; the last two have r ≥ r_B), checked
  with r5float.py (float, low5's in_DRp).
- Inside DRq (r > 77/208, η_m ≥ H(r) + 0.001, λ_min ≥ λ*(r) + 0.001, d ≥ 0.014; run_drq.py, continuation chain drqchain.sh, five seeds
  + 30 hops per radius): blocked at R ≈ 0.3705 (certified); best τ found 0.99607 (0.371), 0.98826 (0.3715), 0.98193 (0.372), 0.97838 (0.3725),
  0.97531 (0.373), 0.97071 (0.3735), 0.96661 (0.374), 0.96507 (0.3742), 0.96358 (0.3744), 0.96292 (0.37449) (lower estimates of the
  thresholds). The restricted DRq search found no T = 1 blocker at these ten radii: this suggests, but does not show, that FS_al has room
  on DRq ∩ [0.371, r_B); not certified (9-dimensional configuration B&B with a 44-variable inner problem; low decision value, see below).
- Fixed rotations (any regular fan QU, apex per K; rotblock.py, rotnear.py, rotsearch.py, rotrecheck.py; remote): at E1b, E2, E3 (R ≈ 0.3485,
  0.3565, 0.3625; d = 0.10, 0.083, 0.03) every sampled rotation is blocked within numerical tolerance (best-found τ ≥ 0.999999) — 400 Haar
  + 200 near-aligned (ε = 0.01–0.2) each, 16 starts; the eleven E1b values and the one E3 value below 1 − 10⁻⁶ were rechecked with 96
  starts and reached 1 to six decimals; two E1b values equal to the cutoff 0.999999 were not rechecked; plus 4 Nelder–Mead searches each
  (64-start rechecks → 1). So no fixed rotation, canonical or not, was found that works there: frame
  selection appears dead at these R5 configurations, i.e. the rotation probably has to depend on K (CONJECTURE from finitely many samples;
  an exact all-rotation statement would need a covering of O(4), and the rigid-structure mechanism is too weak, see below). At E5
  (0.3686) three near-aligned rotations keep best-found τ ≥ 0.99998 after rechecks. At the non-symmetric fat FS_al frontier configuration
  front_d0.14 (R ≈ 0.3498) one Haar rotation keeps best-found τ = 0.9971 after a 96-start recheck: that is only a lower estimate of τ, so
  its margin is at most ≈ 0.29 % and is not shown to be positive.

## Mechanism (numerical anatomy, mech.py)
- The fat blocker examined at front_d0.14 (R ≈ 0.3498): apex |c| = 0.002; all ten points within 1.8° of the five edge-midpoint directions
  m_{t,t+1} ∝ −(U_t + U_{t+1}) at |x − c|² = 0.300–0.304: a slightly perturbed Petersen five-cycle structure of open5's Lemma PB at the
  CRITICAL radius √(3/10) of the central fan (critical chords have length exactly 1 there). Heuristic (not proved: the perturbation from
  the rigid structure to strict cells is the tolerance problem of Lemma PB): FS_al fails when the five points √(3/10)·m_{t,t+1} fit into
  Ω5; the contacts are bent (keeping the Procrustes frame U) so that each p_t reaches m_{t−1,t} and m_{t,t+1} (angle ≤
  arccos((r − 0.7)/(2√(0.3r))) ≈ 122.7° at r = 0.35 instead of 127.8° in the regular position).
- Light blocker (DRq, R ≈ 0.3705): its configuration resembles a unit regular tetrahedron with one split vertex (|p_0 − p_4| = 0.23,
  seven contact distances within 10⁻⁴ of 1, none equal to 1), apex shifted (|c| = 0.044); the light configurations found approach r = 3/8
  as the split closes (d → 0), where SNAP strips and T4h′ take over (observation from the searches, not a classification).
- The blockers examined at E1b and E2 (aligned frame) resemble deformed Petersen-type structures around a shifted apex: E1b |c| = 0.085, |x − c|² = 0.300–0.310, directions
  1–14° from m_xy; E2 |c| = 0.21, |x − c|² = 0.29–0.36, 5–30°, fifteen cross and fifteen point–contact squared distances ≥ 0.99.
  The RIGID critical structure does not seem to explain the blocking of all rotations: at E2 the free-apex search (best of the 27 Lemma-PB
  structures; petfit2.py, local optimisation) FOUND a strict fit inside Ω5 for 6 of 40 Haar rotations (non-fit of the other 34 is not
  certified; aligned frame: best-found margin −0.095), and the direct apex-0 evaluation (petfit.py, float) gives a strict fit for 0.14 % of
  20,000. So no simple covering proof of "every rotation is blocked" via rigid structures is in sight (numerical).

## What this decides
- Decided (certified): FS_al has no uniform margin on R5 ∩ [0.345, 0.3705] (nor on any part of R5 containing a witness); every canonical
  (equivariant) regular-fan selection with apex per K fails at five R5 configurations with R ≈ 0.3485 … 0.3700 (and, by open5, at
  0.3125 … 0.34092). With PowK (power diagrams of the contacts: exact T = 1 witnesses up to R ≈ 0.3705, and a margin ≤ 1.7·10⁻⁵ at
  R = 6224347/16777216 ≈ 0.3709999919), the canonical regular fans and the power frame — the fixed-frame families tried so far — have no uniform margin on the upper
  residual up to ≈ 0.37 (other, non-regular canonical frames are not covered).
- Decided (certified): the simplest K-dependent extension, choosing per K between FS_al and the power diagram, also has no uniform margin
  on R5 (witnesses at R ≈ 0.3577, 0.3594, 0.3673).
- Open: symmetry-breaking contact-chosen rotations (numerically blocked wherever tested at E1b/E2/E3; not excluded) and K-dependent
  rotations (fans per K; agent fanwit excludes a general all-level witness-size bound, not a bound at near-unit levels). If a finite atlas
  of m frames with per-K choice fails on K (closed cells), K contains a blocker for every frame — at most 10m points besides the contacts,
  with an admissible union; strict blockers suffice against every tie-breaking — the natural next finite-witness family.
- FS_al on DRq ∩ [0.371, r_B) (no blocker found there) would shrink Open5 only to (0.301, 0.371); on the rest the certified failures concern
  the named families (FS_al, canonical regular fans, power diagrams, the 2-atlas); symmetry-breaking and K-dependent rotations are not
  excluded, and K-dependent rotations are the main remaining candidates (conjecture) — so certifying FS_al there does not cross a decision
  threshold (not attempted).

## Suggested lines
- NOGO (certified): "Aligned regular fan, apex per K (FS_al) on the upper residual — exact KKM witnesses inside R5 at R ≈ 0.3485 … 0.3705
  (fat d = 0.14 at ≈ 0.3485/0.3498; DRq at ≈ 0.370500000059); Lemma AL′ (M symmetric PD ⇒ frame U) — agents/open5b/NOTE.md".
- NOGO (certified): "Every canonical (S3×S2-equivariant) regular-fan selection, apex per K, fails at R5 configurations R ≈ 0.3485, 0.3565,
  0.3625, 0.3686, 0.3700 (Lemma EQ+: exactly four invariant frames; 20 exact witnesses) — extends Theorem EQ from 0.34092 —
  agents/open5b/THEORY.md".
- NOGO (numerical): "Fixed rotations (any regular fan, apex per K) at R5 configurations R ≈ 0.3485, 0.3565, 0.3625: all 600 sampled
  rotations per configuration blocked at T = 1 within numerical tolerance (best-found τ ≥ 0.999999) — suggests (conjecture) that the
  rotation must depend on K there".
- NOGO (certified): "Per-K choice between the aligned fan and the power diagram of the contacts (2-frame atlas, offsets per K) — exact
  25-point witnesses in R5 at R ≈ 0.3577, 0.3594, 0.3673 — agents/open5b/NOTE.md".
- TREE (numerical): "FS_al: no T = 1 blocker found on DRq at ten radii 0.371 … 0.37449 by local search (best-found τ = 0.996 … 0.963, lower
  estimates of the thresholds); observed blockers: perturbed or shifted-apex Petersen-type structures at radius ≈ √(3/10) (fat) and
  configurations resembling a unit tetrahedron with one split vertex (light)".

## Review
- 2026-12-03 ≈06:28 UTC, fresh reviewer (A Lemma AL′, B FS_al certificates, C R5 membership, D Lemma EQ+, E EQ+ certificates, F scope):
  GAPS only in verifier guarantees and wording, all certificates valid: A OK, C OK, D OK; B/E: verifiers accepted 0 < T2 ≤ 1 (midpoint
  example), gen2 lacked a shape check, sym2 grouped unscaled frames and incomplete groups did not fail; F: the DRq witness has
  R ≈ 0.370500000059 > 0.3705, EQ+ quantifiers (K depends on the frame), radii are rounded. All fixed 06:30 (see STATUS).
- 2026-12-03 ≈06:50 UTC, second fresh reviewer: verifier fixes, E5/E6 (membership exact), THEORY step (iv) OK; GAPS: JSON numbers were
  decoded as floats before the exact T2 test ("T2": 0.99999999999999999 accepted) and NOTE/THEORY overclaims (r < 0.369 without 0.301 <,
  rounded radii, "exactly at five", frontier/τ wording, recheck threshold, "seven contact distances = 1", PowK at 0.371, fanwit's
  witness-bound scope, "must depend on K"). FIXED ≈06:55: all verifiers parse JSON numbers exactly (parse_float = parse_int = Fraction;
  mutation "T2 as JSON number" rejected everywhere); wording corrected as quoted by the reviewer.
- 2026-12-03 ≈07:05 UTC, third fresh reviewer: exact JSON parsing OK (all six verifiers reject raw-number T2; own adversarial inputs
  rejected), ATLAS2 argument and certificates OK (no geometric gap); GAPS: verify_atlas2.py did not check the frame labels (label-only
  mutation accepted), NOTE counts/wording (mutation counts, recheck sentence, "buys almost nothing", "numerically ALIVE", "fits for only
  15 %", ≈ radii, PowK radius 6224347/16777216, 0.37449, finite-atlas witness wording, "every rule family tried so far is dead").
  FIXED ≈07:10: verify_atlas2.py requires ['U', 'contacts'] (mutation added, rejected by both); wording as quoted.
- 2026-12-03 ≈07:08 UTC, fourth fresh reviewer: verify_atlas2 label check OK (12/12 mutations rejected, 3/3 + 3/3); all listed wording fixes
  present, no proved/certified overclaim; GAP (numerical wording only): the section title "where FS_al stops failing" and "blockers =
  … split-vertex unit tetrahedra" read as a known boundary / a classification. FIXED ≈07:10 ("largest radii where blockers were found";
  "resembles").
- 2026-12-03 ≈07:08 UTC, fifth fresh reviewer (wording only): both fixes OK; no certified/proved overclaim; one remaining phrase
  ("Symmetric (EQ+) blockers are DEFORMED Petersen-type structures") read as a classification — FIXED ("The blockers examined at E1b and E2
  resemble …"). Certified and proved content: reviewed without gaps (reviews 1–5).
