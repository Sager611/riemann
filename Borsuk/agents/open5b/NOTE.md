# Open5 upper residual: the aligned fan with per-K apex (agent open5b)

Labels: **proved** (proof + fresh reviewer), **certified** (exact rational computation, two independent verifiers), **numerical**.
Setting as open5 (KKM.md, KKM_ALIGNED.md): five contacts p_t, |p_t|² = R, 0 = Σλ_t p_t (λ > 0), model H = {Σx = 0} ⊂ ℝ⁵,
U_t = e_t − 𝟙/5. FS_al = Procrustes-aligned regular fan of the contacts, apex (offsets) chosen after seeing K. R5 = low5's residual
(NOTE.md §4): five-contact configurations with 0.301 < r < r_B minus the two SNAP strips and, for r > 77/208, the T4h′ covers (frontier.py
in_DRp); for r < 0.369 every five-contact configuration is in R5. d = dist(0, ∂conv p).

## Decision (brief): FAILURE — FS_al cannot be certified on [0.345, r_B)
**Theorem AL-R5 (certified).** At eight five-contact configurations of R5 with R = 0.3485 … 0.3705 there is an exact 15-point set K*
(diameter 1, exactly the five contacts on the sphere) on which FS_al — every apex, every tie-breaking — has a part of diameter 1.
| certificate | R | d | λ_min | R5 |
|---|---|---|---|---|
| certs/al_cont_d0.140.json | 0.348475 | 0.140 | 0.199 | yes (r < 0.369) |
| certs/al_front_d0.14.json | 0.349765 | 0.140 | 0.200 | yes |
| certs/al_cont_d0.100.json | 0.357786 | 0.100 | 0.175 | yes |
| certs/al_cont_d0.060.json | 0.359482 | 0.060 | 0.123 | yes |
| certs/al_cont_d0.040.json | 0.364296 | 0.040 | 0.119 | yes |
| certs/al_front_d0.04.json | 0.365960 | 0.040 | 0.120 | yes |
| certs/al_front_d0.03.json | 0.369273 | 0.030 | 0.121 | yes (r − d² < 0.369: no SNAP strip) |
| certs/al_drq_03705.json | 0.370500 | 0.025 | 0.120 | yes: DRq (r > 77/208), exact check drq_exact.py |
| certs/al_cont_d0.020.json | 0.370663 | 0.020 | 0.131 | NO (Lemma P / direct T4h′ cover): not counted |
Each certificate: contacts on |p|² = R, λ > 0, contacts pairwise ≤ 1; ten points strictly inside the ball, within 1 of every contact,
pairwise ≤ 1; unit pairs x_s, y_s strictly inside cell s of U for one offset b*; and M = Σ_t p_t U_tᵀ symmetric positive definite on H,
so by **Lemma AL′** (THEORY.md: tr(QM) ≤ tr M with equality only at Q = id) the FS_al frame is exactly U. Theorem KKM (iii) finishes.
Verifiers: kkm_verify_gen.py (Fractions) and kkm_verify_gen2.py (integers, independent code): 9/9 each under python -O; mutate.py:
11 mutations rejected by both. R5 membership: r5member.py (float, low5's in_DRp) and drq_exact.py (exact) agree.
Pipeline: joint.py (frame fixed to U WLOG by Lemma AL′'s polar normal form; SLSQP over contacts + offsets + 10 points, analytic
Jacobians), run_cont.py / run_seed.py / run_drq.py (searches), cert_gen.py (exact contacts p_t = A′U_t − c with A′ = ΠSΠ rational
symmetric and c the exact circumcentre; rational unit pairs).

## Stronger: every canonical regular-fan selection fails on the upper residual (Theorem EQ+, certified; Lemma EQ+ proved)
At an S3×S2-symmetric configuration (contacts {0,2,4} and {1,3} orbits) exactly four regular frames are invariant (Lemma EQ+, THEORY.md);
an equivariant frame selection (FS_al included) must pick one of them. All four are blocked exactly at four configurations of R5:
| set | R | d | λ_min |
|---|---|---|---|
| certs/eq/E1b_cert_*.json | 0.3485 | 0.100 | 0.160 |
| certs/eq/E2_cert_*.json | 0.3565 | 0.083 | 0.142 |
| certs/eq/E3_cert_*.json | 0.3625 | 0.030 | 0.141 |
| certs/eq/E5_cert_*.json | 0.3686 | 0.020 | 0.133 |
(E4, R = 0.37445, d = 0.01, is in a SNAP strip: not counted.) verify_sym.py (explicit frame list) and verify_sym2.py (integers; frame
regular and G-invariant as a set; four different frames per configuration): 20/20 each; mutate_sym.py: all mutations rejected.
This extends open5's Theorem EQ (D5 configurations, r ≤ 0.3409) to r = 0.3686. Across the S3×S2 scan (symscan.py, 12 radii, 920
grid configurations, AWS) the three non-aligned invariant frames were blocked at EVERY configuration (numerical); the aligned one is
the binding frame.

## Numerical: where FS_al stops failing, and fixed rotations in general
- FS_al frontier (max r with a T = 1 blocker; joint search): at d ≥ 0.14: 0.3498; 0.13: 0.3504; 0.12: 0.3527; 0.10: 0.3578; 0.08: 0.3589;
  0.06: 0.3613; 0.04: 0.3660; 0.03: 0.3693; 0.02: 0.3724; d → 0 (unit regular tetrahedron with a split vertex, outside R5): 0.375.
- Inside DRq (r > 77/208, η_m ≥ H(r), λ_min ≥ λ*(r), d ≥ 0.014; run_drq.py, five seeds + 30 hops each): blocked at 0.3705 (certified),
  best τ found 0.99607 at 0.371, 0.98826 at 0.3715 [chain continues; see STATUS]. FS_al is numerically ALIVE on DRq ∩ [0.371, r_B) with a
  small margin; not certified (a 9-dimensional configuration B&B with a 44-variable inner problem; low decision value, see below).
- Fixed rotations at the EQ+ configurations (rotsearch.py, rotblock.py, rotnear.py; AWS): every rotation tried is blocked at T = 1
  [12 Nelder–Mead searches (aligned, near 0.05/0.1, Haar starts; 64-start rechecks) at E1b/E2/E3; large Haar + near-aligned samples
  pending]. At the fat FS_al frontier configuration (R = 0.3498) 10/10 Haar rotations are blocked; two near-aligned rotations reached
  only τ ≈ 0.989 with 24 starts [recheck pending].

## Mechanism (numerical anatomy, mech.py)
- Fat blockers (front_d0.14, R = 0.3498): apex |c| = 0.002; all ten points within 1.8° of the five edge-midpoint directions
  m_{t,t+1} ∝ −(U_t + U_{t+1}) at |x − c|² = 0.300–0.304: the Petersen five-cycle structure of open5's Lemma PB at the CRITICAL radius
  √(3/10) of the central fan (critical chords have length exactly 1 there). FS_al fails as soon as the five points √(3/10)·m_{t,t+1} fit
  into Ω5 (within 1 of every contact): the contacts are bent (keeping the Procrustes frame U) so that each p_t reaches m_{t−1,t} and
  m_{t,t+1} (angle ≤ arccos((r − 0.7)/(2√(0.3r))) ≈ 122.7° at r = 0.35 instead of 127.8° in the regular position).
- Light blockers (DRq, R = 0.3705): near the unit regular tetrahedron with one split vertex (|p_0 − p_4| = 0.23, seven contact
  distances = 1), apex shifted (|c| = 0.044); this family reaches r = 3/8 as the split closes (d → 0), where SNAP strips and T4h′ take over.

## What this decides
- Decided (certified): FS_al has no uniform margin on R5 ∩ [0.345, 0.3705]; every canonical (equivariant) regular-fan selection with
  apex per K fails at four R5 configurations with R = 0.3485 … 0.3686 (and, by open5, at 0.3125 … 0.3409). With PowK (power diagrams of
  the contacts dead to 0.371), every canonical contact-level fixed-frame rule is dead on the upper residual up to ≈ 0.37.
- Open: symmetry-breaking contact-chosen rotations (numerically blocked wherever tested at E1b/E2/E3) and K-dependent rotations
  (fans per K; no bounded finite witness). Finite atlases of frames with per-K choice have a KKM witness of ≤ 10m points (union of
  blockers must be admissible) — the natural next finite-witness family.
- FS_al on DRq ∩ [0.371, r_B) (numerically alive) would shrink Open5 only to (0.301, 0.371); every rule family that could handle the rest
  must be K-dependent — so certifying FS_al there does not cross a decision threshold (not attempted).

## Suggested lines
- NOGO (certified): "Aligned regular fan, apex per K (FS_al) on the upper residual — exact KKM witnesses inside R5 at R = 0.3485 … 0.3705
  (fat d = 0.14 at 0.3485/0.3498; DRq at 0.3705); Lemma AL′ (M symmetric PD ⇒ frame U) — agents/open5b/NOTE.md".
- NOGO (certified): "Every canonical (S3×S2-equivariant) regular-fan selection, apex per K, fails at R5 configurations R = 0.3485, 0.3565,
  0.3625, 0.3686 (Lemma EQ+: exactly four invariant frames; 20 exact witnesses) — extends Theorem EQ from 0.3409 — agents/open5b/THEORY.md".
- TREE (numerical): "FS_al alive on DRq ∩ [0.371, r_B) (τ ≤ 0.996 at 0.371); blockers = Petersen five-cycle at radius √(3/10) (fat) or
  split-vertex unit tetrahedra (light)".

## Review
[pending: fresh reviewer launched 2026-12-03 ≈06:20 UTC on Lemma AL′, certificates, R5 membership, Lemma EQ+, Theorem EQ+, scope]
