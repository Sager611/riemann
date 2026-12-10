# Theorem KKM — fixed-frame rules with set-dependent offsets reduce to 10-point blocking sets (agent a research track)

Labels: **proved** (elementary, below), **certified** (exact rational check, `kkm_verify.py`), **numerical**.

## Setting
Frame: vectors v_0, …, v_4 ∈ ℝ⁴. Offsets b ∈ ℝ⁵. Closed cells C_s(b) = {x : ⟨x, v_s⟩ + b_s ≥ ⟨x, v_t⟩ + b_t for all t} (closed, convex,
covering ℝ⁴). A *rule of frame V* splits a set K by choosing b after seeing K and assigning every x ∈ K to one closed cell containing it.
- v_t = p_t (contacts, |p_t|² = r): C_s(b) is the closed power cell of p_s for weights W = 2b (|x − p_s|² − W_s ≤ |x − p_t|² − W_t ⟺
  ⟨x, p_s − p_t⟩ + (W_s − W_t)/2 ≥ 0). So "power diagrams of the contacts with weights chosen after seeing K" is the rule of frame P.
- v_t = Q u_t (u regular simplex, Q ∈ O(4)) with b_t = −⟨c, v_t⟩: central simplex fan with rotation Q and apex c. For fixed Q every b
  (mod constants) is of this form (c ↦ (−⟨c, v_t⟩)_t is a linear bijection onto ℝ⁵/ℝ𝟙 since Σ v_t = 0 and the v_t span ℝ⁴). So "fan with
  fixed rotation, apex chosen after seeing K" is the rule of frame QU.

Fix compact K and T > 0. A pair is *far* if it is in K² with distance ≥ T. B_s := {b : C_s(b) contains a far pair}.

## Theorem KKM
(i) B_s is closed. (ii) If b ∈ B_s and b′_s − b′_t ≥ b_s − b_t for all t, then b′ ∈ B_s (indeed C_s(b′) ⊇ C_s(b)).
(iii) If some b* lies in all five B_s, then every b lies in some B_s; if moreover the far pairs (x_s, y_s) ∈ C_s(b*) lie in the
**interiors** (all inequalities t ≠ s strict), then for every b and every tie-breaking some part contains one of the pairs (x_s, y_s).
(iv) If every b lies in some B_s, then some b* lies in all five B_s.
Consequently: **the rule of frame V fails on K at level T (every b and closed cells) iff it fails on some subset {x_s, y_s : s = 0..4} ⊆ K of at most 10 points.**

*Proof.* (i) If b_n → b with far pairs (x_n, y_n) in C_s(b_n), pass to a subsequence (x_n, y_n) → (x, y) ∈ K² (compact); |x − y| ≥ T and the
non-strict linear inequalities defining C_s pass to the limit, so x, y ∈ C_s(b).
(ii) ⟨x, v_s⟩ + b′_s − ⟨x, v_t⟩ − b′_t ≥ ⟨x, v_s⟩ + b_s − ⟨x, v_t⟩ − b_t ≥ 0 for x ∈ C_s(b).
(iii) Given b, let s maximise b_t − b*_t over t. Then b_s − b_t ≥ b*_s − b*_t for all t, so C_s(b) ⊇ C_s(b*) ∋ x_s, y_s by (ii). With strict
inequalities at b*, ⟨x_s, v_s − v_t⟩ + b_s − b_t ≥ ⟨x_s, v_s − v_t⟩ + b*_s − b*_t > 0 for all t ≠ s, so x_s (and y_s) lies in no other closed
cell of b and every tie-breaking puts it into part s.
(iv) Let L = max over x ∈ K and s, t of |⟨x, v_s − v_t⟩| and M > L. On the 4-simplex Δ = {b : Σ_t b_t = 0, b_t ≥ −M for all t} (vertices
V^s with b_s = 4M, b_t = −M otherwise) a point with b_t = −M has some b_u ≥ M/4, hence ⟨x, v_t⟩ + b_t < ⟨x, v_u⟩ + b_u for all x ∈ K, so
C_t(b) ∩ K = ∅. The face conv{V^s : s ∈ S} is {b ∈ Δ : b_t = −M for t ∉ S}; there the cells t ∉ S miss K, so the (assumed) bad cell has
index in S: the face lies in ∪_{s∈S} (B_s ∩ Δ). The sets B_s ∩ Δ are closed by (i). By the KKM lemma, ∩_s B_s ∩ Δ ≠ ∅.
Consequence: (⇐) is monotone (a subset's far pairs are far pairs of K). (⇒) by (iv) take b* ∈ ∩ B_s and far pairs (x_s, y_s) ⊂ C_s(b*);
for K′ = {x_s, y_s : s} (at most 10 points; they need not be distinct) we have b* ∈ ∩_s B_s(K′), so (iii) applied to K′ shows the rule fails on K′. ∎

Remarks. (1) The same proof works for any number of cells (n + 1 cells in ℝⁿ, Σb = 0 simplex) and for any compact K. (2) (iii) alone
suffices to certify failures; (iv) shows certificates of this shape are complete: a frame-V rule is refuted on a configuration iff a
blocking set of at most 10 points (one far pair per cell at a common b*) exists. So the exact threshold
τ(V, config) := sup{T : an admissible 10-point blocking set at level T exists} decides the margin of the frame-V rule: it has margin
1 − τ on every admissible K of that configuration (sup over K), and no more.

Remark 3 (coloured cells; proved by the same argument — B_i closed by compactness with a subsequence fixing the partner cell j; not separately
reviewed). Let the frame have n vectors (n closed cells C_i(b), offsets b ∈ ℝⁿ) and let a
fixed map φ: [n] → [5] colour the cells (a colour class = union of its cells, e.g. lens power diagrams with 15 sites). Call cell i *involved*
at b if some x ∈ K ∩ C_i(b) has a partner y ∈ K ∩ C_j(b) with φ(j) = φ(i) (j = i allowed) and |x − y| ≥ T. If every b has a colour class
with such a pair, every b has an involved cell; the sets B_i = {b : i involved} are closed and satisfy the face condition (cells t ∉ S are
empty on the face b_t = −M, t ∉ S), so by KKM some b* has ALL n cells involved — a structure of at most 2n points of K.
**Success criterion:** if no admissible configuration of ≤ 2n points has all n cells involved at a common b*, the rule "fixed coloured frame,
offsets chosen after seeing K" works on every admissible K (any tie-breaking). (Without monotonicity the converse fails: such a structure
does not by itself refute the rule.)

## Certified: K-dependent power diagrams of the contacts fail in the Open5 bulk (Theorem PowK)
At each of low5's twelve PowAll configurations, kkm_block.py (SLSQP; score gap γ ∈ {0.002, 0.0005, 0.0002} inside each cell; slack 10⁻⁷
on every other constraint) finds a blocking set with five UNIT pairs; kkm_certx.py makes it exact (points rational with denominator 2⁴⁰,
y_s = x_s + u_s with u_s a rational unit vector = inverse stereographic image of a rational point, so |x_s − y_s| = 1 exactly; offsets
rational), and kkm_verify.py checks exactly (Fractions, explicit checks, also under python -O):
(A) K* = contacts ∪ {x_s, y_s} is admissible in Open5's regime: |p_a|² = R ∈ [3/10, 3/8), λ > 0, all 105 pairwise squared distances ≤ 1
(so diam K* = 1), the ten points strictly inside the ball (the five contacts are the only contacts; no 3- or 4-contact representation);
(B) x_s, y_s strictly inside the power cell s of the offsets b*; (C) |x_s − y_s| = 1.
**Theorem PowK (certified).** At each configuration below there is a 15-point set K* of diameter 1 with smallest ball B(0, √R) and exactly the
five given contacts, such that EVERY power diagram of the five contacts — weights chosen after seeing K*, any tie-breaking — has a part of
diameter 1. (By (iii): for any weights W = 2b, the cell s maximising b_t − b*_t strictly contains a unit pair.)

| configuration (low5 cert) | R | λ_min | γ used |
|---|---|---|---|
| nearreg030 | 0.3000000119 | 0.196 | 0.002 |
| fr0305 | 0.3050000072 | 0.196 | 0.002 |
| fr031 | 0.3100000024 | 0.196 | 0.002 |
| fr032 | 0.3199999928 | 0.196 | 0.002 |
| bulk0333 | 5592405/2²⁴ ≈ 1/3 | 0.174 | 0.0005 |
| nearreg0333 | 5592405/2²⁴ | 0.196 | 0.0005 |
| fr0345 | 0.3450000286 | 0.196 | 0.0002 |
| adv0355 | 0.3550000191 | 0.148 | 0.0002 |
| adv036 | 0.3600000143 | 0.149 | 0.0002 |
| fr037 | 0.3700000048 | 0.130 | 0.002 |
| drq03705 | 0.3705000281 | 0.124 | 0.002 |
| drq03705b | 0.3705000281 | 0.048 | 0.0005 |
| drq_0.371 (low5 confs/conf_fa_0.3710_drq_0.371_1.json, rationalised by ratconf.py) | 0.3709999919 | 0.064 (d = 0.036; not covered by Lemma R′ / Lemma P (a), (b)) | 3·10⁻⁵ (T = 0.999983, kkm/cert_pow_drq0371.json, kkm_cert.py) |

At drq_0.371 the robust threshold tends to 1 only as γ → 0 (0.99759 / 0.99948 / 0.99985 / 0.99994 / 0.99998 at γ = 2·10⁻³ … 3·10⁻⁵): the
certificate there gives margin ≤ 1.7·10⁻⁵ (not a unit pair). Files: kkm/certx_pow_<conf>.json (exact, T = 1), kkm/solx_pow_<conf>_g<γ>.json (float); reproduce:
`KKM_SLACK=1e-7 kkm_block.py CONF pow 24 3 γ SOL`, `kkm_certx.py CONF SOL OUT 40`, `kkm_verify.py OUT`. (Earlier variant without exact unit
pairs: kkm/cert_pow_<conf>.json, T ≥ 0.9988, kkm_cert.py.)
Reading: low5's PowAll refuted configuration-dependent weights (a witness K_w for each w); PowK refutes set-dependent weights with ONE
15-point set per configuration, robust under tie-breaking (strict interiors) and with no margin at all. low5's Petersen K_c was the exactly
regular, tie-only case (r ≤ 0.32033); PowK covers near-regular, bulk and deep-rest configurations from r = 0.3 to 0.3705.

Second verifier: kkm_verify2.py (integer arithmetic over one common denominator, Bareiss determinants for the barycentric signs; shares no
code with kkm_verify.py): 13 VERIFIED2 (python -O). Falsification (kkm_falsify.py): raising T2 by 10⁻⁹, moving one offset by 0.1, scaling
one coordinate by 1.03, or moving R by 10⁻¹² is rejected by both verifiers.

## Numerical: other fixed frames (fans with fixed rotation, apex chosen after seeing K)
fr031 (r = 0.31): kkm_block.py finds blocking sets at T = 1 with γ = 0.002 for the Procrustes-aligned fan, the anti-aligned frame (−p_t) and
five Haar-random rotations (kkm/sol_*_fr031.json). So at fr031 no tested rotation works even with the apex chosen per K: the rotation itself
must depend on K (fans per K, low5: ≥ 8 % room numerically).

## Review
- 2026-12-03 ≈01:40 UTC, fresh review reviewer (KKM (i)–(iv), Consequence, PowK, verifier; reran kkm_verify.py -O: 12 VERIFIED; independent
  check of T2 = 1 and contacts/R matching low5's files): (A) OK, (B) OK, (C) OK; one wording GAP: "10-point subset" must read "at most 10
  points" (example: simplex vertices + centre, 6 points) — fixed above. No gap in KKM or PowK.
