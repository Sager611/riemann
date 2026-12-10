# NORMAL.md — a contact-anchored NORMAL-space colouring for the crux (open3b, after review 2013 START 1; started 2026-12-02 21:02 UTC)

**RESULT (2026-12-03 01:17 UTC) — decision of review 0012: compatible normal cones DO forbid every β; the NC route to Open3 is dead.**
- Lemma CAP60 (PROVED, reviewed; N9): if O_1, O_2, O_3 are antipodal-free and contain the open contact caps of radius > 60° (NC: 65.9°)
  and O_4, O_5 are antipodal-free, no crux body ⊇ C15* has all cells fitting — pigeonhole on the three mutually diametral Π-poles.
- Certificate N10 (CERTIFIED, interval arithmetic, reviewed and repaired): for EVERY anchored frame frame(α, β), α ∈ [−30°, 30°], every
  β, every cap radius <= 90° − ε* and every ε <= ε*, some pole of C15* has a witnessed normal direction at distance > ε* from T_k and
  outside the k-th cap, for each k — a transversal forbidden-arc argument (c15_arcs.py, 1° × 1° boxes).
- Crux bodies containing C15* exist (completion of C15* ∪ B̄(0, 1 − R) lies in B̄(0, R)).
- Row: below 1/3 no three points are mutually at distance 1 (PROVED), so CAP60 has no analogue; the natural pole blockers cover only
  83–93 % of β at r = 0.32–0.33 (NUMERICAL).  NC may hold on parts of the open row, but cannot settle Open3 (r = 1/3 belongs to it).
- WITHDRAWN: every 'fits' count and margin of N2–N8 (random samples of cells miss the thin misfit regions at the partner-direction
  vertices; detected misfits were sound, 'no misfit' claims were not).  Lesson: test normal-space rules on EXACT witnessed directions.
- Kept: F-cap, F-depth, F-shell, F-full, F-inv (reviewed); Lemma LI (unreviewed); Theorem INV certificate partial (γ ∈ [60°, 180°]
  certified, [0°, 60°] incomplete; side fact).

Labels: PROVED, NUMERICAL.  Inputs (all PROVED, reviewed): crux SR (a constant-width body splits iff the closure V̄ of its singular set
does), FS (finite V: iff the diameter graph is 5-colourable), normal4 Theorem NM (a margin-free splitting of EVERY body of a compact row
settles the row; ε(K) l.s.c.), Theorem NFR (finite η-saturated sets with a uniform NORMAL margin settle the row), Proposition NC (a
regular-simplex cover T_1..T_5 anchored at the contacts: O_k = N°_ε*(T_k) ∪ cap°(p̂_k, 65.9°) (k <= 3), N°_ε*(T_k) (k = 4, 5),
ε* = arccos√(5/6) = 24.09°, open and antipodal-free), Proposition N (K splits iff every cell N(y) fits one open antipodal-free O_k).

## The rule NC(β)
Frame: the contact-symmetric regular simplex (sym_fan.frame(0, β): its 3-cycle is the contact rotation; = normal4's NC simplex),
β ∈ S¹ = the residual Π-rotation.  Colour a boundary point y (body) or a point of a finite set X (pessimistic cell L_X(y)) by any k whose
O_k(β) contains its cell.  Any fitting colouring is proper (O_k antipodal-free), with no margin parameter; for finite sets the normal
margin is the least angle ∠(u, −w) over same-coloured cells.  Not a position-space fan: it colours NORMAL CONES; small cells
(circumradius < 24.09°) always fit; contact-zone cells (inside cap(p̂_k, 65.9°)) always fit; only big cells far from the contacts can fail.

## Experiments (prediction → outcome → decision changed)
- **N1 (2026-12-02 21:02 UTC) K_E1** (normal4's rotated-Reuleaux crux body: p_1's 30°-cap cell + a 2-sphere of 60° star arcs — the body version of the
  contact star, which is EXTREMAL for position-space UB, E_1 ≈ 0.40): e1_nc.py, 600 arcs × 31 points: every arc fits NC(0); K_E1 is
  Π-rotation invariant, so it fits NC(β) for EVERY β.  Decision: the contact star is no obstruction in normal space → continue with NC.
- [WITHDRAWN: sampled cells] **N2 (2026-12-02 21:02 UTC) certified T* sets and the 435-point Lemma X set, pessimistic cells** (nc_test.py, 120 samples per cell + LDP point,
  72 values of β; approximate containment): β with no misfit cell: tstar15 66/72, C15* 70/72, tstar_s10 64/72, tstar_r333 70/72,
  **lemmaX435 72/72** (the TRI2-killer fits at every β).  Decision: NC survives the R079 obstruction and the T* sets → next: (N3) all
  saturated / adversarial sets, (N4) exact containment + normal margins, (N5) an adversary building fat misfit cells for every β.
- [WITHDRAWN: sampled cells] **N3 (2026-12-02 21:22 UTC) normal4's adversarial and saturated sets + my position-space UB adversaries** (nc_test.py; 'margin' = 2 × the least
  cell slack at the best β, a lower bound for the normal margin of the NC colouring because N_{ε*−σ}(T_k) ∪ cap(p̂_k, 65.9° − σ) is
  2σ-separated; sampled cells, so approximate):

  | set (points; active cells) | β without misfit (of 72) | NC margin bound |
  |---|---|---|
  | lemmaX435 (435; 435) | 72 | 48.2° |
  | tstar_r333 (46; 46) / tstar_s10 (39; 38) / tstar15 (15) | 70 / 64 / 66 | 22.9° / 33.2° / 28.6° |
  | C15* (15) | 70–72 | 4.9–10° (weakest) |
  | d3b_sub200 (203) / e1_net40 (163; 123) / o3b_fanadv2 (315; 59) | 72 / 72 / 71–72 | 31.8° / 18.4° / 9.6° |
  | saturated completions (normal4, η = 0.18–0.25: 80–266 points) | 48–72 | 4.6–31° |
  | sparse K6 / K7 (6–7 points; pessimistic cells are huge) | 19 / **0** | 0.06° / — |
  | my UB adversaries: adv740, adv1281, contact-star sample, measure adversary | 72 each | 32.7–41.4° |
  | cex4 dcegar dc_0.97_s6 (721), dc_0.9_s3 (548), cb_s1 (11,454; 702 active) — 36-β grid | 36/36 each | 33.2–34.9° |

  Reading: NC fails only on the 7-point K7 set, whose pessimistic cells are not those of any saturated set (its η = 0.25 and 0.18
  saturations: 70–71/72 good β, margin ≥ 18°); NFR needs only saturated sets, NM only bodies.  The sets that are HARDEST for the
  position-space union bound (E up to 0.40) are EASY here (all β good, margins 33–41°).  Decision: NC is a genuinely different attack;
  go to the cell classes and the adversary.
- [WITHDRAWN: sampled cells] **N4 (2026-12-02 21:22 UTC) which cells can misfit** (nc_cells.py, nc_lens.py; ŷ in the circumsphere part of Ω₃ farther than 35.9° from every contact,
  600 positions × 72 β): full 30°-caps misfit 18.5 % of (ŷ, β), 60° arcs (cap diameters) 1.6 %, 48° arcs 0 % (as Prop. NC predicts);
  none misfits every β (worst: 47 % / 32 % of β).  Crux LENSES L(y) = {u : y − u ∈ Ω₃} (the largest cell y can have in any crux body),
  1,500 points with |y| >= 0.5: misfit 3.3 % of (y, β); none for every β; misfit-capable points have |y| >= 0.557 and lie >= 37.9° from
  every contact.  Decision: only near-spherical points far from the contacts matter; a body must place several big cells to block all β.
- [WITHDRAWN: sampled cells] **N5 (2026-12-02 21:22 UTC) adversaries for NC** (falsify first): (a) greedy 'lens stars' (y plus a dense sample of its whole partner set, i.e. the
  maximal cell): ONE fits (blocks 25 of 72 β), no second compatible one (nc_adv.py); (b) small witnesses (y + two partners, cell ⊇ their
  hull + ŷ): each blocks <= 4 % of β, greedy packs 4 compatible units = 9.7 % (nc_adv2.py); compatible unit pairs cluster at blocked-β
  centres 0–30° and 90–150° apart (the 3-fold contact symmetry); (c) the Π-pole mechanism that blocked the POSITION-space Π-rotation
  family (three 120°-rotated copies): for the 12 most misfit-capable y, the three copies are compatible only after pruning their partner
  sets, and then each blocks 0 % of β (nc_tri.py, hull-sampled cells).  Decision: no blocking configuration found; NC stays the candidate.

- [WITHDRAWN: sampled cells] **N5d (2026-12-02 21:35 UTC) Π-poles** (nc_poles.py; y = (0, s e(φ)) with s = R, 0.56, 0.54; cell = hull of 150 lens directions + ŷ; greedy pruning
  of partner directions until the configuration has diameter <= 1): one pole blocks 31–33 % of β; two poles 120° apart: <= 32 % together
  (one loses its blocking); three poles at 0/120/240: 0 %; poles 180° or 90° apart are > 1 apart.  The mechanism that blocks the
  position-space Π-rotation family dies in normal space.  Decision: the remaining threat is a single body with several big cells at
  different Π-angles — none found.
- **N6 (2026-12-02 21:35 UTC) Π-rotation-INVARIANT crux bodies** (nc_inv.py): in such a body every diametral pair has opposite Π-parts and every point has
  |b| <= 1/2 (orbit diameters), so the cell of y = (w, b), b ≠ 0, lies in the slice {u = (u_w, t b̂) : |b| <= t <= |b| + 1/2} ∩ L(y),
  and the body fits NC(β) for one β iff for all β.  2,000 points (|y| >= 0.45): the maximal invariant slice cell misfits at NO relative
  angle (72 values).  (Without the invariance constraints the Π-poles |b| ≈ 0.56–0.57 misfit 15/72 angles — but their orbits have
  diameter > 1.)  Candidate THEOREM INV: every Π-invariant crux body (= Π-rotation of an s-symmetric 3D constant-width profile, e.g.
  K_E1) fits NC(β) for every β, hence splits.  Status NUMERICAL; a certificate is a 4–6-parameter branch and bound.

- [WITHDRAWN: sampled cells] **N7 (2026-12-02 22:24 UTC) the row r < 1/3, non-equilateral triangles** (nc_test_row.py: the NC frame of the best-matching equilateral triangle,
  contact caps around the ACTUAL contacts with radius 180° − ε* − D_k, D_k = max angle from p̂_k to T_k — antipodal-free by Prop. NC's
  argument; here D_k = 90° and the caps stay 65.9°): my iso row sets r = 0.33 (520 pts), 0.325 (613), 0.32 (591): 36/36 β without misfit,
  margin bounds 28–34°; cex4's cb_r032iso_a, cb_r030iso_a: 35/36 and 36/36, margins 30–33°.  Decision: the NC rule transfers to the
  row without change; Conjecture NC can be stated for every (r, triangle) of Open3.

- [WITHDRAWN: sampled cells] **N8 (2026-12-02 22:27 UTC) partial orbits kill misfits** (nc_arc.py): 150 misfit-capable y with |b| <= 1/2 (115 misfit some β with their
  full lens); adding the rotated copies R_φ y, φ ∈ [−30°, 30°] (every 5°), as compatibility constraints on y's partners: 0/150 misfit;
  same for every longer arc.  Explanation = Lemma LI below.  Decision: in the proof programme the non-pole mechanism should be attacked
  through local (not global) Π-symmetry; misfits need points where the body is NOT locally Π-symmetric, or Π-poles with |b| > 1/2.

- **N9 (2026-12-02 23:56 UTC) C15* REFUTES CONJECTURE NC** (falsify-first, done late).  C15* (crux BARRIERS.md) = contacts + three Π-poles
  y_i = (0, R e(120° i)) (|y_i − y_j| = R√3 = 1) + nine crowns c_ik = y_i − u_ik, u_ik = (−½ p̂_k, (√3/2) b̂_i) (33 unit pairs; out/p3c.npy
  is the same set as out/C15star.npy).  In every crux body K ⊇ C15*, N(y_i) ⊇ W_i = {ŷ_i (K ⊂ B(0,R), |y_i| = R), u_i1, u_i2, u_i3,
  y_i − y_j (j ≠ i)} (|y_i − x| = 1 ⇒ y_i − x ∈ N(y_i)).  Misfit depth dep_i(β) = min_k max_{u∈W_i} (−slack_k(u, β)); C15* blocks β
  iff max_i dep_i(β) > 0.  c15_depth.py (sym_fan frame, explicit cone projection) and c15_check.py (closed-form frame, scipy NNLS):
  min_β max_i dep_i = 2.0439° on a 0.1° grid; dep is 1-Lipschitz in β (a Π-rotation by Δ moves every direction by <= Δ), so EVERY β is
  blocked.  Structure (reviewer-corrected half-widths): pole i blocks |β − φ_i| <= 58.0° (crowns leave T_1, T_2, T_3 by 30° at β = φ_i: exact, d(u_ik, T_k) = 30° since
  ŷ_i ∈ T_1 ∩ T_2 ∩ T_3 and T_k ⊂ {u_W in the 60°-wedge around p̂_k}) and |β − φ_i − 180°| <= 5.8°; C15* is invariant under the Π-rotation by 120°, and the
  shifted copies cover S¹ because 58.0° + 5.8° > 60°.  For open O_k the exact misfit criterion is max_i dep_i >= 0.  Status: NUMERICAL (robust: margin 2.04° vs float error ~1e-12; reviewer reproduced 2.04391354° at β = 56.1°).  The binding
  witnesses are 90°–120° from the contacts, so smaller (antipodal-free) caps keep the obstruction; the same holds for every anchored
  frame sym_fan.frame(α, β), |α| <= 30° (c15_depth2.py, caps 30°: min depth 2.14° for α = 0, ±5, ±10, ±20, ±30).
- **Lemma CAP60 (PROVED, 2026-12-03 00:10 UTC; exact, no numerics).** Let O_1, O_2, O_3 be open antipodal-free sets with O_k ⊇ cap°(p̂_k, ρ), ρ > 60°
  (O_4, O_5 any open ANTIPODAL-FREE sets).  Then no crux body K ⊇ C15* has every cell fitting some O_k.  Proof: −u_ik = (½ p̂_k, −(√3/2) b̂_i) makes angle 60° with
  p̂_k, so −u_ik ∈ O_k and u_ik ∉ O_k; u_ik ∈ N(y_i), hence N(y_i) fits none of O_1, O_2, O_3, for each pole i.  The three poles must use
  O_4, O_5, so two of them, y_i, y_j, fit the same O_m; but y_i − y_j ∈ N(y_i) and y_j − y_i ∈ N(y_j) (|y_i − y_j| = 1): O_m contains an
  antipodal pair.  ∎  Normal4's Prop. NC has ρ = 65.9°, so NC(β) fails for every β (and every anchored frame).  Crux bodies
  containing C15* exist (reviewer): C15* ∪ B̄(0, 1 − R) has diameter 1, and any constant-width-1 completion lies in
  ⋂_{z ∈ B̄(0,1−R)} B̄(z, 1) = B̄(0, R) (Euclidean completion theorem; no relative completion needed).  This is BARRIERS.md (B) (every split separates a
  contact from one of its own crowns) in normal-space form: in any successful cover, for SOME pair (i, k) the direction −u_ik lies
  outside the colour of contact k.
  Decision: Conjecture NC and the whole contact-anchored one-parameter family are dead; Theorem INV (below) survives only as a statement
  about Π-invariant bodies; the next attack needs covers with more freedom than Prop. NC's anchoring (see STATUS).
- Fact (corrected after review, 2026-12-03 00:21 UTC): Prop. NC's anchoring (⟨p̂_k, V_j⟩ <= 0 for j != k, so D_k <= 90°) forces V_4, V_5 ∈ Π (Σ p̂_k = 0)
  but NOT W-parts along p̂_k: rotating the three W-parts by α (|α| <= 30°) keeps it (reviewer).  The anchored family is the
  2-parameter sym_fan.frame(α, β); CAP60 kills all of it at once, the numerical depth was checked at |α| <= 30°.

- **N10 (2026-12-03 01:16 UTC) CERTIFIED transversal (forbidden-arc) argument — the whole anchored family is dead for every cap radius**
  (c15_arcs.py, mpmath interval arithmetic; reviewer GAPS fixed: outward-rounded radians from exact degree endpoints, conservative cap
  threshold, exact tiling checks; remote run arcs30b).  For every box [α0, α0 + 1°] × [β0, β0 + 1°], α ∈ [−30°, 30°], the code exhibits, for
  each colour k, a witness u ∈ W_0 (pole 0's witnessed directions) and a dual-cone vector n = Σ_j λ_j (V_k − V_j), λ >= 0, with
  max_box <n(α, β), u> + |n|/√6 < 0, i.e. d(u, T_k(α, β)) > ε*; every witness has <u, p̂_k> <= 1/4 < sin ε*, so it also avoids every cap of
  radius <= 90° − ε*.  Pole 0 is certified on 124 of the 360 β-boxes for every α-box; the three 120°-shifted copies cover all 360.
  Hence: for every α ∈ [−30°, 30°], every β, every ε <= ε* and every cap radius ρ <= 90° − ε*, every crux body ⊇ C15* has a pole whose
  normal cone fits no O_k.  With CAP60 (ρ > 60°) this is a second, cap-independent proof.  Status: CERTIFIED (interval arithmetic).

## Proved facts used (elementary; fresh reviewer 2026-12-02 21:37 UTC: R, F-full, F-inv valid; F-depth, F-shell repaired as below)
- F-cap (Prop. NC, normal4): cells of circumradius < ε* fit (the T_j of the circumcentre); cells inside cap(p̂_k, 65.9°) fit.
- F-depth: a cell of y lies in cap(ŷ, θ(|y|)), cos θ(t) = (t² + 1 − R²)/(2t) (its partners lie in the ball); if ŷ lies in T_j(β) at
  angular depth δ > θ(|y|) − ε*, the cell fits N°_ε*(T_j) (along a minimising geodesic: d(u, T_j) <= max(0, ∠(u, ŷ) − δ) < ε*).
- F-shell: on [1 − R, R], θ(t) <= ε* iff t <= t* = (√5 − 1)/√6 = 0.50462…; points with |y| < t* never misfit, whatever their cells
  (strict: θ < ε*; the endpoint t* gives only the closed neighbourhood).
- F-full: a circumsphere point y other than a contact cannot have the full cap(ŷ, 30°) as its cell: that would put its whole
  120°-sphere Σ(y) into the body, and Σ(y) ⊂ Ω₃ forces ∠(ŷ, p̂_k) = 0 for every k... (only at a contact) — so the 18.5 % class (full
  caps) is excluded away from the contacts.  [Proof: max_{z ∈ Σ(y)} ∠(z, p̂_k) = min(120° + δ_k, 240° − δ_k) <= 120° forces δ_k ∈ {0°, 120°};
  not all δ_k = 120° since Σ_k p̂_k = 0.  Inside the ball θ(t) < 30°, so no full 30°-cap there either.]

## Reduction (PROVED via normal4 Theorem NM)
**Conjecture NC:** every constant-width crux body K at r = 1/3 has some β with every cell N(y) inside one O_k(β).
NC ⇒ every crux body splits (Proposition N, fitting form) ⇒ (Theorem NM(c), the crux class is compact) a uniform normal margin, hence
Open3 at r = 1/3 with a uniform position margin (QN / compactness).  No finite-set margin and no expectation estimate are involved;
the statement is a 1-parameter covering problem: the closed sets M_y = {β : N(y) fits no O_k(β)} of one body must not cover S¹.
- F-inv (Π-invariant bodies): if K is invariant under the rotations of Π and (y, z) is diametral, the whole orbits of y and z are in K,
  so |w_y − w_z|² + (|b_y| + |b_z|)² <= 1 = |w_y − w_z|² + |b_y − b_z|², i.e. ⟨b_y, b_z⟩ <= −|b_y||b_z|: the Π-parts are opposite or one
  vanishes; and |b| <= 1/2 for every point (orbit diameter 2|b|).  Hence for b_y ≠ 0 every normal u = y − z has u_Π = t b̂_y with
  t = |b_y| + |b_z| ∈ [|b_y|, |b_y| + 1/2].

## Where misfits live (NUMERICAL, nc_lens data, 2026-12-02 22:13 UTC)
Misfits of maximal cells (lenses) at r = 1/3 occur at relative angles β − φ_y ≈ 180° (±7°) and ≈ ±(45°–75°) (φ_y = Π-angle of y), for
near-spherical points with |b_y| >= 0.35, never within 37.9° of a contact.  Special points of the NC(β) cell complex: the centre of the
T_4/T_5 face, −ĉ_β (a pure Π-direction: big cells of Π-poles straddle the T_4/T_5 wall there), the edge midpoints −(V_m + V_n)/|·| with
m <= 3 < n (W-part −0.745 p̂_m, Π-part at ±75.5° from ĉ_β), and those with m, n <= 3 (41.8° from a contact, mostly inside its cap).  The
nearest-special-point classification of misfitting (y, β) is loose (angles up to 50°: lenses are cut caps, not centred at ŷ), so a
proof needs the cell shapes, not just centres.

## Proof programme for Conjecture NC (per body; after Theorem INV)
1. Π-poles (|b| >= ~0.55) at Π-angles Δ apart are > 1 apart once 2|b| sin(Δ/2) > 1, i.e. their Π-angles lie in an arc of <= 130.8°
   (|b| = 0.55); so pole-type misfits block β only in an arc of <= 130.8° + 2·(blocking half-width ≈ 37°) < 360°.
2. The other mechanism needs big cells at points whose Π-angles cover an arc of >= ~200°; for a partner z of such a point y_φ,
   compatibility with the points y_φ' over that arc forces b_z nearly antiparallel to b_{y_φ} (the F-inv argument on an arc instead of the
   full orbit), i.e. near-slice cells — and slices fit with slack >= 2.15° (N6), so small perturbations still fit.
3. Make 1–2 quantitative (explicit arc lengths, perturbation bounds) and certify the residual cases as in Theorem INV.
Status: programme only (no step proved beyond F-inv and the INV certificate).

## Theorem INV — certificate status (2026-12-02 22:44 UTC)
Claim: every Π-rotation-invariant crux body at r = 1/3 fits NC(β) for every β (hence splits).  Proof = F-inv (reviewed) + F-shell
(reviewed) + W-plane lemma (reviewer's analytic proof: a W-plane point with |w| >= t* has nearest-contact angle δ with
cos(120° + δ) >= (|w|² − 2/3)/(2|w|R) >= −1/√2, so δ <= 15°, and its cell lies in cap(p̂_k, 45°) ⊂ cap(p̂_k, 65.9°)) + a branch-and-bound
certificate over (w-wedge, s ∈ (0, 1/2], γ ∈ [0°, 180°]) (cert_inv4.py).  Reviewer (2026-12-02 22:44 UTC) on cert_inv3: GAPS — patch radius used cos at
the patch centre (must use the latitude nearest the equator), projection distances not certified, float gaps between boxes; all three
fixed in cert_inv4.py (feasible-witness upper bounds on d(u, T_k), boxes enlarged by 1e-9).  Running on remote in 9 γ-chunks (ci4_*).
Remaining caveat: floating point (not interval) arithmetic; the margins (1e-6° on slack, 1e-9 on boxes) dominate rounding by orders
of magnitude but are not a formal enclosure.
- Lemma LI (local invariance ⇒ slice cell; elementary, to review): if K ∋ R_φ y for all φ in a two-sided neighbourhood of 0 (R_φ = rotation
  by φ in Π) and u ∈ N(y), z = y − u, then f(φ) = |R_φ y − z|² <= 1 = f(0), so f'(0) = −2<J b_y, b_z> = 0 and f''(0) = 2<b_y, b_z> <= 0
  (J = quarter turn in Π): b_z = −λ b_y, λ >= 0, i.e. u_Π = t b̂_y with t >= |b_y| — the cell lies in the slice of F-inv (without the
  bound t <= |b_y| + 1/2, which needs |b_z| <= 1/2).

**Side check fpn_poly.py (recorded 2026-12-03 20:30 UTC; EXACT unit pairs, float coordinates of regular polytopes):** normal4's fixed-colouring route
FPN*(ε) — every exact unit pair is an edge of every G*_ε.  600-cell scaled to radius 1/√3, three contacts at mutual 120° spanning W,
restricted to Ω₃ on the sphere and the frame {|x3| <= 1/2, x4 <= 1/2} (best Π rotation): 76 points, 509 unit pairs, 5-colourable, not
4-colourable.  24-cell likewise: 21 points, 75 unit pairs, 4-colourable.  So these polytopes do not kill FPN*; FPN* stays untested otherwise.
