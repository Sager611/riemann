# NORMAL.md — a contact-anchored NORMAL-space colouring for the crux (open3b, after review 2013 START 1; started 2026-12-02 21:02 UTC)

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
- **N2 (2026-12-02 21:02 UTC) certified T* sets and the 435-point Lemma X set, pessimistic cells** (nc_test.py, 120 samples per cell + LDP point,
  72 values of β; approximate containment): β with no misfit cell: tstar15 66/72, C15* 70/72, tstar_s10 64/72, tstar_r333 70/72,
  **lemmaX435 72/72** (the TRI2-killer fits at every β).  Decision: NC survives the R079 obstruction and the T* sets → next: (N3) all
  saturated / adversarial sets, (N4) exact containment + normal margins, (N5) an adversary building fat misfit cells for every β.
- **N3 (2026-12-02 21:22 UTC) normal4's adversarial and saturated sets + my position-space UB adversaries** (nc_test.py; 'margin' = 2 × the least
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

  Reading: NC fails only on the 7-point K7 set, whose pessimistic cells are not those of any saturated set (its η = 0.25 and 0.18
  saturations: 70–71/72 good β, margin ≥ 18°); NFR needs only saturated sets, NM only bodies.  The sets that are HARDEST for the
  position-space union bound (E up to 0.40) are EASY here (all β good, margins 33–41°).  Decision: NC is a genuinely different attack;
  go to the cell classes and the adversary.
- **N4 (2026-12-02 21:22 UTC) which cells can misfit** (nc_cells.py, nc_lens.py; ŷ in the circumsphere part of Ω₃ farther than 35.9° from every contact,
  600 positions × 72 β): full 30°-caps misfit 18.5 % of (ŷ, β), 60° arcs (cap diameters) 1.6 %, 48° arcs 0 % (as Prop. NC predicts);
  none misfits every β (worst: 47 % / 32 % of β).  Crux LENSES L(y) = {u : y − u ∈ Ω₃} (the largest cell y can have in any crux body),
  1,500 points with |y| >= 0.5: misfit 3.3 % of (y, β); none for every β; misfit-capable points have |y| >= 0.557 and lie >= 37.9° from
  every contact.  Decision: only near-spherical points far from the contacts matter; a body must place several big cells to block all β.
- **N5 (2026-12-02 21:22 UTC) adversaries for NC** (falsify first): (a) greedy 'lens stars' (y plus a dense sample of its whole partner set, i.e. the
  maximal cell): ONE fits (blocks 25 of 72 β), no second compatible one (nc_adv.py); (b) small witnesses (y + two partners, cell ⊇ their
  hull + ŷ): each blocks <= 4 % of β, greedy packs 4 compatible units = 9.7 % (nc_adv2.py); compatible unit pairs cluster at blocked-β
  centres 0–30° and 90–150° apart (the 3-fold contact symmetry); (c) the Π-pole mechanism that blocked the POSITION-space Π-rotation
  family (three 120°-rotated copies): for the 12 most misfit-capable y, the three copies are compatible only after pruning their partner
  sets, and then each blocks 0 % of β (nc_tri.py, hull-sampled cells).  Decision: no blocking configuration found; NC stays the candidate.

- **N5d (2026-12-02 21:35 UTC) Π-poles** (nc_poles.py; y = (0, s e(φ)) with s = R, 0.56, 0.54; cell = hull of 150 lens directions + ŷ; greedy pruning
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
