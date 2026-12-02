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
