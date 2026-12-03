WORKING
2026-12-03 13:30 UTC (date -u). Agent sep4 (n = 4, Open4: separator + boundary-list extension for four contacts). Brief: BRIEF.md.

## Rule SEP4 (definition; full account SEP4.md when written)
Admissible X: finite, diam <= 1, inside Omega4 = B(0, sqrt r) ∩ ⋂ B(p_a, 1), four contacts p_0..p_3 in X on S(0, sqrt r), 0 = Σ λ_a p_a
(λ > 0), no 3-contact representation, 3/10 <= r < 0.365.  T = 0.99 FIXED (0.97, 0.95 robustness only, no tuning).
SEP4c(δ = 1/2): contacts closer than δ (transitively) form a cluster; each cluster gets one anchored colour, leftover colours (>= 1) are
FREE; non-contact x gets L(x) = FREE ∪ {anchored colours of clusters with no contact at distance >= T from x}; extend by list-colouring
G_T(X) − contacts.  SEP4-1 = singleton clusters: "5-colouring of G_T(X) with the four contacts in four distinct colours".

## Plan, predictions, stop triggers (written BEFORE running)
E1 admission (exact Open4 sets: crux3 cert/um_* (Θ6/Θ7 etc.), k6_exact, ub_exact/* incl. hybrid_rest; NWC samples).
   Prediction: SEP4-1 and SEP4c colour every set at T = 0.99, 0.97, 0.95; SEP4 value = COL value on the hardest sets (≈ 0.88–0.92).
   Decision: a failure at 0.99 on an exact admissible set => exact refutation of SEP4 (after exact recheck) => NOGO + variant;
   all pass => rule admitted, go to E2.  Stop: measured runtime > 20 min => split by set size.
E2 pool CEGAR (exists-forall over admissible subsets; pools = B95/band-0.97 points + typed points far from 1–3 contacts + shell).
   Configurations: regular 1/3, 0.3, 0.32, 0.34, 0.36, short-edge 0.345–0.3649, near three-contact degeneration (light contact),
   near-coincident contacts.  Prediction: master UNSAT (SEP4 colours every pool subset) at every non-degenerate configuration; the
   risk sits at the three-contact degeneration (r <= 1/3, a light contact anchors a colour few points can use).
   Stop per configuration: master UNSAT, a counterexample, or 30 min measured.  Decision: float counterexample => exactify
   (exact coordinates + DRAT) => refutation of the rule at that configuration; all UNSAT => numerical support, effort to E3.
E3 LEMMA SEP4 structure (proof target): S0 lists >= 2; 2-lists only for heavy contacts (λ_a >= 1 − 2r/T²); same-2-list points
   independent (S1-type inequality); K4-free (r < 3T²/8); Gallai structure of minimal counterexamples; then a full proof or an exact
   admissible counterexample.

## Results
E1 ADMISSION — DONE (numerical; float graphs of exact sets, SAT exact on them; sep4_admit.py, out/admit.jsonl).
   84 exact Open4-regime sets (crux3 cert/um_* incl. Θ6 um_reg03_088 (3,977 pts) and Θ7 um_short0365_088 (2,763), um_crux4_*,
   um_neardeg_* (1,206 pts), k6_exact, all 40 ub_exact UB adversaries + 36 hybrid_rest sets; r 0.30–0.369):
   SEP4-1 and SEP4c(1/2) colour ALL 84 at T = 0.99, 0.97, 0.95.  Values (least t at which the rule colours the set; 81 sets
   with n <= 900): val_SEP4c = val_COL on all 81 (max 0.90303, um_neardeg_0903) — lossless on every exact adversary.
   val_SEP4-1 > val_COL only on near-degenerate sets whose light contact is 1e-4 from another (um_neardeg_085 0.876 vs 0.852,
   _086 0.895 vs 0.860, _fam_0886 0.88711 vs 0.88703): coincident contacts waste a colour -> clustering needed (as in Open5).
   NWC sets (fanwit, contacts ∪ S(0, 1 − √r)): PROVED trivially SEP4-colourable at T = 0.99 (sphere diameter 2(1 − √r) <= 0.905 < T,
   so G_T has only contact–sphere edges; colour 4 on the whole sphere).  Prediction held.
E2 POOL CEGAR — pilot (local): reg r = 1/3, pool 1,650 (B95 band points moved strictly inside + typed far-from-1/2-contact points
   + shell), T = 0.99: MASTER UNSAT after 47 stored colourings (25 s) — SEP4c colours every admissible subset of this pool.
   (A first pilot with greedy extension did not converge in 240 rounds; min-conflict local-search extension fixed it.)
   RUNNING on AWS (cg1_j00–j11, started 13:10 UTC): 42 configurations × T = 0.99 (regular 0.302–0.3649, short-edge 0.345–0.365,
   neardeg, pyramid light contact, pole light contacts 0.31–0.3332, pair configurations with two contacts 0.30/0.51/0.60/0.75 apart
   (clustering boundary δ = 1/2), 12 random) + reg 1/3 with B95 (N 2,500) and band-0.97 pools, and B95 at T = 0.97.
   Stop per configuration: master UNSAT, counterexample, or 30 min (40 min for the band pools).
   Batch 1 DONE (generic pools: shell + typed far-from-1/2-contact points, N 2,500): MASTER UNSAT or one pool colouring at all 40
   configurations; B95 pool + 2,500 generic: UNSAT after 877 colourings; band-0.97 pool + 2,000: UNSAT after 1,065.
   Loss test (B95 + 800, T = 0.95): MASTER UNSAT after 2,352 colourings — every admissible subset of B95 (no fixed rule at 0.95)
   is SEP4-coloured at 0.95.  Batch 2 RUNNING (bandpool.py: crux3 band-CEGAR samples of ∂Ω₄ per configuration as pools).
E3 STRUCTURE LEMMAS — PROVED (SEP4.md; fresh reviewer 13:27 UTC: (W), S0′, S2′–S6′ CORRECT; S1′ typo, S7′ domain, S8′ wording,
   cluster-anchoring gap — all fixed; S9′ added from the reviewer's argument).  Key facts on the row at T = 0.99:
   S1′ points with list {4, a} lie within 0.2386 of p_a (2-lists only in the window λ_a ∈ [1 − 2r/T², 1 − 2r]; independent);
   S2′ G_T K4-free (r < 3T²/8), triangle-free below T²/3; S3′ Gallai structure; S5′ polar slab full lists; S7′ triangles see every
   contact; S9′ clusters = singletons or ONE close pair (so SEP4c = SEP4-1 or one merged pair with two free colours).
E3 CLEAN NEGATIVE for structure-only proofs (numerical; core4.py, out/core4_099.log): the list-degeneracy core of G_T − contacts
   (repeatedly delete v with deg < |L(v)|) is nearly the whole set on the hardest exact adversaries at T = 0.99: um_crux4_0900 881/886
   (min core degree 5, lists 3/4/5 = 7/190/684), um_neardeg_0909 1,200/1,206, um_neardeg_0903 375/385; empty on only 13 of 84
   sets (1 of 84 at T = 0.95).  So S0′–S9′ + Gallai counting cannot prove Lemma SEP4; a proof needs a global argument.
