DONE
2026-12-03 15:45 UTC (date -u). Agent sep4 (n = 4, Open4: separator + boundary-list extension for four contacts). Brief: BRIEF.md.

## Answer (one decision)
The separator idea transfers as a numerically valid but not simplifying rule: SEP4c(1/2) (contact clusters anchored — four singletons
leave one free colour, a merged close pair leaves two — list extension of G_T − contacts, T = 0.99) passed every admission test and
every conclusive pool CEGAR, with no value loss on the 84 tested exact inputs; but its anchors constrain only the far caps of the
contacts, greedy list-degeneracy stalls on dense cores with mostly full lists, and on every tested set Lemma SEP4 was no easier than
5-colourability with margin (the only proved relation: Lemma SEP4 ⇒ Open4Fin ⇒ Open4).  The natural PLE transfer (PLE4: frozen
contact-cell slab + list-extended polar caps) has a proved reduction theorem and CERTIFIED counterexamples at the crux r = 1/3 and at
r = 8/25 (the "polar pair").  Lemma SEP4: OPEN (parked).  PLE4 as specified: rejected.

## Claims and status
1. ADMISSION — numerical (float graphs of exact sets; SAT exact on them): SEP4-1 and SEP4c colour all 84 exact Open4-regime sets
   (crux3 cert/um_* incl. Θ6/Θ7, um_crux4_*, um_neardeg_*, k6_exact, 40 ub_exact + 36 hybrid_rest; r 0.30–0.369) at T = 0.99/0.97/
   0.95; val_SEP4c = val_COL on all 84 (max 0.90949, um_neardeg_0909): no value loss on the tested inputs.  SEP4-1 has a value
   loss only where a light contact sits 10⁻⁴ from another (3 sets); clustering recovers it.  NWC sets: proved (S8′).
2. POOL CEGAR T = 0.99 (and 0.97 on the lite family and at 1/3) — numerical: 123 runs at 66 configurations, NO counterexample:
   103 conclusive (86 MASTER UNSAT = SEP4 colours every admissible subset of the pool, 17 one colouring of the whole pool), 20 stopped
   at the time limit without verdict (each proposed admissible subset was SEP4-coloured).  Configurations: regular 0.302–0.3649,
   short-edge 0.345–0.365, 12 random r 0.30–0.32 and 8 random r 0.33–0.365, light contacts incl. near three-contact degenerations
   with the light contact 0.52/0.60/0.75 from a heavy one, contact pairs on both sides of the clustering threshold; hard pools: the polar-structure adversary that
   kills PLE4 (deep caps + slab rims; r = 0.32, 1/3, 0.35, 0.3649), B95 / band-0.97 (UNSAT after 877 / 1,065 stored
   colourings), B95 also at T = 0.97 / 0.95 / 0.93 (UNSAT after 1,653 / 2,352 / 4,110).
   LOSSINESS search (sep4_loss.py: X 5-colourable but not SEP4-colourable) at T = 0.93: none on the clustering-boundary pair pool and
   the lite pool (MASTER UNSAT: every 5-colourable admissible subset is SEP4-colourable); crux4 pool (um_crux4_0900 + B95): no
   verdict at T = 0.93 (7,754 rounds) and T = 0.91 (7,371 rounds) — time limit; every proposed 5-colourable subset was
   SEP4-colourable.
3. STRUCTURE LEMMAS S0′–S9′ — proved (SEP4.md; fresh reviewer 13:27 UTC, four items fixed): lists ≥ 2; SEP4-1 points with the
   same 2-list {4, a} lie within 0.2386 of p_a, only when λ_a ∈ [1 − 2r/T², 1 − 2r], and are independent; K4-free on the row, triangle-free below T²/3; Gallai structure;
   nets; polar slab full lists; triangles see every contact; NWC; clusters = singletons or one close pair.  Bridge closed: Lemma SEP4
   ⇒ Open4Fin(0.365, 1/100) ⇒ Open4(0.365) via open4_of_fin (Lean, standard axioms).
4. Greedy list-degeneracy deletion STALLS — numerical (core4.py, float graphs): at T = 0.99 the core of um_crux4_0900 keeps 881/886
   vertices (min core degree 5, 684/881 lists full), um_neardeg_0909 1,200/1,206; empty on 13/84 sets only.  Supports parking the
   structure route; does not rule out every Gallai-type argument.
5. PLE4 — reduction PROVED (PLE4.md; fresh reviewer 14:22 UTC, one trivial gap fixed): with β > √(r − T²/4) both polar caps are
   independent (proved) and C0 ∧ C1 ∧ C2 ∧ D⁺ ⇒ SEP4 colouring.  CERTIFIED counterexamples (exact scripts): crux r = 1/3, contacts
   (±1,±1,±1,0)/3, 14 points, every β ∈ (β₀, 9/20) (ple4_cex_crux4_exact.json, exact_ple4obs.py; fresh reviewer 14:31 UTC: NO GAPS)
   and r = 8/25, 19 points, every β ∈ (β₀, 47/100) (ple4_cex_r032_exact.json, exact_ple4cex.py); numerical polar-pair witnesses at
   the sampled regular radii 0.31–0.3649.  Mechanism: two
   near-polar points of opposite caps at distance ≥ T, each at distance ≥ T from slab points of all four cells.  Both sets are
   SEP4-1-coloured (certified).  Also numerical: C1 itself fails on the tested off-regular configurations (perturbations σ = 0.08,
   0.15 at 1/3; σ = 0.03 at 0.35 in 6 of 12; short-edge vertex even with the power cells tried).
6. Method lesson (numerical): SLSQP depth minimisation (D⁺ ≈ 0.527 at 1/3) and random adversarial pools missed the polar pair that a
   witness-seeded targeted search (ple4obs.py) found at once.

## Files (Borsuk/agents/sep4/)
SEP4.md, PLE4.md, ple4_cex_crux4_exact.json, ple4_cex_r032_exact.json; code: sep4lib.py, sep4_admit.py, sep4_cegar.py (PLE4 mode
SC_SLAB, adversarial points SC_PLEPOOL), sep4_loss.py, bandpool.py, bigvals.py, core4.py, struct4.py, mkconf.py, mkconf2.py, mkreg.py,
mkpool_um.py, ple4.py, ple4b.py, ple4c1.py, ple4c1w.py, ple4d.py, ple4dp.py, ple4obs.py, ple4_admit.py, c1map.py, c1wit.py, slabc1.py,
anacex.py, cexslack.py, exact_ple4cex.py, exact_ple4obs.py; conf/*.json (configurations); out/ (local logs); aws/ (CEGAR logs).

## Suggested lines
TREE (Open4): "SEP4c (contact clusters anchored, free colour(s), list extension of G_T − contacts; sep4): admitted numerically —
  SEP4-1 and SEP4c pass all 84 tested exact inputs at T = 0.99/0.97/0.95 (some beyond the row, r ≤ 0.369), SEP4c matches the
  unrestricted value on all 84 (clustering recovers the value loss of SEP4-1 on three coincident-contact sets); 123 pool CEGARs at
  66 configurations: 103 conclusive without counterexample, 20 timed out; lemmas S0′–S9′ proved.  Parked pending a global
  lemma using the anchored lists."
NOGO (certified): "PLE4 at T = 0.99 (nearest-contact frozen slab |t| ≤ β, polar caps list-extended): polar-pair counterexamples at
  r = 1/3 (14 points, β₀ < β < 9/20) and r = 8/25 (19 points, β₀ < β < 47/100); reduction PLE4-R proved; rejects this freezing
  rule, not separator/list extension — agents/sep4/PLE4.md."
NOGO (parked, numerical): "Greedy list-degeneracy for SEP4 stalls at T = 0.99: on the float graph of um_crux4_0900, 881/886 vertices
  remain, minimum core degree 5, 684/881 lists full. Reopen: a global argument."
LEDGER (m = 4 row): "SEP4c admitted numerically; no value loss on 84 tested inputs. Fixed-slab PLE4 has certified polar-pair
  counterexamples."
ADMISSION SET for future frozen-region rules: agents/sep4/ple4_cex_crux4_exact.json (14 exact points, crux4).
