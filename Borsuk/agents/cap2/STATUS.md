DONE
UTC: 2026-12-03 14:07 (date -u)
Node: n = 4, global capacity inequality for the central-fan union bound UB(1) beyond r = 0.302 (brief cap2).
Barrier hypothesis changed (stated first, PLAN.md): the LOCAL barrier (single-chord constraints + Lemma M) → Lemma G.
Outcome (brief's failure mode): no capacity inequality proved beyond M1; the local barrier is corrected, sharpened and certified;
the missing global inequality is pinned down as a δ² law (conjecture Q2) with its first-order ingredient (Lemma TL) proved.

## Claims (status)
1. CERTIFIED + reviewed (HOPF.md; review_hopf_1.md PASS WITH FIXES, applied). ORDERED Lemma-M chord families: the Hopf field
   (all chords on the circumsphere) has E₁ ≥ 1.1065 at r = 31/100 and blocks every central fan at r = 63/200 (and 8/25)
   (hopf_cert2.py, interval arithmetic over the 2-sphere ι′ = p̄ip after an exact reduction of Haar O(4)). Sampled: E₁ ≈ 140(r − 3/10),
   crossing 1 at r ≈ 0.3074.
2. Correction found by the reviewer: ub's M1 applies Lemma M after re-orienting chords, i.e. in BOTH orientations (reversal-closed
   class 𝔽ᴿ); the Hopf field is outside 𝔽ᴿ, so the NOGO local-barrier line (MACHINERY §7: "Hopf chord field, E₁ ≥ 4.98 at 1/3")
   did not cover M1's own method.  CERTIFIED + reviewed (BARRIER2.md; review_barrier2_1.md PASS WITH FIXES, applied): the Hopf field
   restricted to a cap of angular radius arctan(1/(2c)) is in 𝔽ᴿ and has E₁ ≥ 1.0592 > 1 at r = 1/3 (hopfcap_cert.py), hence at
   every r ≥ 1/3 and on some interval below; sampled crossing E₁ = 1 at r ≈ 0.3167 (2,000 rotations, exact per-rotation tests).
   Scope: first-moment bounds derived from (S) + Lemma M in both orientations (the M1 method) cannot pass ≈ 0.317 and provably not
   1/3; nothing against M1 at its radius or UB(1) for real sets.  Not blocking: one floating-point rotation at 1/3 has no bad cell
   (not validated) — PCF is not barred by this family.
3. PROVED + reviewed (TL.md; review_tl_1.md: Lemma TL PASS; note fixed). Lemma TL: for capturable unit chords of a diameter-1 set,
   |⟨m + m′, u′ − u⟩| ≤ 4δ + |u − u′|²/4 − |m − m′|², hence |⟨m̂, u′ − u⟩| ≤ (2δ + t²/4)/|m|: capturable chord directions form a layer of
   thickness ≈ 4δ/μ along the midpoint (2-dimensional only at scales ≫ δ/μ; the reviewer's band example shows the cutoff is needed).
   The Hopf fields violate it at every base point.
4. NUMERICAL (TL.md §2; q2_scan.out): admissible sets obey E₁ ≲ C·δ² (δ = r − 3/10): ≤ 340δ² on every exact project set with unit
   pairs (X₀ grid; continuous star ≈ 364.5δ²), Σ-sphere 230–252δ² down to δ = 0.0025, Open4/hybrid/polar-star adversaries 100–200δ²;
   Lemma-M families scale like δ (dimension 3 vs 2 of the capturable family; heuristic count in TL.md §2).
   CONJECTURE Q2(C): E₁(X) ≤ C(r − 3/10)² for all compact X ⊂ B̄(0,√r), diam X ≤ 1, 3/10 ≤ r ≤ 1/3.  Q2(C) with C < 900 ⇒ UB(1) on
   [0.3, 1/3] ⇒ (L14 + FiniteMargin) Open3 and the parts of Open4/Open5 below 1/3.  Falsification: not falsified (all exact sets incl.
   X₀, polar stars, Open4 E1exact/LNS adversaries, hybrid_rest, translated balls; NWC sets have only single contact chords; two
   compatible partial Σ-spheres stay below one full Σ).  Room at 1/3: ×2.47 (unchanged).
5. Positive attempt stopped by its trigger (PLAN.md, pilot): the simplest rigorous-shaped δ²-route (covering × per-patch plate bound)
   evaluates to E₁ ≲ 70 at r = 0.308 (×4,000 above the observed sup there) and still needs an unproved global area lemma for the
   thin layer (TL gives no second sheet). A proof needs a sharp kinematic bound for Lemma-G chord families, not a covering.

## Files (Borsuk/agents/cap2/)
HOPF.md, BARRIER2.md, TL.md, PLAN.md; reviews review_hopf_1.md, review_barrier2_1.md, review_tl_1.md.
Certificates: hopf_cert2.py (`block 63 200 16 32 14`, `block 8 25 16 32 12`, `e1 31 100 48 96 5`; outputs cert_block_0315.out,
cert_e1_031.out), hopfcap_cert.py (`1 3 24 48 4` → cert_hopfcap_third.out). Numerics: hopf_lp.py (+hopf_lp_2000.out),
hopf_area.py, hopfcap_E.py (+hopfcap_2000.out), polar_E.py, tball.py, e1eval.py (+q2_scan.out), q2probe.py, hopfcap_goodcheck.py,
margins_probe.py; hopf_cert.py is the superseded v1.  Run: uv run --no-project --with numpy --with scipy --with mpmath python FILE ARGS.

## Suggested lines
- NOGO (replace the local-union-bound line, proved/certified): "First-moment (union) bounds for central fans from single-chord
  constraints + Lemma M (both orientations; M1's method) cannot give E₁ < 1 at r ≥ 1/3: Hopf field on a 60°-cap, E₁ ≥ 1.0592
  (interval certificate); sampled from r ≈ 0.317. Ordered version (full Hopf field): E₁ ≥ 1.1065 at 0.31, blocks every fan at 0.315
  (certified). The old Hopf-at-1/3 line used a family outside M1's class. Trigger: an argument using Lemma G — agents/cap2/HOPF.md,
  BARRIER2.md."
- NOGO parked UB line, trigger refined: "reopen on a proof of E₁ ≤ Cδ² with C < 900 on [0.3, 1/3] (conjecture Q2; observed max
  ≈ 364.5 at the star), i.e. a global covering/capacity bound for Lemma-G (thin-layer) chord families at scales ≥ δ/μ —
  agents/cap2/TL.md."
- TREE (P12/UB node): "Local route capped at r ≈ 0.317 (certified at 1/3, BARRIER2); admissible sets scale like δ² (Lemma TL proved;
  Q2 conjecture, C < 900 ⇒ Open3); agents/cap2/."
- LEDGER tools: "Lemma TL (proved, reviewed): capturable chords of a diameter-1 set satisfy |⟨m̂, u′ − u⟩| ≤ (2δ + |u − u′|²/4)/|m| —
  thin layer of capturable directions (agents/cap2/TL.md)."  LEDGER barriers: the two certified Hopf statements above.
