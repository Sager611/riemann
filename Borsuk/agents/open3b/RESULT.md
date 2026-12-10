# open3b — RESULT (window end, 2026-12-03 21:35 UTC)

**Outcome: goal NOT achieved.**  The brief asked for (a) an X-dependent 5-colouring rule splitting every finite admissible crux set at
r = 1/3 with one uniform margin T* < 1, or (b) an exact finite admissible obstruction (best 5-colouring margin >= 1).  Neither exists in
this work.  Open3 at the crux stays open.  Labels: PROVED, CERTIFIED (outward intervals / exact rational certificates), EXACT, NUMERICAL.

## Final candidate: PLE(1/4, 0.999) (PLE.md)
Freeze the exterior (contacts and points with |b| <= 1/4) with its W-Voronoi colouring.  Each patch point (|b| > 1/4) gets the list of
colours not used by a 0.999-far exterior point.  PLE asks for a list colouring of the patch.
- PLE for every finite admissible X at a radius r ⇒ compact Open3 at r with T = 0.999.  This implication is CERTIFIED for all r in
  [0.301, 1/3] (the frozen exterior colouring is proper; directed-endpoint audit SOUND).
- Status: CANDIDATE.  It is not proved and not refuted.  No admissible counterexample was found.
- Radii (review 1913): PLE proved at every r in [0.301, 1/3] would cover the whole row 0.3042 < r <= 1/3.  But all patch-side tools
  exist at r = 1/3 only; the 90° rule fails numerically on the row.  So a lemma along this route covers r = 1/3 only.
- Frozen exterior (review 1913): every PLE failure and every failure of a lemma inside PLE that was found keeps the exterior frozen.
  - The only known exact PLE failures are for t* < β < R, t* ≈ 0.28694 (C15*, C15*(T)).
  - V2 and Rule U″ do not freeze the exterior; the X96′ barrier holds for any colouring of the other points.

## Proved / certified on the way (r = 1/3 unless stated)
- **Lemma VC** (PROVED): for T² > 2r the T-far graph in B(0, √r) has vector chromatic number <= 1 + 2r/(T² − 2r) (<= 3.0121 at
  the crux, T = 0.999).
- **Lemma BSEP** (CERTIFIED): 0.999-far patch points have b-angles more than 119.5° apart (same closed cell) or 91° apart (different
  cells).  **ZONE** (CERTIFIED): position-dependent refinements on 3 and 5 radial bins.
- **Exact lists:** C15* at β = 1/4 has no forbidden colour; the 435-point blocker has an empty patch.
- **Earlier barriers** (BARRIERS.md, PATCH.md §6, NC_BARRIER.md):
  - quarter / Theorem-R rules refuted EXACTLY (X96′);
  - normal-cone rule NC(β) refuted (C15*, CAP60);
  - certified margins of Rule U″ (U1, U2);
  - forced patch via U1P (certified on the whole row);
  - side theorem INV.

## Residual configurations (review 1613)
888 minimal uncolourable residual configurations were found (outer-body model, worst-case lists).  871 are excluded on every admissible
set at r = 1/3:

| reason | excluded |
|---|---|
| exact SDP certificates (Lemma VC) | 705 |
| BSEP + circular embedding (CP-SAT outcome) | 142 |
| certified radial zones (CP-SAT outcome) | 24 |

17 have no proved exclusion: 5 are rejected only by numerical zone estimates, and 12 by nothing (solver time limits).  No realisation of
any SDP-feasible configuration was found (best slack −0.0457).

## CF / central simplex fans (review 2026-12-02_1218 action 1)
Executed 2026-12-02 (CERT.md, ROW.md).  Lemmas FF and FF* (PROVED, reviewed): certifying CF0 over all compact admissible crux sets at
r = 1/3 is exactly equivalent to finding a finite fan family whose blocking system is infeasible.  For the row and contact degenerations, ROW.md
(PROVED, reviewed): UB(1) on [0.3, 1/3] gives one T_0; UB(1) is proved only near r = 0.3 (Theorem E; ub/M1.md r <= 0.302).  Every tested family was blocked (random M <= 20, designed M <= 19), and fanwit/NW.md rules
out bounded-witness certificates.  CF0 is PARKED (unrefuted, uncertified); reopen triggers are in CERT.md §3.

## Open (handover)
- **Gap 1:** a proof of PLE, i.e. a rounding lemma using the 2 + 2 dimensions that covers all residual configurations.  The 17 open
  configurations come first.
- **Gap 2:** an exact obstruction.  None is known.  The hardest sets measured have best 5-colouring margins of about 0.90
  (cex4 certified record T* >= 0.902793; PATCH.md §9: tstar_r333 0.90279, cb_r333_f 0.90357).
- Files: PLE.md (one page), PATCH.md §8–§11, [local file] (NOGO and LEDGER lines, options (a)–(c)), crux/PAIR.md (open list for cex4).
