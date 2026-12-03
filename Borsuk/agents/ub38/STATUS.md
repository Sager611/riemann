DONE
2026-12-03 00:04 UTC (date -u)

Node: n = 4, union bound UB(1) for central regular-simplex fans on 1/3 < r <= 3/8 with m >= 4 contacts (Open4 top, Open5 top).
Verdict: no proof, no refutation. UB(1) holds numerically on the whole range but has its LEAST room exactly here (x1.25 at
r ~ 0.37 vs x2.5 at r = 1/3); contact geometry does not confine the problem; a proof needs cap's global capacity inequality, sharper.
Plain UB at the top: PARKED (reopen trigger: a capacity inequality proved at r = 1/3 whose constant beats polar stars at r ~ 0.37).
Full write-up: NOTE.md.

## Claims
1. PROVED (fresh reviewers 23:12, 23:14 UTC, 2026-12-02; margin form fixed after the first; centred version + Jung step reviewed
   00:00 UTC: CORRECT WITH MINOR FIXES, applied) — Lemma T: E_{T'}(X) = E_T(lambda X) with lambda = T/T', so UB_T(r) => UB_1(r/T^2),
   with explicit margins T' = T sqrt(r'/r) on [r, r/T^2), for F(r) (sets in the ball) and for G(r) (sets with smallest ball B(0,sqrt r)).
   Corollary O (compactness): UB_1(r) => UB_1(r') on [r, r/T0^2) for some T0 < 1. Consequences: E_T < 1 on G(1/3) at
   T = 0.99 / 0.98 / 0.97 gives UB(1) up to r = 0.3401 / 0.3470 / 0.3542 (bottom of this range = cap's M2 with a margin);
   UB_1 on F(2/5) => Borsuk(4) with one uniform margin (Jung; no contact case analysis).
2. NUMERICAL — new extremal family "polar stars" (four contacts, all feasible partners on one side of their hyperplane H):
   E_1 = 0.789 (Open4, r = 0.3689), 0.766 (short-edge 0.368), 0.805 (Open5 with a light fifth contact, 0.372), 0.82 (four contacts,
   0.372); profile 0.27 (1/3) -> 0.48 (0.345) -> 0.69 (0.36) -> 0.79 (0.369) -> 0.82 (0.372) -> 0.58 (0.378) -> 0.24 (0.39).
   Beats crux3's adversaries (0.715), matches low5's (0.806); independently re-measured with crux3's measureE.py (0.784/0.784/0.800);
   saturated (greedy +0.003). Previous worst sets have the same anatomy: E_1 ~ sum of contact-star captures, contact-free bad cells 1-4 %.
3. NUMERICAL barriers (local / X-free union bounds barred on the range): X-free bound on the outer body 4.2; on the half-body
   Omega cap {x4 >= 0} 1.33 / 1.67; on Omega cut by four witness balls 2.75; one-sided per-contact star sum 0.85-0.955 (85-96 % of the
   budget); contact-adapted rotation family (v0 = +-n, Haar twist) 0.65 on a two-sided set (Haar 0.57): not uniformly better.
4. NUMERICAL lead (set-dependent rules; for crux3): the aligned pole fan (v0 = normal of H, other axes Procrustes-aligned to the
   contacts) splits X-free every Open4 set without points below x4 = -0.4 at r = 0.365 (max cell 0.997 short-edge, 0.985 regular).
   Pole fans +n, -n and T4 can all be defeated by one 7-point set (slack 0.073). Hybrid "pole fans (+T4) first, Haar UB on the rest":
   best E_1 found on the rest 0.45-0.59 (vs 0.71-0.73 unrestricted) => room x1.7-2.2, as at r = 1/3.

## Predictions (written before runs)
- Anatomy "contact-free bad cells >= 10 % of E_1": FAILED (1-4 %).
- grow38 "greedy adds <= 0.05 to polar stars": HELD (+0.003) => refutation dropped.
- Half-body X-free "> 1": HELD (1.33 / 1.67).
- dich38b "pole+, pole-, T4 blocked together": HELD (slack 0.073).
- hybrid "<= 0.6 on sets defeating both pole fans": HELD narrowly (max 0.59 over 8 witness tuples; 0.45 with T4 too).

## Files (Borsuk/agents/ub38/)
NOTE.md (all statements, tables, proofs); scripts anat38, percontact38, partreg38, geo38, polar38, fplus38, onesided38(b), grow38(L),
twist38, bodydiam38, efreed38, efreew38, polefan38, dich38(b), witness38, hybrid38, export38 (*.py); sets/ (three polar-star sets,
float JSON, for measureE.py). Regenerate any set: onesided38b.py MODE r 0.0 2000 NH OUT.npy (fixed seeds).

## Suggested lines
- TREE (UB node, 1/3 < r <= 3/8): "UB(1) numerically true; least room at the top (polar stars E1 0.789 Open4 r 0.3689, 0.805 Open5
  r 0.372; x1.25); Lemma T (proved): UB_T(r) => UB_1(r/T^2), so the bottom is cap's M2 with a margin and UB_1 on F(2/5) => Borsuk(4).
  Parked at the top; hybrid lead (pole fans first, UB on the rest: room x1.7-2.2). agents/ub38/NOTE.md".
- NOGO (numerical, method class): "Local / X-free union bounds for central fans on 1/3 < r <= 0.369 — outer body 4.2, half-body
  1.33-1.67, four witness balls 2.75, one-sided contact-star sums 0.85-0.955 — parked; reopen: a global capacity inequality."
- NOGO (numerical): "Contact-aligned pole fans +-n plus T4 (C = -7/32): one diameter-1 set defeats all three at the short-edge
  vertex r = 0.365 (7 points, slack 0.073)."
- LEDGER: UB numerics on the Open4/Open5 tops: max E1 found 0.789 (Open4) / 0.805 (Open5), extremal = polar stars (one-sided contact
  stars), replacing 0.715 / 0.806.
- For cap: any capacity inequality meant to cover the rows must hold at r ~ 0.37 with constant >= 0.82 (polar stars); at r = 1/3
  Open4 polar stars give only 0.27 (X0's 0.40 still dominates).
