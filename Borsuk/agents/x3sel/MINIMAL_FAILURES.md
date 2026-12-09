# Minimal failed extensions — Open3

All at \(T=999/1000\), \(r=1/3\). Coordinates use \((p_0,p_1,f_0,f_1)/10^8\) in the orthogonal equilateral frames of [REVIEW_REQUEST.md](REVIEW_REQUEST.md); add the three unit-separated contacts as the only exterior. The exterior never changes colour. Point indices below are zero-based.

## F1 — one packed opposing-pin edge (7 total points)

**Exact coordinates:** `packed.py:PIN_FOUR` (X,Y,U,V). Relative to `../x3list/phase_pilot.py:FOUR`, U's third numerator alone increases by 10.

**Actual deletions:** none. Owners (0,1,0,1). With \(u=b_U\), \(R\) the +120° turn, use contact sectors \([u,Ru)\), \([R^2u,u)\). The selected ends \(Ru,R^2u\) pack. X,Y active; U,V retain 0,1; both loan domains become {2}. The sole opposing edge is Y→X. Reserves are empty; within the frozen fans, only active vertices can borrow.

**Repairs:** flip both halves with axes/exterior unchanged (still packed). Each single patch deletion also permits extension with original fans/halves. Four patch points are necessary for a one-edge pin obstruction of this form: two distinct owners and their two same-owner activating partners. Not an adaptive-halves failure.

## F2 — both third halves empty after freezing a compatible pair (9 total points)

**Exact coordinates:** `third.py:PATCH` (X,Y,C0,R0,C1,R1). **Actual deletions:** none. Fixed owners 0,1 use contact starts at \(f_2\), with C0,C1 fixed to 0,1 and R0,R1 fixed to 3,4. Their contact sections have no active loan for either half. Their reserve classes are independent. Third-owner X,Y see both reserves and must both lie in \(C_2\); this holds on a nonzero angular interval. Their same-owner far edge activates exactly one, which sees both C0,C1 and has no loan. No permitted third rotation, reserve swap or half repairs.

**Repairs:** removing any one patch point permits a third axis with the fixed pair unchanged. Swapping just one of the two first reserve orders also repairs. This is a failure from **arbitrary** fixed patterns, not one of existential pattern choice.

## F3 — fixed contact sectors, even with free reserve orders (10 total points)

**Exact coordinates:** `third.py:_parity_control` modifies F2 by replacing R0,R1 and adding E = (10000,0,−10000,99859991); all rows in [REVIEW_REQUEST.md](REVIEW_REQUEST.md#2-fixed-pair-noncompletion-even-with-reserve-slack-exact). **Actual deletions:** none. The new far edge E–R1 requires different labels for the sectors of R0/E and R1. Thus a simultaneous swap is harmless, but the single swap repairing F2 is disallowed. Both first halves are free, as are every third-axis rotation, half and reserve order. With the first two *contact sectors* frozen no extension exists.

**Repairs:** every single patch deletion permits extension with those sectors unchanged and reserve labels free. Unfreezing contact sectors permits a common 30° start, using Y/E as contact and the other two bearing clusters as distinct reserves.

## F4 — inherited shared-axis blocker (101 total points)

**Exact coordinates:** `packed.py:fixture()` regenerates the reviewed 98-point deletion-minimal patch in sorted order from `../x3list/phase_pilot.py:tube`. **Actual deletions:** colour 0 at 12–15; colour 1 at 38,39,42–45; colour 2 at 72,74–76. No other deletion.

**Rule:** one shared half-open axis, even allowing each owner to permute its sector labels and borrow in its contact sector. Reserve incompatibility occurs before any loan. Inherited single-patch-deletion minimality concerns this reserve test. **Repair:** independent axes; exact enumeration finds 9,488 packed, reserve-compatible mask triples, all with no active loans. This witness supplies no pin test for these triples.
