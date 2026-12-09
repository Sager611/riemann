# Minimal failed extensions — Open3

All at \(T=999/1000\), with contacts as the only exterior. For F1–F4 and F8–F9, \(r=1/3\) and coordinates are in the orthogonal equilateral frames of [REVIEW_REQUEST.md](REVIEW_REQUEST.md). For F5–F7, use both equilateral basis pairs of unit vectors and normalize by the verified full diameter. F10 uses the asymmetric coordinates and raw unit diameter cap of `onenear.py`. Exterior colours never move; indices are zero-based.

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

## F5 — no pure common 120° b-partition (12 total points)

**Exact coordinates:** `stars.py:stars()`, radius squared 11936615077/37284141073. Three centres (indices 0,3,6) each far from their own two leaves; no other patch edges. **Actual deletions:** centres lose 0,1,2 respectively, leaves lose nothing.

**Rule:** each b-sector must be independent on the whole patch, ignoring owners. Every patch deletion admits such an axis (`stars.py --mutate`). Relabelling sectors by owner works even on a shared axis. One independent-mask repair in coordinate order is `(2,4,0,0,4,3,0,4,3)`. Not a labelled shared-axis obstruction.

## F6 — no third reserve window below cutoff (7 total points)

**Exact coordinates:** `fork.py:fork()`, radius squared 11936650886845231/37284180774899299. The two centres (owners 2,1) are far to both leaves (owner 0); no other patch edges. **Actual deletions:** only colour 0 at each centre.

Freeze the two centres in reserves 3,4. Both leaves must use their own sector, but their smaller angular separation exceeds 120°. No third order or start works. Remove either centre and use the now-available reserve on one leaf; remove either leaf and put the other in contact. All four repairs verified with the new actual lists. Adaptive repair: `(2,1,4,0)`.

## F7 — tight reserve fork (7 total points)

**Exact coordinates:** `fork(phi=Q(1), centre_u=Q(268,1000))`, radius squared 32001745004947/99877837614063. Same far graph, owners and frozen reserve rule as F6. **Actual deletions:** none. Leaf separation is exactly 120°; the half-open contact sector still cannot contain both. `window.py --mutate` rechecks all four deletions. Freed fans admit `(2,1,4,3)`.

## F8 — three fixed reserve picks form a triangle (9 total points)

**Exact coordinates:** `sparse.py:sample()`, two 120°-orbits of `(1000,0,99950000,0)` and `(85000000,0,-50000000,0)`, divided by 10⁸. **Actual deletions:** none. The three poles need distinct colours if all are selected as reserve vertices; they have only 3,4 under that rule. With either pole choice freed, select its counterpart in reserve and keep the pole in contact. Deleting a pole leaves at most two selected reserve poles. Deleting a counterpart permits its singleton owner to put the pole in contact, when reserves are required only for two-point owners. No adaptive obstruction.

## F9 — one reserve per owner fails (12 total points)

**Coordinates:** `tripleqa.py:sample()` in the Gram-1/3 frame. Indices 0–2 are poles; a safe leaf pair in each owner has angular separation just below 120° and lies just over 120° from its pole. **Actual deletions:** none. Every fan has no active loans. With one reserve per owner, each owner must put either its pole or its whole safe pair in reserve. Every choice gives pairwise far joins of all three reserve groups, so two reserve colours cannot work.

**Repairs:** each single patch deletion restores the restricted selector (`--mutate`). Free both reserves in just one owner: e.g. colours `(0,3,4,3,1,2,4,1,2)`. All 24 adaptive compatible masks are pure. Not an adaptive obstruction.

## F10 — a wide star forces contact below cutoff (7 total points)

**Coordinates:** `onenear.py:sample()`, raw squared radius 121682961/400000000. A centre in owner 0 has exactly three far leaves in owner 2 at equilateral b bearings. **Actual deletions:** none. The leaves use one sector each, so the centre cannot use either reserve. No loan is active. Removing any leaf makes the centre's reserve choice possible again; removing the centre removes the demand. `--mutate` verifies leaf deletions. Unrestricted repair is `(0,2,3,4)` (6 pure masks). Not a full selector failure.
