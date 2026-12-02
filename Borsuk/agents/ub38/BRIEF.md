# Brief ub38 — n = 4: the union bound (UB) above r = 1/3, using contact structure (m ≥ 4)

## Context
Read Borsuk/agents/ub/STATUS.md, M1.md and MACHINERY.md; agents/low5/STATUS.md, NOTE.md, UB5.md and exact/README.md; agents/crux3/STATUS.md (UB₄ numerics, ub_exact/); Borsuk/LEDGER.md.
- **UB.** E_1(X) is the expected number of cells of a Haar-random central regular-simplex fan (apex at the ball centre) that contain a diametral pair. If E_1(X) < 1, X splits. UB(1) on a compact row gives a uniform margin, and Lean's FiniteMargin then gives the row.
- **Proved** (ub): every set with r ≤ 0.301 (any contact type). Local union bounds are barred at r = 1/3 (MACHINERY §3, §7). Agent cap attacks r ≤ 1/3 with a global capacity inequality.
- **Your range: 1/3 < r ≤ 3/8,** where contact normal form forces m ≥ 4 contacts. It contains Open4 on (1/3, 0.369) and Open5 on (1/3, 3/8). Five contacts with r ≥ 3/8 are already closed (dr5, R084).
- **Numerics:** the worst Open4 set has E(0.999) ≈ 0.72 (r = 0.365, short-edge vertex). The worst Open5 set has E_1 ≈ 0.81 and E(0.999) ≤ 0.93 (r = 0.372). E(0.99) > 1 on six exact five-contact sets, so UB at T = 0.99 fails while UB(1) may hold.
- **Ceilings:** Open5Fin at r ≈ 1/3 is false for margins η > 9.723 % (DRAT, low5).

## Goal
Prove UB(1), or any rule with a uniform margin, for all compact X with 1/3 < r ≤ 3/8 and m ≥ 4 contacts.
- Use the contact geometry: four or five contacts on the circumsphere at mutual distances, Jung-type constraints and the T4 deep cap. Diametral pairs near the circumsphere are then confined, so the needed capacity bound should be easier than at 1/3.
- A rigorous result on any sub-range that removes an obligation counts, for example all of Open4.
- If it fails, give an exact admissible set with E_1 ≥ 1 in the range (a decision for the UB route), or a precise barrier.

## Method
- cex4 and crux3 have exact adversaries; read them.
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes.
- Get fresh reviewer verdicts. Use interval certificates for constants.
- Coordinate: crux3 keeps set-dependent rules on Open4; you own the rigorous UB on (1/3, 3/8].
