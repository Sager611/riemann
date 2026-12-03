# Brief fanwit — n = 4: finite blocking witnesses for fully set-dependent fans (rotation and apex chosen per K)

## Context
Read Borsuk/LEDGER.md; agents/open5/KKM.md and STATUS.md; agents/open3b/STATUS.md (CF, UB, NC barriers); agents/crux3/STATUS.md; agents/t4dep/STATUS.md (where contact-dependent rules fail); agents/ub/M1.md.
- **Theorem KKM** (open5, proved). For a FIXED frame (power diagrams of the contacts, or a fan with fixed rotation) with offsets chosen after seeing K, the rule fails on K iff it fails on a subset of at most 10 points. The margin of the frame rule is decided by 10-point blocking sets.
- **Where fixed frames fail** (open5, t4dep, certified or numerical):
  - Power diagrams with per-K weights are dead for five contacts up to r = 0.371 (certified, PowK).
  - Fixed-rotation fans with per-K apex work only from r ≈ 0.36.
  - Contact-dependent rules fail for four contacts below r ≈ 0.357.
  - Below about 0.345 the rotation itself must depend on K.
- **Numerically, fully set-dependent central fans (rotation Q ∈ O(4) and apex chosen per K) were never blocked** at T = 0.95 on any adversarial set (low5, open3b, cex4, crux3).
- The union-bound proof of that (Haar-random Q) is parked: local and capacity-only bounds are barred at r = 1/3.

## Goal (one decision)
Do fully set-dependent fans work on the open rows?
1. **Witness theorem.** Prove a finite-witness theorem for frames with K-dependent rotation and offsets: if every (Q, b) has a cell containing a far pair of K, then some subset of K with at most N points (N explicit) blocks every (Q, b). Use the parameter space O(4) × simplex; candidate tools are KKM-type lemmas on products, degree or Lusternik–Schnirelmann arguments, or Helly-type reasoning with the closed sets B_s(Q).
2. **Use it.** With N explicit, the question becomes a finite-dimensional semi-algebraic problem. At the crux points (three contacts at r = 1/3; four regular contacts at r = 1/3; the worst five-contact sets near 0.36–0.372), either find an exact admissible N-point blocker (refutes the route) or certify that none exists with a uniform margin (settles that configuration).
3. If no witness bound holds, give an explicit family showing that blocking sets must grow without bound, which is a barrier.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes.
- Get fresh reviewer verdicts. Use exact or interval certificates.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes).
- Coordinate through your STATUS.md: open3b (Open3), crux3 (Open4), open5 (Open5).
