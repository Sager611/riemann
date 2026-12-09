# Minimal failed extensions — ℝ⁶, r=3/8

All exact unit cores below concern the indicated prescribed frame and all closed branches, not an adaptive obstruction. A failed fork is deletion-minimal on its four branch copies; the full ambient witness need not be inclusion-minimal.

## F1 — every aligned recycled choice fails, without a direct pair

**Coordinates:** [COORDS_LOANS.md](COORDS_LOANS.md). For recycled \(k\), the strictly recycled \(q_k\) has forced branch copies 0 and 2. These delete contact choices 0 and 2, respectively, at the indicated two high branches. The sole remaining colour at both is \(4+j\) (dedicated cone \(j\)); their unit edge prohibits it.

| Recycled \(k\) | Contact 0 deleted at | Contact 2 deleted at | Shared \(j\) |
|---|---|---|---|
| 0 | \(m_{23}\) | \(m_{12}\) | 2 |
| 1 | \(m_{23}\) | \(m_{02}\) | 2 |
| 2 | \(m_{01}\) | \(m_{03}\) | 0 |
| 3 | \(m_{01}\) | \(m_{02}\) | 0 |

Here the transverse index \(j\) in the last two rows is an original tetrahedral index; it carries a dedicated colour when the recycled index is 2 or 3. Only branch contact or dedicated choice is permitted; the recycled hub cannot borrow. In a fixed core dropping any one copy permits a choice (the corresponding lift can contact, or the other lift can dedicate alone). Simultaneous tie-independent strict versions at every \(T<1\) follow by one common thickening; direct-gap bound survives. Free the frame: quaternion \((10,1,1,1)\), recycle 0, default choices give every branch squared diameter \(\le3/4\) on the 14 points. See [REVIEW_REQUEST.md §3](REVIEW_REQUEST.md#3-a-minimal-loan-fork-can-block-all-four-of-those-aligned-recycled-choices).

## F2 — 24 rational hub points, diagonal frame only

**Coordinates:** `hubs.py:points()`, axial simplex chart. Recycle \((+++)/\sqrt3\). On the three-point core `k0:1`, `x:-1`, `y01`, the hub supplies forced branches 0 and 1. Its unit edges delete 0 at `x:-1` on closed cone 1 and 1 at `y01` on cone 1. The two borrowers are mutually unit, so the shared dedicated colour is forbidden for the pair. No permitted move in the core; remove a copy and there is an available contact or a lone dedicated choice. All 24 points admit a cover in rational quaternion \((-15,26,-21,25)\) (trial 3), checked with all branch copies. The four branch copies of this core do not transfer to that frame.

## F3 — continuous hub ring, axial frame only

**Coordinates:** [COORDS_RING.md](COORDS_RING.md). Recycle along \(n\). For any dedicated site \(j\), \(q_{+,-v_j}\) forces its two contact copies 0,1, deleting 0 at \(x_-\) and 1 at \(y_{v_j}\) on their common \(j\)-branch. The same three unit edges and four literal lists as F2 give a minimal fork. Recolouring is restricted to the guard's two lists. Tilting the axis relative to the fan to \((4,4,-1)/\sqrt{33}\) gives an exact default-guard cover for the entire compact ring model; the numerical fork screen is not used in that proof.

## F4 — positive deficits, four simultaneous strict cone forks

**Coordinates:** [REVIEW_REQUEST3.md §3](REVIEW_REQUEST3.md#3-positive-deficits-defeat-all-four-aligned-choices-on-open-neighbourhoods), six ordered lifts at deficit 1/40 plus the two tetrahedra. Unit branches:

| Recycled vertex | Lift pair (one-based) | Deleted contacts, in pair order | Shared original cone index |
|---|---|---|---|
| 0 | 5,6 | 2,0 | 1 |
| 1 | 3,4 | 0,2 | 0 |
| 2 | 1,4 | 0,2 | 0 |
| 3 | 2,3 | 2,0 | 0 |

The hub is forced in both indicated contact branches. The borrowers' cone and nearest comparisons are strict and their unit edge prohibits the common dedicated colour. Dropping either hub copy or either borrower fixes that core. No admissible recolouring in its original frame; the larger roll `(10,1,1,1)` escapes on the whole input. The direct gap survives the alignment. This falsifies infinitesimal-roll clearance with positive deficits, not adaptive clearance.
