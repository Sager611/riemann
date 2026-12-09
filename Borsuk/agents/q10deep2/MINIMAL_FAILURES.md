# Q10 minimal failed extension

## F1: three arms of one low component, one pinned high tip (83 points)

**Exact coordinates:** [REVIEW_REQUEST.md §1](REVIEW_REQUEST.md#1-exact-two-sided-low-mesh). Keep the three contacts, `h_-`, `y_(+,1)`, `y_(+,2)`, north backbone sites `k=0,…,32` with the bridges of their 32 consecutive edges, and both extra sites and bridges of each north tail at `k=0,16,32`. Frame `c=c_0`, rays at `120°j`. At every squared threshold in `[D_*²,3]` all 77 mesh points are residual; the low far graph is the subdivided three-leaf tree. Only its outer three sites see `h_-`.

**Actual deletions:** only at `h_-`: A₀ by `a_0`, A₁ and A₂ by the two positive pins. The low points lose no A. Whichever reserve `h_-` takes, its three far low leaves delete it in three different sectors of the same component. There is no Hall representative system, even though all high B choices individually satisfy the high actual lists.

**Repairs:** remove any noncontact (80 exact checks). If a pin is gone, lend its A to `h_-`; if a low point is gone, each residual component has at most two demand sectors, so both can use different reserves other than `h_-`'s. Without the Hall restriction, keep all A assignments, give `h_-` B₁, sites B₂, bridges B₀. This is inclusion-minimal in the stated fixed-frame rule, not an 83-point size lower bound.

The **249-point two-sided** carrier is not asserted minimal: every twist within `1/100` radian of either signed axis fails (same A deletions at its one residual high tip), yet `c=e_0` permits A₁,A₂ on the two tips and Hall holds. Full lists extend at every frame. No adaptive-frame obstruction claimed.

## F2: a second same-tag rotation fails at the diameter, before lists

**Exact coordinates:** retain copy 0's north site `X` at backbone azimuth index 4 and copy 1's north bridge `Y` for backbone edge 8–9, using §1 of the first request. Copy 1 applies `(e₀,e₁,c₀)→(e₁,c₀,e₀)` in Π, with W unchanged. These are points (0,13) and (1,137) in `copies.c --mutate`; their squared distance is at least `805328797/268435456>3`. This two-point incompatibility core is minimal for failure of the diameter test. More generally [REVIEW_REQUEST2.md §1](REVIEW_REQUEST2.md#1-no-two-different-lines-under-a-pure-transverse-rotation) rules out every pair of different same-tag lines, not just this roll.

**Actual deletions / repairs:** none to compute because the union is inadmissible; recolouring cannot change that. Rotate W by 120° on copy 1 as well to keep the same transverse placement with a different tag; then all cross pairs are short even at `D_*`. Adding the third orthogonal line with the third tag is compatible but still admits a Hall frame.
