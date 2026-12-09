# Q10 minimal failed extension

## F1: three arms of one low component, one pinned high tip (83 points)

**Exact coordinates:** [REVIEW_REQUEST.md §1](REVIEW_REQUEST.md#1-exact-two-sided-low-mesh). Keep the three contacts, `h_-`, `y_(+,1)`, `y_(+,2)`, north backbone sites `k=0,…,32` with the bridges of their 32 consecutive edges, and both extra sites and bridges of each north tail at `k=0,16,32`. Frame `c=c_0`, rays at `120°j`. At every squared threshold in `[D_*²,3]` all 77 mesh points are residual; the low far graph is the subdivided three-leaf tree. Only its outer three sites see `h_-`.

**Actual deletions:** only at `h_-`: A₀ by `a_0`, A₁ and A₂ by the two positive pins. The low points lose no A. Whichever reserve `h_-` takes, its three far low leaves delete it in three different sectors of the same component. There is no Hall representative system, even though all high B choices individually satisfy the high actual lists.

**Repairs:** remove any noncontact (80 exact checks). If a pin is gone, lend its A to `h_-`; if a low point is gone, each residual component has at most two demand sectors, so both can use different reserves other than `h_-`'s. Without the Hall restriction, keep all A assignments, give `h_-` B₁, sites B₂, bridges B₀. This is inclusion-minimal in the stated fixed-frame rule, not an 83-point size lower bound.

The **249-point two-sided** carrier is not asserted minimal: every twist within `1/100` radian of either signed axis fails (same A deletions at its one residual high tip), yet `c=e_0` permits A₁,A₂ on the two tips and Hall holds. Full lists extend at every frame. No adaptive-frame obstruction claimed.
