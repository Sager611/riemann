# Q9 — the paired four-point blocker is geometrically impossible

**Fresh review requested.** Four compatible points with two initially monochromatic edges cannot form a far `K₄` at **any** squared cutoff `9999/10000 ≤ T² < 1` if the eight anchors and four gates are retained. This is independent of actual lists: there is no geometric input of the required type to survive the flips. At the single eligible cap `T²=1−10⁻⁷`, the full-guard 60-site witness therefore repairs with one common pair for every compatible extension by at most **four total** extra points. Arbitrary finite additions do not follow. An exact eight-extra scope test below has no `K₄`, defeats own-or-reserve on its active extras, and still admits a no-swap repair using free lists.

## 1. Certified geometric exclusion

Use the [inherited gates and simplex metric](../q9swap2/REVIEW_REQUEST.md#coordinates-and-geometry): `c=12/37`, `b=35/74`, `u=1/8`, `d²=Σ(Δμ_j)²/2+(Δs)²`. Let `Q_i=Σμ_{ij}²/2+s_i²`, `a_i=1/2−Q_i`, `t_i=|s_i|`. Anchor compatibility gives the nonnegative **anchor slacks**
\[
w_{ij}=1-d(x_i,v_j)^2=\mu_{ij}+a_i,\qquad
\sum_jw_{ij}=1+8a_i,\qquad \sum_jw_{ij}^2=1-2t_i^2+8a_i^2.
\]
In particular `−1/8 ≤ a_i ≤ 7/16`. The largest slack occurs at each maximal barycentric label; when two points share a label, their slack dot product is at least the product of their respective maxima. A nonnegative vector of mass `M>0` has maximum at least its squared norm divided by `M`.

An opposite gate with low group `U` has squared distance `Q_i+k+cΣ_{j∈U}μ_ij+2bt_i`, where `k=3/16+c²/2−c/4` (use `c²+4b²=1`). Since `μ_ij≥−a_i` and also the height difference to that gate is at most 1,
\[
t_i\le H(a_i)=\min\{1-b,(1/2-k+(1+2c)a_i)/(2b)\}.
\]
Moreover `Σw²≤(Σw)²` gives `t_i²≥−8a_i−28a_i²`. On `−1/8≤a_i≤−1/50` the right side has minimum at an endpoint, strictly greater than `H(−1/50)²` (rational check). Thus `a_i>−1/50` and the slack mass is positive.

Take `γ=9999/10000` and `δ=1−γ`. The height limit `1−b<11/20` puts all points in `W₁/₅`, whose inherited [closed half-prism cap](../q9res/REVIEW_REQUEST.md#1-untruncated-one-sided-prisms) is `1−1/640<γ`. Thus co-labelled far pairs cross the height plane strictly. Number the ends so `0,1` have positive heights, `2,3` negative, and the monochromatic pairs are `02,13`. If all six edges are far, the centroid variance identity gives
\[
\sum_i Q_i=4Q(\bar x)+\tfrac14\sum_{i<j}d(x_i,x_j)^2>\tfrac14+\tfrac32\gamma,
\qquad \sum_i a_i<\tfrac14+\tfrac32\delta.
\]
For each far edge the slack overlap satisfies `w_i·w_j < δ+8a_i a_j−2s_i s_j`, by expanding the metric. In particular on the same-wing edges `01,23`, `2t_i t_j < δ+8a_i a_j`.

The replay `slack_certificate.py` covers the four scalar intervals `[−1/50,7/16]⁴`, first tightening each upper endpoint by the sum constraint. For a surviving box set `U_i=H(upper_i)` and let `L_i=(1−2U_i²+8 min_box a_i²)/(1+8 upper_i)>0`. This lower-bounds the peak slack. Put `S_ij=δ+8 max_box(a_i a_j)` and `D_ij=max(0,L_i L_j−S_ij)`. Every candidate in the box must satisfy
\[
0\le 2t_0t_1\le S_{01},\quad 0\le 2t_2t_3\le S_{23},\quad
D_{02}\le 2t_0t_2\le 2U_0U_2,\quad D_{13}\le 2t_1t_3\le 2U_1U_3.
\]
The product of the two height products on each matching is identical. Thus negative same-wing slack, either oversized demand, or `D₀₂D₁₃>S₀₁S₂₃` rejects the box. Every other box is bisected into two closed halves of its widest coordinate; hitting the mesh floor or budget rejects the certificate. All **42,745** visited boxes close by exact rational comparisons; no angles, root approximations, search output, labels beyond the two equalities, layers, borrowers or private-blocker contacts are used. `--mutate` lowers the proposed floor and fails to close a box (outside the claimed cutoff range; not a geometric counterexample there).

## 2. Consequence at the actual lists

Keep the 60-site core and all maximum-label guards (in particular `X₀=K`). Fix `T²=1−10⁻⁷`. On four or fewer extras, [RR4 §3](REVIEW_REQUEST4.md#3-guarded-menu-for-arbitrary-multiplicities-on-both-wings) chooses an independent reserve meeting the monochromatic edges, except when two disjoint monochromatic pairs have all cross edges. This last case is impossible by §1. Indeed for two pairs select nonadjacent ends from the different pairs; for one nontrivial component reserve one height shore. If there is no monochromatic edge, reserve one active extra if needed to reduce the kept mask to three, or use RR4 §1 when none is active. Each reserved vertex is actually active and the kept hues number at most three. Apply the reviewed guarded menu with its one common pair and actual old/blocker deletions. This does not assert a four-point repair with guards absent, or with further arbitrary frozen extras besides the four.

## 3. Exact scope test: eight active extras, no `K₄`

In the order of `chain_check.sites`, use parents `(8,9,13,15,18,19,23,25)` and hues `(4,4,6,6,4,4,6,6)`. Set `ρ=10⁻⁹`. At a layer of physical sign `σ` use `(1−ρ)p+ρv_j−σρe_s`. At a gate of physical sign `σ` and low group `U` add `ρ(1_U−1/4+(e_j−1/8)/100;σ/100)` in barycentrics and height. The gate pushes beyond the hull height. On a layer support the parent alone attains sum `3/2`, the other sites attain at most 1, and the extra has sum `3/2−ρ/2`. A hull representation would need weight at least `1−ρ` at the parent and have signed height ≥`(1−ρ)h−ρb`, whereas the extra has `(1−ρ)h−ρ`. Thus the eight extras are genuinely outside `K`.

`eight_extra_check.py` encloses all distances against the 60 sites and among the extras strictly below one; each extra moves less than `2ρ`, has the stated strict hue, and the far edges are precisely those of the parents at `T²=1−10⁻⁷`. Compatibility with `K` follows by convexity. The 10 far edges on the eight extras comprise four monochromatic layer–gate edges, two same-wing layer edges, and four cross-wing gate edges. All eight extras are active. On each layer wing its two layers cannot both reserve, so at least one of their matched gates reserves; the cross-wing gate join forbids this. No exterior labelling changes the contradiction with active lists `{own,8}`. Deleting any one extra removes this induced obstruction, as replayed. On the short-guard sample (all strict rays at `ρ` and the 60 sites), the actual frozen deletions in the displayed order are `(01,23,23,∅,02,13,13,02)`; the unique role per parent and hue gives all edges by the strict margin above and the inherited unit/nonunit gap.

Full-list repair on `K`: use the original RR1 neutral repair on the core (`x₀` reserved, `L′→6`, physical gate channels `4/7`), and give each active extra the prescribed maximum colour of its parent. To check frozen old neighbours at the **same** cutoff, first transfer any far old endpoint `y` to its representative `q`, with `d(y,q)<10(1−T²)`. A far extra `z` then has a parent `p` unit-adjacent to `q`, and the checker bounds `d²(z,q)<1−ρ/10`. Hence `d²(z,y)−d²(p,y)<−ρ/10+40ρ(1−T²)<0`. Thus a forbidden frozen deletion would transfer to the parent and then activate the frozen vertex by a sufficiently short guard of the chosen hue. Every extra–extra and extra–fresh-core edge is checked using the verified parent incidences; no extra sees a private blocker. No exterior swap is used. The example refutes the inference that absence of paired `K₄` gives a global independent reserve, **not** the general common-pair implication.

## 4. Exact component projection and remaining gap

For a fixed common pair and the **actual** exterior components, let `S_b(C)` be the active requests `(v,c)` forbidden by neighbours in component `C` if its flip bit is `b`. Pinned components impose unary bans `S₀(C)`; unpinned components impose the binary bans `S₀(C)×S₁(C)` (two identical requests give a unary ban). Include off-pair fixed deletions, active edges and pins. This projects out every exterior bit exactly: leave `C` unchanged unless its `S₀` contains a chosen request; then flip it, since the clauses imply none of its `S₁` was chosen. This is the inclusion-minimal legal flip set for the chosen active row. The proof uses actual components, including infinite ones. For finitely many active quotient sites, rejected rows have finite witnesses (one conflicting neighbour, or two plus a finite exterior path, or an anchor path). With four extras total, each active private blocker has degree ≤5 and no blocker–blocker or blocker–old edges, so postpone them and colour last. Only 20 old nonanchor colours, four borrowers and four extras could have required search. `flip_projection.py` independently matches 5,994 active-row/pair/pin cases against explicit assignments on abstract graphs; its mutant drops the joint projection and is rejected. This is a graph test, not a generated geometric obstruction.

**Open:** choose one pair and a feasible projected row for arbitrary finite active additions to this witness, potentially with arbitrary frozen additions. Pairwise reachability of entries and the absence of the smallest reserve obstruction prove neither the large active colouring nor its compatibility with all exterior flips. For general retained-hull extensions, even the four-borrower palette menu need not apply: RR2’s full quotient remains, now with the paired `K₄` excluded wherever the anchors and gates are retained. Joint feasibility at one uniform cap is still required; without `B` the same-cutoff old quotient is not known. Results here are not a Lean settlement.

**Replay:** `python -BO Borsuk/agents/q9swap3/slack_certificate.py`, `eight_extra_check.py`, `flip_projection.py`, each also with `--mutate` (must fail). The asymmetric unit-`K₄` fits and moment/slack pilots were numerical only; none is an exclusion premise. The earlier [RR3 correction](REVIEW_REQUEST3.md) and RR4 claims 1–4 received no-gap verdicts; `port_geometry.py` only changes its stale module docstring.
