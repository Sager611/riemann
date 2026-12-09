# Q10 wave 4 — frozen top, actual bottom lists

**Fresh review requested.** The exact all-frame fan blocker from R3 extends at **every** frame with the top frozen, without any top loans. For general inputs, an explicit shallow strip and six further patches can be loaned simultaneously with a uniform margin. A keep-or-borrow-top repair is insufficient even for one same-owner conflict: an exact 11-point fixture pins both endpoints to the three reserve colours. The unrestricted actual-list implication remains open.

Normalize by `√3`: radius 1, diameter `√3`, contacts `a_i`, shift `H=2/5`. Keep the original winning top labels `A_i` frozen (fix ties consistently). Put `z=c·b`, `p=b−zc`, `L=max_i a_i·w`, `m=max_j f_j·p`, `S=L+z−m`. Top competes when `S≥H`. Each bottom point may use all three reserve colours `B_j`; it may also use `A_i` iff it is at distance `<D` from every point frozen to `A_i`, where `D=√3 T`. Edges at distance `≥D` require different colours. The original bottom sector is **not** a list restriction.

## 1. First test on R3: exact extension, all frames

Use exactly the set in [R3 §2](REVIEW_REQUEST3.md), with the reviewed geometry. Colour its noncontacts by the following closed rules, before taking the bottom subset. All colour indices are modulo 3.

| Point | Reserve colour |
|---|---|
| Shell `s_i^σ(v,d)`, `v>0` | `B_i` |
| Shell `s_i^+(0,d)`, `s_i^−(0,d)` | `B_{i+1}`, `B_{i+2}` |
| Tip `t_i^+`, `t_i^−` | `B_{i+2}`, `B_{i+1}` |
| Extra-orbit endpoint roles 0, 1 | `B_0`, `B_1` |

For `v>0`, `w=v a_i` identifies the shell index and level. At `v=0`, `p_v²=25/48>11/48=k_v²`, so the unique dominant absolute transverse coordinate identifies `i`; its sign identifies `σ`. Tips have negative W rays, distinct from all shell and contact rays. Distinct extra roles cannot coincide: compare the common point to the exact partner of its role-0 representation; strict same-role or cross-orbit distances from R3 would contradict this unit edge. The same partner argument excludes coincidence of an extra point with any shell, tip or contact.

The shell–shell bound in R3 is equality only at the same level (`2vu≤v²+u²`) with opposite transverse vectors (Cauchy). If the common level is positive, the W bound also requires distinct indices. These pairs get different colours; at level 0 the unique index is the same and the sign is opposite, again distinct colours. Tip–shell equality only occurs at a matching index and sign, which has a different colour in both level cases. The opposite-sign tip pair also splits. By the verified strict orbit inequalities, every extra–extra equality is across designated roles and no extra–shell or extra–tip pair is diametral. Edges with a contact do not matter: each contact strictly wins its top label.

This argument covers the full shell circles at the *finite* level menu, not just the R3 angle grid. Each reserve class on that larger carrier is a finite union of compact circles and points, with no diametral pair. Hence these three classes have a common maximum diameter `<√3`. For any frame/tie assignment, keep the top as frozen and restrict the displayed reserve classes to the remaining points. The R2 top cap and the carrier's reserve cap give one `T<1` on **this carrier**, uniformly in the frame and ties. No large point enumeration or SAT heuristic is used.

## 2. General safe loans: shallow strip and polar patches

Set `η=1/20480`, `C=3−1/32768`, and `D_*²=3−1/65536`. These are normalized squared distance bounds except `η`, a score width. Every point with `S≥H−η` can simultaneously take any closed W owner `A_i` as far as top/strip conflicts go. Indeed in [the R2 top checker](top_cert.c), the only changed endpoint test would be `5k<4·1024−10·1024η`, for the same integer `k=2s_hi+2z_hi−t_lo` in grid units. This cutoff is `4095.5` instead of `4096`; `5k` is a multiple of 5, so the rejected boxes are identical. The relaxed owner classes have squared diameter at most the same `C`. This uses the original frozen classes and adds safe loans, not a new favourable shift assumption.

**Capacity test.** For a candidate borrower x in the ball, suppose for each i there are `λ≥0` and `g∈conv{f₀,f₁,f₂}` with

`‖(a_i,c−g)−λx‖−(99/200)λ < H−η`.

Then x is at squared distance `<299/100` from the entire enlarged top. Indeed if y with owner i were at squared distance `≥299/100`, the ball bounds give `x·y≤−99/200`. With `n=(a_i,c−g)`, `S(y)≤n·y=(n−λx)·y+λx·y≤‖n−λx‖−(99/200)λ`, contradiction.

Apply this in the six radius-`3/100` patches about `u_j=(0,f_j/2+√3 c/2)` and `v_j=(0,−√3 f_j/2+c/2)`. At `u_j` choose `(g,λ)=(−f_j/2,7/5)`: the residual Π components are `−f_j/5+(1−7√3/10)c`; `|1−7√3/10|<1/4` gives full residual norm `<21/20`. Add `λ·3/100` for a patch point and subtract `(99/200)λ` to get `<399/1000 < H−η`. At `v_j`, use `(g,λ)=(f_j,2)`: residual norm `√(1+(√3−1)²)<5/4`, so the test is `<.32<H−η`. All six centres are mutually within `3/2` (cross `u_j·v_k≥0`), so the union of the patches has diameter `≤39/25<√C`. Thus keep the original top, loan shallow bottom points to their owners, and loan remaining patch points to e.g. `A_0`. All fixed classes have squared diameter `≤C<D_*²`. Forcing these optional loans need not preserve all solutions of the full lists.

**Circle-plus-apex check.** The transverse circle `c/2+(√3/2)S¹(c⊥)` together with apex `−c` lies in the bottom; the apex is diametral to every circle point. Its three-reserve-only rule cannot give a uniform margin on the full circle plus apex. Two subdiameter classes on the circle would have disjoint closures (a point in both leaves its antipode uncovered), contradicting connectedness. The apex cannot share a class with any circle point. The `v₀` loan patch removes an open circle arc against *any* admissible frozen top. Split the residual circle by the two closed semicircles ending on the diameter through `v₀` (relative to the circle centre). Their compact traces after deleting the open arc contain no opposite pair; use two reserves there and the third at the apex. This extends **this subgraph** with a uniform margin against arbitrary frozen top classes. It does not colour other bottom points.

## 3. Shape of remaining same-owner, same-sector conflicts

For x and y write `a=|w|`, `l=|p|`, `N=|x|²` and primed versions for y. Direct expansion gives

`3−|x−y|² = (3/2)(2−N−N′) + [(a−a′)²+(l−l′)²+(z−z′)²]/2 + (2w·w′+aa′) + (2p·p′+ll′) + 3zz′`.

The two angular terms are nonnegative if they share a closed W owner and a closed original bottom sector: each corresponding plane wedge has width 120°. No bearing of a zero vector is required. If also `zz′≥0`, the height terms total at least `(z²+z′²)/2`. Thus a far edge of normalized squared threshold `3−ε` under these three conditions has both `|z|,|z′|≤√(2ε)`. At distance `√3`, same-sign edges of this type are equatorial; any nonzero W and planar components at the two endpoints must lie on opposite boundaries of their respective wedges. This does not exclude straddling edges or cross-owner edges.

**At `D_*`, each original closed bottom sector has a triangle-free far graph.** For three points with all three squared distances `≥3−ε`, `Σ_{i<j}|x_i−x_j|²=3Σ_i|x_i|²−|Σ_i x_i|²` yields each `|x_i|²≥1−ε` and `|Σ_i x_i|≤γ=√(3ε)`. In one bottom sector, `f_j·p_i≥|p_i|/2`, hence each `|p_i|≤2γ`; some point has `z≥−γ` by summing the heights. For `ε=1/65536`, `γ<1/100`; this point has `a²+z²≥1−ε−4γ²>99/100`. If `z≥0`, `a/2+z≥√(a²+z²)/2`. Otherwise `a≥√(a²+z²)−|z|`, yielding `a/2+z≥√(a²+z²)/2−3γ/2`. Using `L≥a/2`, `m≤2γ`, we get `S>.46>H`, a contradiction. Triangle-free is not bipartite: the circle `f_j/2+(√3/2)S¹(span(c,c×f_j))` (within Π) lies in that closed B_j, and regular odd polygons there have an odd cycle of diagonals arbitrarily near `√3`. This circle alone does admit the polar loan repair.

## 4. Exact barrier to one-loan repair, with actual lists

Fix `c=e_2`, `f_0=e_0`, `f_1,f_2=−e_0/2±√3 e_1/2`. Use the three original contacts and the following eight points (all scalars below are exact). Put `s=1/500`, `t=√(1/4−s²)`, `q=√11/4`, and take

`x_σ=(s a_0, t e_0+σ q e_1+σ e_2/4)`, `σ=±1`.

They have norm 1 and mutual squared distance `4q²+1/4=3`. Both have unique W owner 0 and strict B₀ (`√3 t>q`, `s+σ/4−t<H`). Their contact distances are squared `≤2+s`. For each ordered `σ,j` add a pin

`y_{σj}=( (37/50) a_j, −(7/20)e_0−σ Q_{σj} e_1+(3/10)e_2 )`,

where `Q_{σj}` is the positive root of

`Q²+(√11/2)Q=2−7601/10000−(7/10)t+(3/20)σ+2s(37/50)(a_0·a_j)`.

This equation is precisely `|y_{σj}−x_σ|²=3`. All roots are in `(1/3,489/1000)`: the RHS is in `[.73694,1.04356]` by `.499<t<.5`, while the increasing LHS at `1/3` is below `.67` and at `.489` exceeds `1.0459`, using `33/10<√11<10/3`. Thus pin norm squared is `<.7601+.489²<1`; pin–contact distance squared is `<2+.74<3`. Other-endpoint squared distance minus 3 is `−√11 Q+(3/10)σ<0`. Pin–pin squared distances are bounded by `3(.74)²+(2·.489)²<3`. This checks all pairs and preserves the exact contact radius.

Each pin strictly wins its `A_j`: its W owner is unique and `S(y)≥.74+.3−(.175+(√3/2)·.489)>H`. Consequently each x has **exactly** the three B colours in its actual list at every `D≤√3`. Neither x belongs to the shallow strip or the polar patches. At `D_*`, the frozen top is proper by R2 and x endpoints extend just by taking two different B labels. A rule that keeps the original B label unless it borrows an A cannot extend at this frame, even though the endpoints are same-owner. Deleting `y_{+0}` restores exactly `A_0` to `x_+` at `D_*`: the contact and opposite-sign pin in that class are strictly short. This is not a fixed-frame obstruction to full lists; even a 60° spin separates the two endpoint sectors without loans. Their azimuths are strictly between 0° and ±60° on opposite sides of f₀. Every pin remains top after the spin (`−f₀` is now its winning bottom direction and `S=.69`). QA: independent integer intervals enclosed all 10 designated edges at 3, the other 45 below `D_*²`, all strict winners, and the changed list on deletion.

## 5. Remaining obligation and bridge

After safe preassignments, recompute actual lists from **all** fixed points. A sufficient binary test is to give each remaining vertex two allowed choices (or pin one), including alternate B labels where necessary. For every far edge and common offered colour, forbid taking it at both ends; with binary domains these are exactly 2-SAT clauses. The strip, polar and height lemmas remove those conflicts from this test, but do not establish existence of a frame and choices with satisfiable clauses. In particular the fixed-frame pin fixture blocks choosing alternates only from the top.

**Closed-cover target at distance `√3`.** For fixed frame and compact X, let `P_i` be the trace of the enlarged closed i-owner region, adding all six patch traces to `P_0`. Let `K` be the closed residual `S≤H−η` and distances to all patch centres `≥3/100`. It suffices to cover K by six closed classes `K_i^A,K_j^B` with `diam(K_i^A∪P_i)<√3` and `diam(K_j^B)<√3`. If every admissible compact X has such a frame and cover, each cover by small open neighbourhoods of these classes works at the same frame for nearby inputs in Hausdorff distance: all nearby residuals and fixed supersets stay in the corresponding neighbourhoods by closedness of the tests and compactness of the ball. The neighbourhoods can keep a common strict margin. Compactness of the admissible Hausdorff family then makes it uniform. This condition is sufficient, not equivalent to the original lists (it reserves the optional safe loans).

A uniform finite actual-list theorem at any fixed `D<√3` would also give the compact Q10 six-colour margin directly by graph-colouring compactness on finite subsets with the contacts adjoined. The limit need not retain a particular frozen frame to establish Q10. Per-input unit-graph feasibility alone does not give this step. No Lean claim.
