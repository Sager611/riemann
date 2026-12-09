# Q10 wave 4 — frozen top, actual bottom lists

**Fresh review requested.** The exact all-frame fan blocker from R3 extends at **every** frame with the top frozen, without any top loans. For general inputs, an explicit shallow strip and three polar patches can be loaned simultaneously with a uniform margin. A keep-or-borrow-top repair is insufficient even for one same-owner conflict: an exact 11-point fixture pins both endpoints to the three reserve colours. The unrestricted actual-list implication remains open.

Normalize by `√3`: radius 1, diameter `√3`, contacts `a_i`, shift `H=2/5`. Keep the original winning top labels `A_i` frozen (fix ties consistently). Put `z=c·b`, `p=b−zc`, `L=max_i a_i·w`, `m=max_j f_j·p`, `S=L+z−m`. Top competes when `S≥H`. Each bottom point may use all three reserve colours `B_j`; it may also use `A_i` iff it is at distance `<D` from every point frozen to `A_i`, where `D=√3 T`. Edges at distance `≥D` require different colours. The original bottom sector is **not** a list restriction.

## 1. First test on R3: exact extension, all frames

Use exactly the set in [R3 §2](REVIEW_REQUEST3.md), with the reviewed geometry. Colour its noncontacts by the following closed rules, before taking the bottom subset. All colour indices are modulo 3.

| Point | Reserve colour |
|---|---|
| Shell `s_i^σ(v,d)`, `v>0` | `B_i` |
| Shell `s_i^+(0,d)`, `s_i^−(0,d)` | `B_{i+1}`, `B_{i+2}` |
| Tip `t_i^+`, `t_i^−` | `B_{i+2}`, `B_{i+1}` |
| Extra-orbit endpoint roles 0, 1 | `B_0`, `B_1` |

For `v>0`, `w=v a_i` identifies the shell index and level. At `v=0`, `p_v²=25/48>11/48=k_v²`, so the unique dominant absolute transverse coordinate identifies `i`; its sign identifies `σ`. Distinct extra roles cannot coincide: compare the common point to the exact partner of its role-0 representation; strict same-role or cross-orbit distances from R3 would contradict this unit edge. The same partner argument excludes coincidence of an extra point with any shell, tip or contact.

The shell–shell bound in R3 is equality only at the same level (`2vu≤v²+u²`) with opposite transverse vectors (Cauchy). If the common level is positive, the W bound also requires distinct indices. These pairs get different colours; at level 0 the unique index is the same and the sign is opposite, again distinct colours. Tip–shell equality only occurs at a matching index and sign, which has a different colour in both level cases. The opposite-sign tip pair also splits. By the verified strict orbit inequalities, every extra–extra equality is across designated roles and no extra–shell or extra–tip pair is diametral. Edges with a contact do not matter: each contact strictly wins its top label.

This argument covers the full shell circles at the *finite* level menu, not just the R3 angle grid. Each reserve class on that larger carrier is a finite union of compact circles and points, with no diametral pair. Hence these three classes have a common maximum diameter `<√3`. For any frame/tie assignment, keep the top as frozen and restrict the displayed reserve classes to the remaining points. The R2 top cap and the carrier's reserve cap give one `T<1` on **this carrier**, uniformly in the frame and ties. No large point enumeration or SAT heuristic is used.

## 2. General safe loans: shallow strip and polar patches

Set `η=1/20480`, `C=3−1/32768`, and `D_*²=3−1/65536`. These are normalized squared distance bounds except `η`, a score width. Every point with `S≥H−η` can simultaneously take any closed W owner `A_i` as far as top/strip conflicts go. Indeed in [the R2 top checker](top_cert.c), the only changed endpoint test would be `5k<4·1024−10·1024η`, for the same integer `k=2s_hi+2z_hi−t_lo` in grid units. This cutoff is `4095.5` instead of `4096`; `5k` is a multiple of 5, so the rejected boxes are identical. The relaxed owner classes have squared diameter at most the same `C`. This uses the original frozen classes and adds safe loans, not a new favourable shift assumption.

Let `u_j=(0,f_j/2+√3 c/2)` in W⊕Π, and take the three closed patches `|x−u_j|≤1/1000`. Any two points in the union are at distance at most `√3/2+2/1000<1`. They can all take the **same** top loan even after the shallow assignments. To see this, fix j and let `y=(w,b)` satisfy `S(y)≥H−η`. If `|u_j−y|²≥299/100`, write `u=f_j·b`, `z=c·b`, `n=|y|²`. Then `u+√3 z≤n+1−299/100≤−99/100`. Hence `z≤1/(100√3)` since `u≥−1`, and `|b|≥99/200` by Cauchy, so `|w|<87/100`. Since the other two f-scores average `−u/2`, `m≥−u/2` and

`S(y)≤|w|+z+u/2 ≤ |w|+(1−√3/2)z−99/200 < 77/200 < H−η`.

Contradiction. For any point in the patch, its distance to y is at most `√(299/100)+1/1000<√C`. Thus keep the original top; give each shallow bottom point an owner loan; give remaining polar-patch points e.g. `A_0`. All fixed classes have squared diameter `≤C<D_*²`. This is a sufficient precolouring, not a claim that forcing these optional loans preserves all solutions of the full lists.

## 3. Shape of remaining same-owner, same-sector conflicts

For x and y write `a=|w|`, `l=|p|`, `N=|x|²` and primed versions for y. Direct expansion gives

`3−|x−y|² = (3/2)(2−N−N′) + [(a−a′)²+(l−l′)²+(z−z′)²]/2 + (2w·w′+aa′) + (2p·p′+ll′) + 3zz′`.

The two angular terms are nonnegative if they share a closed W owner and a closed original bottom sector: each corresponding plane wedge has width 120°. No bearing of a zero vector is required. If also `zz′≥0`, the height terms total at least `(z²+z′²)/2`. Thus a far edge of normalized squared threshold `3−ε` under these three conditions has both `|z|,|z′|≤√(2ε)`. At distance `√3`, same-sign edges of this type are equatorial; any nonzero W and planar components at the two endpoints must lie on opposite boundaries of their respective wedges. This does not exclude straddling edges or cross-owner edges.

## 4. Exact barrier to one-loan repair, with actual lists

Fix `c=e_2`, `f_0=e_0`, `f_1,f_2=−e_0/2±√3 e_1/2`. Use the three original contacts and the following eight points (all scalars below are exact). Put `s=1/500`, `t=√(1/4−s²)`, `q=√11/4`, and take

`x_σ=(s a_0, t e_0+σ q e_1+σ e_2/4)`, `σ=±1`.

They have norm 1 and mutual squared distance `4q²+1/4=3`. Both have unique W owner 0 and strict B₀ (`√3 t>q`, `s+σ/4−t<H`). Their contact distances are squared `≤2+s`. For each ordered `σ,j` add a pin

`y_{σj}=( (37/50) a_j, −(7/20)e_0−σ Q_{σj} e_1+(3/10)e_2 )`,

where `Q_{σj}` is the positive root of

`Q²+(√11/2)Q=2−7601/10000−(7/10)t+(3/20)σ+2s(37/50)(a_0·a_j)`.

This equation is precisely `|y_{σj}−x_σ|²=3`. All roots are in `(1/3,489/1000)`: the RHS is in `[.73694,.1e1+.04356]` by `.499<t<.5` (equivalently upper `1.04356`), while the increasing LHS at `1/3` is below `.67` and at `.489` exceeds `1.0459`, using `33/10<√11<10/3`. Thus pin norm squared is `<.7601+.489²<1`; pin–contact distance squared is `<2+.74<3`. Other-endpoint squared distance minus 3 is `−√11 Q+(3/10)σ<0`. Pin–pin squared distances are bounded by `3(.74)²+(2·.489)²<3`. This checks all pairs and preserves the exact contact radius.

Each pin strictly wins its `A_j`: its W owner is unique and `S(y)≥.74+.3−(.175+(√3/2)·.489)>H`. Consequently each x has **exactly** the three B colours in its actual list at every `D≤√3`. Neither x belongs to the shallow strip or the polar patches. At `D_*`, the frozen top is proper by R2 and x endpoints extend just by taking two different B labels. A rule that keeps the original B label unless it borrows an A cannot extend at this frame, even though the endpoints are same-owner. This is not a fixed-frame obstruction to full lists, let alone an all-frame one.

## 5. Remaining obligation and bridge

After safe preassignments, recompute actual lists from **all** fixed points. A sufficient binary test is to give each remaining vertex two allowed choices (or pin one), including alternate B labels where necessary. For every far edge and common offered colour, forbid taking it at both ends; with binary domains these are exactly 2-SAT clauses. The strip, polar and height lemmas remove those conflicts from this test, but do not establish existence of a frame and choices with satisfiable clauses. In particular the fixed-frame pin fixture blocks choosing alternates only from the top.

A uniform finite actual-list theorem at `D_*` (or any fixed `D<√3`) would give the compact Q10 six-colour margin by graph-colouring compactness on finite subsets with the three contacts adjoined. The limit need not retain a specified frozen frame to establish Q10. Per-input unit-graph feasibility alone does not give this uniform step. No Lean claim.
