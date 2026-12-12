# Joint fan: one nonregular Open5 family, sharp vertex–facet threshold

**[Independent review](review/R1_2026-12-12.md): §§1–4 ALL NO GAPS.** For every squared radius `r∈[31/100,311/1000]`, the explicit full-dimensional compact convex set below has exactly five contacts and two unit pairs. At and above `r*=(4−√6)/5`, one orientation captures both types and each type can be excluded without excluding the other. Reversing the fan excludes both and gives closed traces of squared diameter `≤347/350` throughout the family. The sign threshold `r*` holds for **every** regular fan cell, not just this family. Neither result settles Open5.

## Rule and falsifier

Work in `H={v∈ℝ⁵:∑vᵢ=0}` (isometric to ℝ⁴), indexed 0–4. For compact `K` centre its minimum ball at 0. Allow every orthogonal `T:H→H` (the four orientations below have determinant +1). Put `M_T(x)=argmax_i(Tx)ᵢ`. Choose `T` per set; use the five closed traces `i∈M_T(x)`, then assign a point in several traces to the smallest index if a partition is needed. Any permutation of colour *names* is irrelevant to closed feasibility; changing `T` can change which points share a trace. No apex shift or recolouring outside the traces.

In the unrotated cell `i` the four unit rays are `w_j=(𝟙−5e_j)/(2√5)`, `j≠i`; their Gram matrix is `G=(5I−J)/4`. Indeed the coefficient on `w_j` is `(2/√5)(v_i−v_j)`. For a unit pair with shared label `i`, write its transformed endpoints as `As,At` in those rays (`s,t≥0`). Classify by `q=s−t`: **balanced** if an admissible sign assignment has two plus signs, **vertex–facet (VF)** otherwise if it has one or three plus signs. Admissible means `σ_jq_j≥0` in every coordinate. In this band no shared-cell unit pair has a zero coefficient difference or a constant sign (§1). Thus the classes are disjoint and exhaust captured unit chords; unit pairs with no common label are the already-separated remainder. This is the sign definition, not a restriction that both endpoints lie on the cone boundary.

Let `F_B,F_V⊂O(H)` consist of orientations excluding the corresponding class from all closed traces. The closed-cell fan rule fails if `F_B∩F_V=∅` on the *whole* group for one admissible `K`. Such a failure is **joint-only** if both sets are nonempty. A fixed fan or a sampled subset of orientations cannot show this. In the family below the unit-pair list is exact; equivalently, for each listed edge and common label `i` classify by rank of `(T(x−y))_i` among its five coordinates: rank 3 is balanced, rank 2 or 4 is VF (rank 1 or 5 is impossible, and the coordinate at `i` cannot tie). These conditions define the same feasible sets on the whole group, not just on the four controls.

## 1. Exact cone threshold

Set `p=s+t`, so `|q_j|≤p_j`, and let `‖v‖_G²=vᵀGv`. Then `‖p‖_G²+‖q‖_G²=2‖As‖²+2‖At‖²≤4r`. For fixed `p` and `σ`, write `q=σ⊙z`, `0≤z≤p`. The strictly convex function `‖σ⊙z‖_G²` is bounded by its maximum over box corners. This uses convexity on the actual box, even when some `p_j=0`.

- **Proper support** `I` of size `k≤3`: minimizing `‖p‖_G²` over the remaining coordinates freely sets them all to `∑_{j∈I}p_j/(k+1)`. Hence `‖p‖_G²≥(5/4)(∑_I p_j²−(∑_I p_j)²/(k+1))≥(5/4)∑_I p_j²/(k+1)`. Since `‖q‖_G²≤(5/4)∑_I q_j²`, any such `q` (not only a corner) has `‖q‖_G²≤4‖p‖_G²`. A unit chord would require `r≥5/16`. In particular there is no zero `q_j` here, and a pair cannot share two closed labels (a second common label would force `q_j=0`).
- **Full corner, constant sign:** `q=±p`, so the ratio `‖q‖_G²/‖p‖_G²` is 1. The corner bound including proper corners is at most 4, again impossible here.
- **Full corner, 1:3:** write `Ap=u+v, Aq=u−v` up to sign, with `u=a w_j` and `v` a nonnegative combination of the other three rays. If their coefficients sum to `b`, then `u·v=−ab/4` and `‖v‖²≥b²/6`, by the Gram formula and Cauchy. Put `g=√6/4`. Then `−2u·v≤2g‖u‖‖v‖≤g(‖u‖²+‖v‖²)`, giving ratio at most `(1+g)/(1−g)>4`. Equality requires all three coefficients equal and equal endpoint norms. The same bound holds throughout the box; a proper corner cannot attain it and strict convexity rules out any noncorner equality.

Thus any captured VF unit pair requires `r≥[1+(1−g)/(1+g)]/4=r*`. At equality both endpoints are on the enclosing sphere, one on a vertex ray and one on the opposite facet-centroid ray, up to order, cell and ray permutation. Conversely those endpoints give the equality chord. Below `r*` only balanced captures are possible; above it VF can occur even strictly inside a cell (§3). This closes the gap between the certified no-VF bound `0.3101` and `r*` in [capture2](../capture2/CAPTURE2.md). The old threshold witness in [pull4](../pull4/MINIMAL_FAILURES.md) was Open3.

## 2. One compatible family

Let `s*=√r*`, `h*=√(r*−1/4)`, `f=(w₂+w₃+w₄)/√(3/2)`, `x*=s*·w₁`, `y*=s*·f`. Thus `‖x*−y*‖=1`. Define the orthonormal frame

```
b = (x*+y*)/(2h*)                 d = x*−y*
t = (w₂−(w₂+w₃+w₄)/3)/√(5/6)     n = (w₃−w₄)/√(5/2).
```

The Gram formula gives unit `f,t,n`, with `t,n` orthogonal to `w₁,f` and to each other; equal norms of `x*,y*` give `b·d=0`. Set `h=√(r−1/4)`, and use the following seven points, with `a₀=e₀−𝟙/5` and `ε=1/100`:

```
x = h b+d/2                       y = h b−d/2
κ₀=n                               κ±= ±(8/17)t−(15/17)n
z_j=−h b+κ_j/2                      j∈{0,+,−}
B=(w₁+w₂)/√5+εa₀                  C=(w₃+w₄)/√5+εa₀.
```

`K` is their convex hull. The five `x,y,z₀,z₊,z₋` have squared norm `r`; `B,C` have squared norm `3801/12500<31/100`. The unit pairs of generators are `xy` and `BC`: the former differs by `d`; the latter has difference `(0,−1/2,−1/2,1/2,1/2)`. All other squared distances are `≤97/100`:

| Pairs | Uniform check |
|---|---|
| `x/y` vs `z_j` | `4r−1/2`. |
| `z_j` vs `z_k` | Max `16/17` from the transverse triangle. |
| `x/y` vs `B/C` | At `h*`, `ε=0`, the smallest dot product is `−s*/(2√5)>−3/20` by the ray Gram matrix. The change has absolute value `<(1/400+1/100)(3/5)=3/400`, since `|h−h*|<1/400` and endpoint norms `<3/5`. Thus the squared distance is `<311/1000+3801/12500+63/200<97/100`. |
| `z_j` vs `B/C` | Both `B,C` have `b`-component `<3/10`: writing `w₁,f` with common `b`-component `h*/s*<5/11`, the larger upper bound is `(5/11)(1+1/√6)/√5+1/100<3/10`. The transverse components are `±t/√6`; hence the dot product is `≥−3/40−5/51` using `h<1/4`, `1/√6<5/12`. This yields squared distance `≤311/1000+3801/12500+2(3/40+5/51)<97/100`. |

The displayed `h` bound follows from `r*` lying in the band and the difference of square roots (`h>6/25`); all estimates include both band endpoints. The exact replay checks all 19 nonedges by rational intervals, separately from the bounds in the table.

The convex hull has diameter one: write two points as mixtures of the generators and apply convexity of squared norm to the weighted differences. Equality needs every difference of positive product weight to coincide by strict convexity. Fixing either endpoint index then forces singleton support for the other. So `xy,BC` are also the *only* unit pairs in `K`.

Give `x,y` weights `1/4` each, and the three `z` weights `(30,17,17)/128`. These are positive, sum to 1 and give centre 0. Their weighted mean squared distance from any candidate centre `a` is `r+‖a‖²`, so the minimum ball is exactly `B̄(0,√r)`. Only the five named points meet the sphere, by strict convexity and the interior norms of `B,C`. Their affine differences span `d`, the two transverse directions, and a vector with `b`-component `2h≠0`; thus the centre representation is unique and cannot use fewer contacts. They are nonregular since just one of their squared distances is 1. This is an Open5 family, not an Open3/4 witness with extra unbalanced points.

## 3. Feasible-set comparison

Use four score transformations: `I`; `T_B` rotating `(e₁−e₂)/√2` to `(e₃−e₄)/√2` and the latter to `−(e₁−e₂)/√2`, fixing their orthogonal complement; `T_V` negating `span(t,n)` and fixing `span(b,d)`; `−I`. All are rotations in four dimensions. No colour names change. In the same `K` their captured unit pairs are:

| Orientation | `r<r*` | `r=r*` | `r>r*` |
|---|---|---|---|
| `I` | `BC` balanced | `BC` balanced, `xy` VF (boundary) | `BC` balanced, `xy` VF (both interior) |
| `T_B` | `BC` balanced | `BC` balanced | `BC` balanced |
| `T_V` | none | `xy` VF (boundary) | `xy` VF (both interior) |
| `−I` | none | none | none |

Details. At `h*` put `L=s*/(2√5)>3/25`, `τ=√(2/3)`. The scores of `x*,y*`, in units `L`, are `(1,−4,1,1,1)` and `τ(3,3,−2,−2,−2)`. Varying `h` adds `u(x*+y*)` to both, where `u=(h−h*)/(2h*)`, `|u|<1/100`. At `I`, the respective max lists are `{2,3,4}/{1}` below, `{0,2,3,4}/{0,1}` at equality, and `{0}/{0}` above: the sum has unique max 0, and `‖x−x*‖=‖y−y*‖<1/400` keeps every strictly lower score from passing the top group. The difference ranks at common label 0 give one plus and three minuses. `B,C` both have sole max 0 (shift by `εa₀`), with a 2:2 sign pattern.

`T_B` fixes `B,C`; at `h*` it sends the scaled endpoint score vectors to `(1,−3/2,−3/2,−3/2,7/2)` and `τ(3,1/2,1/2,1/2,−9/2)`. The unique max labels `4/0` persist under a score-gap change `<1/200`. `T_V` fixes `x,y`; it sends the last three coordinates of any vector to twice their mean minus the original. Thus `B,C` have sole max labels `2/0`. Under `−I` the max lists are the original minima: `{1}/{2,3,4}` and `{1,2}/{3,4}`. Every other score is lower than the max by at least `2/5`: for `x,y` the base gap is at least `5Lτ>12/25` and loses `<1/200`, and for `B,C` it is at least `1/2`. The common lists are disjoint, including at exact ties. The table is for closed cells; the equality VF example alone need not block a partition that breaks ties.

Below `r*`, `F_V=O(H)` and `F_B` is proper and nonempty. At and above `r*`, the sets are incomparable (`T_B∈F_V∖F_B`, `T_V∈F_B∖F_V`), their union is proper (`I` is in neither), and their intersection contains `−I`. These are actual changes of which points share a label, not permutations of names. The joint intersection contains every rotation with `‖T+I‖op<1/4`: moving a score difference changes it by at most `√(2r)‖T+I‖op<1/4`, smaller than the exclusion gaps.

## 4. Compactness and a uniform strict margin

For any compact diameter-one `K`, no common unit pair in each closed trace implies that the maximum distance *attained* there is `<1`. This also holds for parts whose closures have no unit pair; simply excluding unit pairs from nonclosed parts is insufficient. The family has a quantitative bridge from its seven generators to the entire hull:

For a point in a reversed cell, a generator not in that cell has weight at most `5/7` in every mixture representing the point, provided it is an endpoint of either unit edge. Indeed its score gap against the chosen label is at least `2/5`, while every other generator has the opposite gap bounded by `√(2r)<1`. Denoting its mixture weight by `a`, the cell inequality forces `0≥(2/5)a−(1−a)`. Each unit edge has at least one generator outside the cell. For two representations with weight vectors `α,β`, the mass on ordered unit pairs is `≤5/7`: if one vector has all entries `≤5/7`, use that the two edges form a matching; otherwise the two entries `>5/7` cannot be partners, so nonedge mass exceeds `(5/7)²>2/7`. Convexity and the nonedge bound now give `‖v−w‖²≤97/100+(3/100)(5/7)=347/350` in every reversed closed trace. Thus ties may be assigned freely within those traces. The bound holds on the whole family; for a recentered congruent copy `UK` use `T=−U⁻¹`, not a fixed ambient `−I`.

## Replay and next test

See [controls](MINIMAL_FAILURES.md) and `python -B -O Borsuk/agents/open5joint/check.py`. Review the proper-support completion and equality case, the affine/diameter checks, the four exact orientation outcomes and the hull margin. No full-band row result or Lean claim. Retry reversal on an enlarged family only after finding a jointly compatible unit pair in a reversed closed cell, with all new endpoints strictly inside the ball; otherwise such additions supply no unit-pair obstruction to the reversed fan.
