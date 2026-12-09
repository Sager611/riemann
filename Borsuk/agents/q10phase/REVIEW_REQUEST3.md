# Q10 wave 3 — exact all-frame blocker for the shifted phase-zero fan

**Claim (certified; fresh review requested).** One finite admissible `X` at squared radius `1/3` forces a diameter-one pair in a common bottom cell for **every** transverse frame of the phase-zero fan with apex `(2/(5√3))c`, **regardless of tie assignment**. Thus the requested frame-selection implication is false. This is not a counterexample to Q10 for arbitrary six-colourings, other shifts, or nonzero phases. No Lean claim.

Normalize points by `√3`, so the radius is 1, diameter is `√3`, the contacts are `a_i`, and the shift is `H=2/5`. Write `x=(w,b)∈W²⊕Π³`, `L=max_i a_i·w`. At a frame `(c,f_0,f_1,f_2)`, the three tests for B_j are

`H−L+(f_j−c)·b ≥ 0`, and `(f_j−f_{j+k})·b ≥ 0` for `k=1,2` (cyclic indices).

Strict tests mean a unique full-fan winner. The first test compares B_j against *all* top labels.

## 1. First falsification test: the R2 equal-but-all-bad input

Equal positive deficits do not imply an all-frame obstruction. For the three matched edges of [R2 §2](REVIEW_REQUEST2.md), the base-frame pair tests are strict at all six endpoints in their respective B cells. After a 60° spin, each candidate label loses a bottom comparison at one endpoint of each edge. The planar directions of the matched endpoints are `arg f_j ± arctan(√2)`, with `0<arctan(√2)<60°`; the spin places them on opposite sides of the boundary at `arg f_j`. Other unit edges involve contacts, which strictly win top cells. The integer interval `regression()` replays both outcomes on the exact R2 coordinates. The new test is a **cover of frame space by compatible unit edges**, not a zero of an imbalance map.

## 2. One finite set, explicit coordinates

Take `a_0=(1,0)`, `a_1=(-1/2,√3/2)`, `a_2=(-1/2,-√3/2)` in W; let `e_i` be the coordinate axes of Π. Include all three contacts. Put `r=√3/2`. Include the six tips `t_i^σ=(-a_i/2,σ r e_i)`, `σ=±1`.

For `v∈V={91j/3800:0≤j≤38} ∪ {j/100:0≤j≤90}`, put

`N=(3+v²)/4`, `p=(2−v−N)/√3`, `k=√(N−v²−p²)`.

Include `s_i^σ(v,d)=(v a_i,−σp e_i+k(d_1 e_{i+1}+d_2 e_{i+2}))`. The finite set of allowed `d` is all independent signs and **both coordinate orders** of

`((M²−z²)/(M²+z²), 2Mz/(M²+z²)), 0≤z≤M, z integer, M=32768`.

Every `d` is exactly unit. Both orders ensure permutation invariance even though the checker proposes only the first order. No angular net claim is used.

Finally include three pair orbits. Read the six integer rows of `raw` in [`bottom_cert.c`](bottom_cert.c) in order; interpret a row `(s,h,b_0,b_1,b_2)` as `(s,√3 h,b_0,b_1,b_2)/10^6`. Rescale the two rows of each pair by the same factor `√3/(raw pair distance)` (distance in these interpreted coordinates). Take all images under simultaneous permutations of the `a_i` and `e_i`, with independent sign changes on the `e_i`. Every designated pair thereby remains exactly at distance `√3`. The full set is finite by the displayed ranges and invariant under this finite group, not under arbitrary transverse rotations. It is not necessary to materialize the set.

## 3. Admissibility and exact distances

Contacts have norm 1 and mutual squared distance 3. The tips have norm 1 and are within `√3` of all contacts (their W dots are `−1/2,1/4,1/4`). Opposite tips of one axis have squared distance 3; distinct axes have squared distance `3/4+3/2=9/4`. For each shell level, the checker verifies `0≤v≤1`, `p>0`, `k²>0`. Shell points have squared norm `N≤1` and contact distances squared `≤1+N+v≤3`. The squared distance `|t_i^σ−s_i^σ|²=1+N+v+√3p=3`; the other tip sign on that axis reduces it. Different-axis tip–shell distances squared are `≤1+N−v/2+√3 k<3` by replay. Two shell points at levels `v,u` have squared distance at most

`v²+u²+vu + (√(3(1−v²)/4)+√(3(1−u²)/4))² ≤ 3`,

by `2vu≤v²+u²` and `(A+B)²≤2(A²+B²)`. All these bounds hold for the full circles, so they hold for the finite angle set.

For each rescaled base endpoint `x=(w,b)` of the three extra pairs, `geometry()` checks `n=|x|²<1`, `n−2a_i·w<2` (contacts), `n+a_i·w+√3|b_i|<2` (tips), and for every level and index checks the shell squared-distance bound

`n+N−2v a_i·w+2[p|b_i|+k√(b_{i+1}²+b_{i+2}²)]<3`.

All extend to orbit endpoints by equivariance. For extra–extra pairs, compare each of the six base endpoints to each permuted endpoint; the worst sign choices give `|w−w′|²+Σ_i(|b_i|+|b′_i|)²`. Check strict `<3` except the designated partner with identity permutation. In that exception raw b signs are strictly opposed coordinatewise (checked), so its worst sign realizes the exact rescaled distance `√3`. This checks all signs and permutations by a common inverse orbit action. Thus `diam² X=3`. The contacts alone force enclosing radius ≥1: the mean of their squared distances to any center `y` is `1+|y|²`.

## 4. Full frame domain and uniform leaf tests

Represent the frame by a rotation of `c=e_2`, `f_j=(a_j,0)` in Π (reversing handedness merely swaps the last two bottom labels). The proper signed permutations of Π preserve the score problem under their simultaneous W contact permutations, since `L` is invariant. Multiply a unit quaternion for a frame on the left by a proper signed permutation to maximize its absolute scalar part. After choosing quaternion sign write it `(q_0,q_1,q_2,q_3)` with `q_0>0` (identity and coordinate half-turns can move any nonzero coordinate there). Let `u=(q_1,q_2,q_3)/q_0`. Testing a further ±90° coordinate rotation `(1,±e_i)/√2` gives `|u_i|≤√2−1<415/1000`. Testing a further proper signed permutation with quaternion `(1,±1,±1,±1)/2`, taking the vector signs opposite those of `u`, gives `Σ|u_i|≤1`. These latter rotations fix the signed body diagonal and cycle signed coordinate axes (or directly their quaternion rotation matrices are proper signed permutations). Thus one cube `[-1/2,1/2]^3`, pruned only outside these relaxed bounds, covers all frames modulo symmetries of this finite set.

At a box center `m`, the checker computes the rotation for `(1,m)/√(1+|m|²)`, using its rational matrix and interval `√3` for the template. For any `u` in the box, unit quaternions change by ≤`|u−m|`: normalize `(1,u)` along the line segment; derivative norm ≤1 since its length is ≥1. Conjugating a vector by unit quaternions changes it by ≤`2|u−m|` times its length, by the triangle inequality. Each score test therefore changes by ≤`4|u−m|`, since `|b|≤1` and the template differences have lengths `√2,√3`. For box coordinate radii `d_i` in integer grid units, `err=4 ceil√(Σ_i d_i²)` in those units is a valid simultaneous error.

A non-pruned box is accepted only by one of these tests, with interval comparisons at `m`:

1. **Strict extra edge:** both endpoints of a designated unit edge have all three lower bounds `>err` for one common B_j.
2. **Tip with every possible label covered:** for one tip, discard a label only if one bottom comparison has upper bound `<−err`. For **each** remaining label j, require the tip's top-comparison lower bound `>err` and an explicit shell partner of that same tip with all three lower bounds `>err` for B_j. At any frame in the box, the tip must take a remaining bottom label; its chosen label has a strictly winning unit neighbour. Ties at the tip cannot evade this test. Partners for different labels need not coincide.

Otherwise bisect into two closed children, or fail at the depth/work limit. Pruning tests the coordinatewise minimum of `|u_i|` on the whole box, not a sampled representative. The equality planes, poles and boundary boxes remain covered. Pull the witnessed unit edge back by the inverse signed permutation.

## 5. Replay, arithmetic, scope

Intervals have endpoints in `2^−26 ℤ`; each operation rounds out by integer floor/ceiling; squares split off zero via absolute value and square roots use integer binary search. Output endpoints are range-checked within `±16·2^26`. Integer products are then ≤`(16·2^26)^2`; rational direction numerators and positive denominators are ≤`4M²`, and their scale products fit signed 64-bit. The covering sums/coordinates are smaller; the square-root search checks input range and the largest search square fits. Floating point only proposes or skips orbit/angle candidates. A proposed angle snaps to the displayed rational `d` family; only its **exact interval tests** can accept. No float sign or sampled grid certifies a leaf. The data and checker are the proof certificate, not the preceding numerical pilots.

From repo root (single-threaded):

```sh
D=Borsuk/agents/q10phase
cc -std=c17 -O3 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all "$D/bottom_cert.c" -lm -o "$D/bottom_cert.bin"
bash .scratch/memcap.sh 290 120 "$D/bottom_cert.bin"
bash .scratch/memcap.sh 290 120 "$D/bottom_cert.bin" --mutate
rm "$D/bottom_cert.bin"
```

Normal: geometry OK (130 menu entries, 144 orbit edges), R2 control OK, **153,959 boxes; 42,402 tip leaves; 32,640 orbit leaves** (2 s, 11 MB). Mutation removes the third pair orbit from frame search, rejects an unresolved box after 8,236 boxes (exit 1). Mutation rejection is not a theorem that the smaller set has a good frame.

**Finite/compact bridge:** the explicit set is finite and hence compact. After division by `√3` it forces distance **1** for every frame and tie assignment, so the *same* set works against every `T<1`. No approximation or compact-to-finite limit is needed. The reviewed top-cell bound remains valid; it cannot save this fixed fan. Q10 itself remains open.
