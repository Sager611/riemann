# ℝ⁷ row 3: three exact cut failures and an adaptive extrema barrier

**Claims for review.** (1) The strict 451-cut assignment `../n7ineq/strong.json` violates three inclusion-minimal full-(M) cuts at `c=433/625`, including a mixed five-cut. Each violation survives moving the listed unit rays by at most `1/1000`. The Boolean-only failure survives arbitrary changes to the axes and radial witnesses if its four Boolean vectors are fixed. (2) Independently, on the compact contact star, any rule assigning each spherical point a maximum- or minimum-score label from seven distinct homogeneous linear scores has a part of diameter at least `√(41/47)>23/25`. The scores may depend on the input, and the choice of max or min may depend arbitrarily on the point. Neither claim decides unrestricted (M) or the row-3 cap.

## 1. Exact separation of the strict witness

Let `U_A^z(q)` mean `−q·z_A>c` for unit `q`; define `U_A^w` using `w_A`. The subscripts are **omitted** labels; a full-(M) cut cannot have a common hit if its omitted union is `127`.

For any two-label core `P`, full (M) implies the coupled coface inequality

`Σ_{i∉P} 1[U^z_{P∪{i}}(q) or U^w_{P∪{i}}(q)] ≤ 4`.

Indeed, five hits allow selecting one cap per outsider; their masks cover all labels and each has its own private outsider. This checks all mixed selections, not just the radial cofaces. At core `17={1,5}`, the middle row below gives five hits, using four free Boolean antipodal pairs and one radial witness.

| Forbidden cap list | Integer probe `Q` |
|---|---|
| `z3,z5,z81,w57` | `(-5989,1218,763,1859,-1179,1054,2274)` |
| `z19,z21,z25,w49,z81` | `(-4507,1073,1191,2934,-3543,912,1940)` |
| `z3,z21,z57,z81` | `(-5996,1066,1505,1655,-1182,922,2030)` |

Private bits respectively: `(2,4,64,8)`, `(2,4,8,32,64)`, `(2,4,8,64)`. Each union is 127. The first cut uses the *radial* replacement of `25 OR 49 = 57` in the earlier fold, not the Boolean replacement already checked. The last cut has no radial row and uses `z21` in place of the folded cut's `z5`. Its `z57` is `−z70` by antipodality.

`check_cuts.py` pins the exact 451-cut input by SHA-256. It forms the outward raw ray `r` by negating the listed Boolean ray (use the opposite sign for a complementary mask) or the specified positive integer sum of raw axes. It verifies `d=Q·r>0` and `(5000d)²>3469²(Q·Q)(r·r)` for every row. Thus the normalized dot exceeds `3469/5000=c+1/1000`. Perturbing any of the listed unit vectors by Euclidean distance ≤`1/1000` decreases its dot with the same unit probe by at most `1/1000`. All three forbidden overlaps remain strict. No floating-point step enters the certificate.

Replay from repo root:

```sh
python -O Borsuk/agents/n7ineq/verify_strong.py Borsuk/agents/n7ineq/strong.json
python -O Borsuk/agents/n7M2/check_cuts.py
```

Expect the 238-cap pair/451-cut pass at `692799/1000000`, then strict hits in all three cuts; `--opposite` on the second command must reject.

## 2. Direct rule: a nonlinear switch between max and min still fails

Let `p∈ℝ⁷`, `‖p‖²=1/3`, and take the compact star `K={p}∪{x(u)=−p/2+u/2:u∈S⁵⊂p⊥}`. Every sphere point is at distance 1 from `p`, and `‖x(u)−x(v)‖²=(1−u·v)/2`. The three contacts `p,x(u),x(−u)` average to zero and all have squared norm `1/3`, forcing that minimum squared radius by the mean squared distance to a proposed centre. No two points at distance ≤1 can support a radius greater than `1/2`. Thus this is an admissible compact three-contact input at `r=1/3`; the apex takes one of eight labels at any subunit cap.

Suppose the other seven labels are chosen from the max or min of seven distinct homogeneous linear scores on `u`, ties arbitrary, and the diameter cap is `T<√(41/47)`. Put `b=2T²−1<35/47`. On a region `R_ij` where maximum `i` and minimum `j` are both unique, the rule must have a constant mode (max or min), shared with `R_ji`. In fact the modes of `u` and `−u` agree because their lists swap and their star distance is 1. If `u,v∈R_ij` have `u·v>b`, opposite modes would give the same label to `u,−v`, whose star distance exceeds `T`. Any two points of a nonempty `R_ij` are connected by normalized convex interpolation inside it (the homogeneous strict inequalities persist and the interpolant never vanishes). A finite subdivision into pairs with dot `>b` forces equal modes along the path. No regularity of the colouring is assumed.

Subtract the average score to get a linear map `L:p⊥→H={a∈ℝ⁷:Σa_i=0}`. If `L` is singular, choose a unit kernel vector `k` and `h` with all scores distinct (the score differences are nonzero linear forms). Normalizing `±k+εh` gives two points in the same unique-extrema region with star distance tending to 1; the constant mode gives the same label. Hence assume `L` invertible.

Put `w_j=L⁻¹(1−7e_j)`, so `Σw_j=0`; choose `i` minimizing `A=‖w_i‖²>0`, and put `B=Σ_{j≠i}‖w_j‖²≥6A`. Each of the six other indices has mode `m_j` on `R_ij` (these regions are nonempty by invertibility). For a nontrivial split `S,T'` of those six indices put `x=Σ_S w_j`, `y=Σ_{T'} w_j`, `F=‖x‖²+‖y‖²`. The split is usable if some `j∈S,k∈T'` have the same mode. Indeed `Lx` is maximal off `S`, minimal on `S`; perturb its scores by `ε(e_i−e_j)`, then normalize the inverse image. This gives unique max `i`, min `j`. Do the same for `y` with `k`. The two points, or their two antipodes if the common mode is min, receive label `i`. Their chord tends to that of `x/‖x‖,y/‖y‖` (both vectors nonzero).

**Usable split with `F≥47A/12`.** In the ten unordered `3+3` splits any fixed pair sits together in four (choose its third companion). Their `F` sum is `10B+8Σ_{j<k}w_j·w_k=4A+6B`, using the sum `−w_i` of the six vectors. If the mode groups are not of size three each, all ten splits are usable; the average is at least `4A`.

Otherwise delete the split into the two mode groups and count each of the other nine twice. Also count the six splits isolating a two-subset of one mode group, each usable because its third member is across the split. In the nine balanced splits a fixed pair sits together three times if its modes agree, four times otherwise. In the six new splits the counts are four (both isolated once, neither isolated three times) and two (exclude either member when isolating from its group). Thus every pair sits together ten times in the 24 weighted splits. Their `F` sum is `24B+20Σ_{j<k}w_j·w_k=10A+14B≥94A`, yielding the stated split.

Since `x+y=−w_i`, we have `x·y=(A−F)/2≤−35F/94≤−(35/47)‖x‖‖y‖`. The chord limit on the star is at least `√(41/47)`, contradicting `T`. The test includes singular scores and all tie rules; it does not require frame symmetry or a fixed global mode. The compact star itself is the witness. For a fixed score map the proof uses finite chains and strict far pairs at `T=23/25`; no uniform finite witness against all adaptive score maps is asserted.

**Remaining.** Free Boolean centres alone have not been decided against *all* forbidden cuts. Exact infeasibility of that subsystem would already kill full (M); any feasible Boolean assignment still needs joint radial witnesses and their mixed cuts. For a direct upper rule, allowing just the two score extrema cannot work; general nonlinear label choices remain open. No arbitrary star-colouring, row closure, or Lean claim.
