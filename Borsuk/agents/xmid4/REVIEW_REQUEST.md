# Review: Open4 cap collisions vs multiplier failure

**Claim A (certified, class i).** For every squared radius `r ∈ [17/50,71/200]`, one nine-point diameter-1 set with exactly four minimal contacts defeats both T4 (`C=−7/32`) and the `c04` constant sites from B(0.365), continued on their unbounded direction cone. Both lose in cap 0. The sign of the normal and the labels of the contacts are forced. This does not refute B(0.365), other sites, or Open4.

**Claim B (certified, class i).** At each endpoint, separate nine-point witnesses defeat *every* scalar cap adjustment, even chosen after inspecting the set. For T4 keep the four nearest-contact scores and vary the cap height; for `c04` keep sites 1–4 and vary only the additive bias of site 0. Includes arbitrary tie breaking. Does not bar moving a side wall or selecting the cap by another set-dependent rule.

**Claim C (certified, class ii).** A baseline-rejected cube on the historical failed cap face of `band03625b/c04a` at cutoff 0.3625 passes on the identical shape simplex and direction cube with averaged multipliers. Its visitation in the historical traversal is not asserted. The full face and band are not certified here.

## Exact construction and verification (A, B)

Write `ρ=√(r/3)`, `H=ℝ³×{0}`; start from `(1,1,1,0),(1,−1,−1,0),(−1,1,−1,0),(−1,−1,1,0)`. Reflect the third through the hyperplane with normal `(1,1,1/500,0)` and the fourth through that with normal `(1,−1,1/700,0)` (reflection `x−2(x·n)n/(n·n)`). Multiply all four by `ρ`. `check.py` applies the BAND canonical relabeling: defect `23` largest, `02` largest side defect. The six defects are strictly ordered; sorting puts the ray strictly in the direction cone for `c04`. The exact `sites 5` constants come from `t4dep/aws/band0365/c04.in`. Where outside the original bounded cone-simplex, continuation means using those same constants, not a claim that those shapes satisfy Theorem B's hypothesis.

Add two unit chords and one orientation point. A chord `(m,u)` means endpoints `m±D(u)/2`, where `D(u)=(2u,1−u·u)/(1+u·u)` has unit length. For A, add

- `(±1/2,0,0,−11/50)` (T4 cap chord),
- `m=(1/200,−7/1000,−11/1000,−27/125)`, `u=(1/50,−47/50,−1/100)` (`c04` cap chord),
- `(0,0,0,−51/100)` (forces +normal).

For B, the entries `m₀,u₀,mⱼ,uⱼ,pole` below are scaled by `10000`; `t₀` is unscaled. The cap has index 0 and sides have indices 1–4 (T4 side j is contact `j−1` after relabeling).

| Rule; r | j; t₀ | m₀; u₀ | mⱼ; uⱼ | pole |
|---|---|---|---|---|
| c04; 71/200 | 3; −1/500 | (86,−41,−75,−2116); (272,−9423,−26) | (333,787,1849,1431); (1038,1568,−3678) | (1205,2110,−1279,−5018) |
| c04; 17/50 | 1; 2/89 | (742,−256,521,−2498); (−1066,−8971,−1257) | (1183,−894,−1790,1259); (953,−619,3759) | (1963,−1390,1425,−5051) |
| T4; 71/200 | 4; 2237/10000 | (0,−20,−39,−2244); (10000,−86,−31) | (−783,1726,−785,1380); (−909,−3808,−907) | (−1560,−1546,−1560,−5007) |
| T4; 17/50 | 1; 2393/10000 | (42,−409,427,−2493); (9931,845,−810) | (886,−887,−1756,1277); (947,−949,3859) | (1569,−1571,1433,−5100) |

**Geometry.** `interval_check.py` checks squared norms of the five noncontacts `<r`, both nominated squared lengths `=1`, every other squared distance `<499/500` (A) or `<4997/5000` (B), and point heights `<1/2` with one `<−1/2`. Positive barycentric weights `>6/25` and affine independence imply the circumball is minimal and no proper subset of its unique four contacts suffices: `Σw_i|p_i−c|²=r+|c|²`, and the barycentric coordinates at 0 are unique. Heights force the positive sign for any legal normal. For the interval, contact defects keep their order, all contact–contact squared distances grow with `r`, and the squared distance from a fixed payload point to a scaled contact is convex in `ρ`. Check endpoints of rational enclosures of `ρ`; for the payload the smallest `r` controls its strict interior. This verifies the interval, not just both endpoints.

**Cells.** For T4 in A both designated heights are strictly below `−7/32`. For c04, evaluate `ℓ_k(x)=−Σ_j c_kj〈x,p_{j+1}−p₀〉+β_k x₄+b_k` (`j=0..2`, with index `j+1` here). Each cap-minus-side difference is affine in `ρ`; at both rational enclosure endpoints every such difference on the power-cap chord exceeds `3/1000`.

For B write `a(x)=ℓ₀(x)−max_{k>0}ℓ_k(x)` (c04) or `a(x)=−x₄` (T4). Choosing threshold `t` puts `a>t` in the cap and `a<t` in the side that wins among the four fixed side scores. The checker shows for both cap endpoints `a>t₀`; the other two endpoints both have `a<t₀` and the same strict side winner `j`. Thus `t≤t₀` fails in cap 0 and `t≥t₀` fails in side j. All comparisons enforce strictness; on the radius bracket, use all side differences for cap inequalities and the affine difference against the certified side winner for side inequalities. No inactive constraint or tie can fake a crossing.

**SNAP.** Every facet plane is at distance in `(.19,.20)`. This is outside all listed thin-facet cutoffs. For fixed-centre SNAP itself, the image window contains `r_J=1/3`: `r−d²∈(.30,.319)` and `ε*≥d/(√r+d+√(1−r+d²))>.19/1.8`, so `(r−d²)/(1−ε*)²>1/3`. `SNAP.md`'s cited crux lower bound exceeds `.90`, whereas `1−ε*<.90`. Hence that uniform-margin test does not discharge the witnesses. Not a statement about SNAP⁺ or a direct colouring of an individual image.

## Distinguishing actual and certificate failures

At the same A contacts, replacing the five noncontacts with the two axial points at heights `−.51,.49` gives a diameter-1 set with only one unit edge. Both fixed rules split that edge and all other distances are strictly below `39/40` (exact check). Thus the identical outer body that genuinely bars a contact-only rule contains sets on which its cells are fine. In general, an actual unit chord in a convex relaxed cell at an admissible contact frame can be joined to the contacts to give a diameter-1 set for that *allowed* sign; a longer chord can be shortened inside the cell. To obstruct adaptive sign/threshold choice, the witness must also force the sign or combine compatible failed choices in one set, as above. A failed dual bound alone is neither such a chord nor proof that the patch is harmless.

## Exact multiplier artefact (C)

`c04a.out` fails on cap 0, direction face 0. The isolated baseline test rejects the cube on that face centred at `v*=(1,95/256,−255/256,−57/256)`, halfwidth `1/256` on the three free coordinates. `probe_patch.sh` tests that cube directly; it does not replay the traversal. With `T4PD_AVG=1` the same isolated test finds a common multiplier pair (no refinement or geometric changes). `patch_check.py` verifies it independently in rationals; worst upper residual is `<−1/1024`. The width bound is local to these directions, uniform over the full seven-vertex shape simplex.

Use `e_i=p_i−p₀` (`i=1..3`), `E=Gram(e_i)`, `ε=diag E`, `y=p₀+Σγ_i e_i`. A direction `(d,h)` tests `〈y,−Σd_i e_i〉+h z`; directions in the cube are `(T v[:3],v₃)` for the upper triangular `T` in `patch_data.txt`. The cap-minus-side halfspaces have coefficients `(c₀−c_j,β₀−β_j,b₀−b_j)` in this score convention, and the frame has `(0,−1,1/2)`. Both candidates have zero circumball multiplier. Let `θ_i` (`i=0..3`) be the four contact-ball multipliers, `Θ=Σθ`, `μ_j` the five halfspace multipliers, and `(a_j,m_j,b_j)` their halfspace coefficients. Add the nonnegative multiples of these constraints to the signed support functional. Completing the squares in `(γ,z)` bounds it by

```
D = d + Σ μ_j a_j       U = −D + 2(θ₁,θ₂,θ₃)
ζ = h + Σ μ_j m_j
G = (Uᵀ E U + ζ²)/(4Θ) + D·ε/2 + Θ − (θ₁,θ₂,θ₃)·ε + Σ μ_j b_j.
```

Ball multipliers are constant and halfspace multipliers affine in `(d,h)`, so nonnegativity at corners suffices on the cube. At fixed direction `G` is convex in the shape simplex: `E,ε,m_j,b_j` affine in defects, `D,U,Θ` fixed, `ζ²` convex. The unit-test dual norm `N=√(dᵀEd+h²)` is concave in defects. At each shape vertex `G₊+G₋` is convex in direction. Cauchy–Schwarz gives `N ≥ 〈(d,h),(d*,h*)〉_E/n`, where `(d*,h*)` is the centre direction and `n≥N(d*,h*)` rational; the numerator is nonnegative at corners hence all through the cube. Check `G₊+G₋−inner/n <−1/1024` at all 7×8 corners, then use direction convexity followed by shape convexity of `G₊+G₋−N`. This certifies that the rejection is due to the multiplier search, not a unit projection there—even on the larger body omitting the circumball. The proof uses no radius floor, only this shape simplex and patch.

## Residual obligation / bridge

At a fixed sign and fixed side scores, let `F_T={(x,y):|x−y|≥T}` in compact X and `S(x)` be the set of best side labels. Closed cap-slide can pass at threshold T iff

```
max_{F_T} min(a(x),a(y))  <  min_{F_T, S(x)∩S(y)≠∅} max(a(x),a(y)).
```

Empty extrema are −∞/+∞. Indeed every far pair imposes the strict lower bound on `t` (avoid shared cap), and every far pair with a shared best side imposes the strict upper bound (avoid shared side). Compactness and closed membership make the extrema attained whenever nonempty. A reversed strict order yields a compatible two-pair barrier to closed covers; strict side winners also rule out tie breaking. The residual Open4 shape class is unchanged: `0.3042<r<0.365` outside any conditional SNAP removal, including these fat tetrahedra. At these endpoints a surviving repair must allow more than a scalar cap bias, e.g. with frozen side winners, freely choose cap membership (finite 2-SAT: no far edge both in cap; same-side edge at least one in cap). No uniform feasibility claim. The barriers are themselves compact; any positive finite repair needs a uniform `T<1` and the existing `FiniteMargin` bridge. Claim C bounds a direction patch only, for every set inside its cells.

## Replay

From repo root, with the COMMON thread/environment caps:

```sh
D=Borsuk/agents/xmid4
bash .scratch/memcap.sh 290 20 uv run --no-project --with numpy python -O "$D/interval_check.py"
bash .scratch/memcap.sh 290 20 uv run --no-project --with numpy python -O "$D/patch_check.py"
bash "$D/probe_patch.sh"  # same isolated cube: baseline fails, averaging passes
```

Review the rule scope and sign, interval/threshold strictness, and patch-local (not global) classification. No Lean claim.
