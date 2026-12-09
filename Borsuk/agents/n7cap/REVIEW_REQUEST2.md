# Wave 3b: a five-cap obstruction for the regular two-level face template

**Full (M) at `c=433/625`: undecided.** No exact unrestricted feasible point or infeasibility certificate. The star and SNAP⁺ cap remain open. Do not infer a colouring from feasibility of this necessary system.

## Exact: every regular 38:38:24 triple-face assignment fails (M)

Assume the seven singleton axes are regular, and each **three-label** radial face witness has positive coefficients `38,38,24` in some order. No constraints on other face witnesses or nonsingleton antipodal centres are needed for this obstruction. Rotate the singleton axes to `(7e_i−1)/√42` in the coordinate-sum-zero hyperplane. Then each triple face witness `w_A` is a normalized ray with entries `166,166,68` on `A` and `−100` elsewhere.

Call the two indices weighted 38 the high pair. There are 35 triples and 21 possible pairs, so some pair `P={i,j}` is the high pair in at least two triples. Consider the five witnesses for `A=P∪{k}`, `k∉P`. For each outsider `k`, record whether this witness weights **i**, **j**, or **k** low. There are at most three outsiders of the first two types combined. Swap `i,j` so type-i has at least as many as type-j. Order coordinates as `(i,j | type-i | type-j | type-k)`.

| Counts i,j | Integer probe q (grouped in this order) |
|---|---|
| 0,0 | `(5,5; ; ; −2,−2,−2,−2,−2)` |
| 1,0 | `(88,88; 4; ; −45,−45,−45,−45)` |
| 2,0 | `(81,81; −3,−3; ; −52,−52,−52)` |
| 1,1 | `(81,81; −3; −3; −52,−52,−52)` |
| 3,0 | `(666,814; −114,−114,−114; ; −569,−569)` |
| 2,1 | `(12654,15466; −2334,−2334; −1298; −11077,−11077)` |

In each case `sum q=0`. For every one of the five relevant rays `r`, `q·r>0` and `625²(q·r)²−433²(q·q)(r·r)>0`. The minimum slacks in table order are `800798046720`, `160585518853984`, `63668545734192`, `63668545734192`, `1187844016309552`, `42066169611524016`. Thus `−q/‖q‖` lies in every open cap centred at `−w_{P∪{k}}`. Those caps allow only the complements of `P∪{k}`. Their intersection of palettes is empty, since the five triples cover all seven labels; every proper subfamily has a common allowable label. This is a five-way obstruction, not a failed pair inequality.

**Pairwise control.** `face_candidate.json` is an integer ray table within this template (normalize each ray). Raw weights are uniform at masks of sizes 1, 2, 6; at sizes 3, 4, 5 they are `38/24`, `31/19`, `26/16` (two high indices). `face_sat.py --check` verifies exact face membership, singleton inequalities `v_i·w_A≥γ` for `i∈A` and `v_i·w_A≤c` for `i∈A, |A|≥2`, every shared-label pair `w_A·w_B≥−c`, and every coface cap pair `w_A·w_B≤−γ` if `A∪B=[7]`. These are all pair tests on the subsystem of `−w_A` caps and positive singleton caps (the negative singletons already arise as `−w_{\{i\}}`). No SAT trust for positive table replay. The table is not an assignment of all antipodal centres.

## Exact propagation cut for the repeated unsymmetric failure pattern

Take a proper common core `I` disjoint from indices `i,j` and put `a=z_{I∪{i}}`, `b=z_{I∪{j}}`, `u=−w_{[7]\{i,j}}`, with both masks nonempty proper. Both `{a,b,u}` and `{−a,−b,u}` must pass (M): the first two palettes intersect in `I` or in `[7]\(I∪{i,j})`, disjoint from `{i,j}`. Put `s=(a+b)/2`, `d=(a−b)/2`, `α=s·s`, `h=|s·u|`, and `B=‖proj_{d⊥}u‖²` (take `B=1` if `d=0`). If `α,B>c²`, a necessary inequality is

`h ≤ c² − √((α−c²)(B−c²))`.

Indeed `s⊥d`; use the sign of the pair making `s·u=h` and project its triangle perpendicular to `d`. For a projected segment point `t s + (1−t) proj u`, squared norm minus `c²` equals `t²(α−c²)+(1−t)²(B−c²)+2t(1−t)(h−c²)`. A strict violation of the inequality makes this positive throughout `[0,1]` by completing a square. Projection cannot increase norm. The inequality can be checked by sign and squaring; it is necessary, not a global contradiction.

## Exact encoding without a convex-weight variable per cut

Given actual unit coordinates, let `G_K` be the Gram matrix of a nonempty subset `K` of a cut `S`. The cut passes iff some `K⊆S` meets either polynomial test:

- `det G_K>0`, `r=adj(G_K)1≥0`, and `c²(1ᵀr)≥det G_K`.
- `det G_K=0` and every entry of `adj(G_K)` is positive.

For the first test, normalize `r` to sum one; its squared norm as a convex combination is `det G_K/(1ᵀr)`. For the second, a column of the adjugate is a positive null vector. Conversely choose an affinely independent active support of the closest convex-hull point `b`. If `b≠0`, first-order optimality on that support gives `G_K λ=‖b‖²1`; `G_K` is invertible because affine independence rules out a zero-sum dependence and any other dependence would put 0 in the affine span, contradicting this nonzero projection. If `b=0`, a minimal support has rank `|K|−1` with positive null vector, so its Gram adjugate is a positive scalar times that vector's outer product. These tests keep equality and degenerate faces; take Gram entries from rank-six coordinates, not a rank-free SDP.

Write face rays as `w_A=∑_{i∈A} β_i v_i` with `‖w_A‖=1`. The singleton pair cuts give `γ≤v_i·w_A` and `v_i·v_j≤−γ` for distinct singleton axes. Consequently `1≤S=∑β_i≤1/γ` (triangle inequality and `1=∑β_i v_i·w_A`) and `β_i≥γ(1+S)/(1+γ)≥2γ/(1+γ)` (dot with `v_i`). This gives an exact bounded box for the face variables. No general solver verdict from this encoding.

## Numerical pilots (pair/triple only)

| Model | Max pair / squared triple miss at recorded iterate | Result |
|---|---:|---|
| C₇, regular singleton axes | .02941 / .02332 | no fit |
| Free axes and faces, quadratic penalty | .04735 / .00735 | no fit |
| Free, warm cyclic start and quartic penalty | .01696 / .00957 | no fit |

`fit_triples.py` used `c−.00025` to reserve rounding slack; all 260,582 minimal triples in free runs, no length-four through six checks. The warm run's worst pair was `z_15,z_113` (complementary four-sets meeting once); worst triple `z_11,z_74,−w_62` (one exchange, as above). These failures do not exclude any unrestricted configuration. Lowering optimiser loss alone is not a reopen trigger: need a candidate with every exact low-order cut satisfied or a universal inequality forcing a violated cut.

## Replay / scope

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
bash .scratch/memcap.sh 290 10 uv run --no-project --with numpy python -O Borsuk/agents/n7cap/face_cuts.py
bash .scratch/memcap.sh 290 10 uv run --no-project --with numpy --with python-sat python -O Borsuk/agents/n7cap/face_sat.py --check
```

No change to the reviewed compact-to-finite bridge. The obstruction here constrains mandatory witnesses under an extra template assumption, not unrestricted compact or finite star colourings. The fractional-to-integral step is not started: full (M) feasibility was not established.
