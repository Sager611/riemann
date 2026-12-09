# The row-3 contact star: exact triple conflict and a stronger necessary system

**Scope.** Certified conflict for the inherited pairwise centre assignment; geometric reductions below await review. Neither refutes nor proves the unrestricted cap.

## 1. Exact failure of pairwise sufficiency

Set `D=23/25`, `c=2D²−1=433/625`, `ε=arccos c`, `γ=1−2c²=15647/390625`. Use the unit sphere in `H={x∈ℝ⁷:∑xᵢ=0}`. In the Boolean relaxation a centre `z_A` has open cap `U(z_A)={x:x·z_A>c}` allowing only labels in `A⊂[7]`. The inherited `../n7snap/boolean063.json` gives 63 integer rays (normalize; negate for complementary masks). All 7,875 pairs pass `z_A·z_B≥−c` when `A∩B≠∅` and `z_A·z_B≤−γ` otherwise. The latter keeps the open caps disjoint on disjoint palettes because `cos(2ε)=−γ`.

Masks `3,17,18` denote `{1,2},{1,5},{2,5}`. They have no common label but all three caps contain `q/‖q‖` for `q=(1,1,−1,−1,1,−1,0)`. For their rays `r_A`, `q·r_A` is respectively `2017035,1851048,1788855`; the integers `625²(q·r_A)²−433²‖q‖²‖r_A‖²` are `464296098794603445,213494585260086252,124726790281955124`. All signs are positive. Three is minimal since a single palette is nonempty and incompatible pairs do not meet. This excludes these centres and, by strict overlap, a neighbourhood, not all admissible centre choices. On the star the three antipodal pairs, probe and apex give just eight points, trivially 8-colourable without the prescribed memberships.

`check_triple.py` independently replays normalizations by signed integer comparison; no floats. From repo root:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
bash .scratch/memcap.sh 290 10 uv run --no-project --with numpy python -O Borsuk/agents/n7cap/check_triple.py
```

Appending `-1 -1 1 1 -1 1 0` must reject the opposite probe.

## 2. Necessary face and convex-hull cuts for every star cover

**Star.** In `ℝ⊕H`, take `p=(1/√3,0)`, `x(u)=−p/2+(0,u/2)` for unit `u∈H`. All norms squared are `1/3`; distances from `p` to `x(u)` are 1, all others ≤1, and `p+x(u)+x(−u)=0`. This triple forces the minimum ball (average squared distance to any centre `a` is `1/3+‖a‖²`). Two contacts cannot support that radius at unit diameter. An 8-cover at diameter `D` leaves seven labels for the sphere. Close its classes `C_i`, where `C_i` are pulled back by `x`. On the unit sphere their angular diameters are at most `π−ε`, since `|x(u)−x(v)|²=(1−u·v)/2`.

**Antipodal witnesses.** For each proper nonempty `A⊂[7]` there are antipodal `z_{Aᶜ}=−z_A` with `z_A∈C_i` for all `i∈A`. Indeed thicken the closed classes by `η` with `2η<ε`, and use the continuous partition of unity `f_i` given by normalized positive parts of `η−dist(·,C_i)` (zero if empty). Antipodal supports are disjoint. Normalize `f(x)−f(−x)` to obtain an odd map to the unit sphere of `H`. It is onto: missing a point and its antipode gives an odd map to `S⁴` by normalized orthogonal projection, violating Borsuk–Ulam. Choose a preimage of a vector with positive set exactly `A` and negative set `Aᶜ`, and its antipode for `Aᶜ`. A common convergent subsequence as `η↓0` for the finitely many witnesses gives the claim. Thus `U(z_A)` admits only `A`: its points have angular distance `>π−ε` from `−z_A`.

**Face witnesses.** Write `v_i=z_{\{i\}}`. Their open `ε`-caps are mutually disjoint, so `v_i·v_j≤−γ<0` for `i≠j`. The closed `ε`-cap about `v_i` belongs to `C_i`; any `y∈C_i` has angular distance from `v_i` at most `π−2ε` (the farthest distance from `y` to that cap is `min(π, angle(v_i,y)+ε)`). Hence `v_i·y≥γ>0`.

The `v_i` span a simplex around 0: a dependence with coefficients of mixed signs puts the same vector on both sides with negative cross inner product, impossible; a nonnegative dependence omitting `v_j` contradicts taking its dot with `v_j`. A dependence exists by dimension, and two independent ones would allow a nonzero dependence with a zero coefficient. For each proper face `F_A={y/‖y‖:y∈conv{v_i:i∈A}}`, no point can use a label `j∉A` because its dot with `v_j` is negative. Hence there exists `w_A∈F_A∩⋂_{i∈A}C_i`. Apply the simplex covering lemma on `F_A` via radial projection: if the total intersection were empty, normalized distances to each class pulled back to the coefficient simplex would define a continuous self-map. A Brouwer fixed point would be outside every class in its own face, contradicting face coverage. In particular, `w_{\{i,j\}}` is on the short arc from `v_i` to `v_j`, at least `ε` from both ends (otherwise only the nearer singleton colour is permitted by its open cap).

**Convex test.** Put `(z_A,A)` and `(-w_A,Aᶜ)` in one family `P` of centre/palette pairs: the second cap forbids every `i∈A` because `w_A∈C_i`. For any subfamily `S` whose palettes have empty intersection, require

`min {‖∑_{j∈S} λ_j u_j‖² : λ_j≥0, ∑ λ_j=1} ≤ c²`.   **(M)**

Here `u_j` are the unit centres of `S`. This is exactly absence of a common point of their open caps: if such a point exists, taking its dot with every convex combination gives norm `>c`; conversely if the nearest point `b` in the convex hull has `‖b‖>c`, the projection inequality `u_j·b≥‖b‖²` puts `b/‖b‖` in every cap. Keep only inclusion-minimal `S`: each member must uniquely exclude some label, hence `|S|≤7`. At size 7, each must omit only its own distinct label, so the centres are the `−v_i`. Their hull contains 0, making that cut automatic. Thus only sizes 2–6 need testing. Pairwise shared-colour diameter constraints (`u·v≥−c` for any mandatory `z_A` or `w_A` with a shared label) also remain necessary.

**Missing lemma (obstruction route).** At the above `c`, exclude all unit antipodal centre assignments and radial face witnesses satisfying the stated pairwise and (M) constraints. Infeasibility would rule out every seven-colour star cover at `D`, hence refute the requested row cap. Feasibility would only clear pointwise availability against those mandatory witnesses, not ensure two newly labelled points can share a colour. No verdict on this joint system. No search expansion.

## 3. Fractional relaxation cannot refute the star

At strict threshold `919/1000`, every finite subset of the star has fractional chromatic number `<7`, counting the apex. For unit `e∈H`, the sphere points with `u·e≥2/5` have diameter `≤√21/5<919/1000` after applying `x`: their unit-sphere midpoints have norm `≥2/5`. For a uniform axis `e`, each unit `u` lies in the cap with probability

`p = 1/2 − (8/(3π))∫₀^(2/5) (1−t²)^(3/2) dt ≥ 1/2 − (8/(3π))(142/375) > 1/6`.

The coordinate density is proportional to `(1−t²)^(3/2)` by spherical slices, with integral `3π/8` on `[−1,1]`; the bound uses `(1−t²)^(3/2)≤1−t²` and `π>4√(2−√2)>1136/375` from the inscribed octagon. For a finite sample, weight each distinct cap trace by its probability divided by `p`. Each sphere point gets weight 1 and total weight is `1/p<6`; add the apex singleton with weight 1. An LP lower bound at `23/25` cannot certify failure, since all these classes also meet that threshold. Integral rounding, not fractional feasibility, is the issue.

**Compact bridge.** For any fixed uniform strict finite `T<D`, adjoin the supporting triple and a diametral pair to every finite sample of an admissible compact input. The finite intersection property in the product of colour labels extends the constraints forbidding equal labels at distances `≥T` to a colouring of the compact input. Taking closures gives class diameters `≤T<D`. Conversely if the compact star has no 8-cover with diameters `≤D`, product compactness on constraints at distances `>D` gives a finite obstruction, with the same triple adjoined. Here only a specific mandatory label assignment is excluded; this bridge yields no unlabelled finite counterexample from §1. No Lean claim.
