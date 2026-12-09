# Row 3 at 23/25 — wave 2 review

**Scope.** Partial certificates and exact rule barriers; unrestricted (B) stays open. Required band: `[317/1125,1/3]`. Let `K` have diameter 1, minimum ball `B(0,√r)` supported by three contacts spanning `W`, and `Π=W⊥`. No equilateral assumption in §1.

## 1. Set-dependent 8-colouring for two thick transverse regimes

Take `T₀=919/1000`. The rule tests for either certificate below, then uses its indicated partition. Subsets can use their closures before resolving ties; diameter upper bounds apply unchanged to compact or finite input.

**C (two caps and a thin slab).** Choose `e∈Π`, `|e|=1`, set `h=√(r−T₀²/4)>0`. Give one colour each to `x·e≥h` and `x·e≤−h`. If `x,y` share such a cap, their midpoint has norm ≥`h`, so the midpoint identity gives `|x−y|²≤4(r−h²)=T₀²`. Partition `|x·e|≤h` into the six `π/3` sectors of `W` by projection, provided the transverse diameter of this slab subset is `≤5/7` (it suffices to check that bound in each sector separately). Within a sector `|w−w'|²≤max(|w|²,|w'|²)≤r`, so `|x−y|²≤r+25/49<T₀²`. This allows *global* transverse diameter `>5/7`. Explicit endpoint example: add the transverse points `(9/25,±39/100)`, `(−1/2,0)` to the equilateral contacts. Their norms squared are `≤1/3`; their pairwise squared distances are `1521/2500` and `8917/10000`; distances squared to a contact are `≤2/3`. The first two points are in the positive cap and the third in the negative cap for the first transverse axis (`h<9/25`). The middle has only the contacts.

**O (thick axis, thin orthogonal residual).** Choose `e∈Π`, `|e|=1`. Put `U=W⊕ℝe`, `D'=diam(proj_{U⊥}K)`. Use the eight octants of `U` in an orthonormal basis. Two points in one octant have nonnegative inner product of their `U`-projections. With residuals `b,b'`,

`|x−y|²≤2r−2b·b'≤2r+|b−b'|²/2≤2r+(D')²/2`.

The middle step is `|b+b'|²≥0`. Thus `(D')²≤2(T₀²−2r)` certifies the cap `T₀`. This includes arbitrary long transverse line segments (subject to unit diameter), not just small transverse diameter. Neither C nor O handles the full contact star.

## 2. Exact barrier to a projection-only base with two shared repairs

Use the endpoint contact star `K={p₀}∪Σ` from `ROW3.md`: `Σ=−p₀/2+(1/2)S(p₀⊥)`, `|p₀|²=1/3`. Exact contacts `p₁,p₂` are diametrically opposite on `Σ`, with `p₀+p₁+p₂=0`. All distances from `p₀` to `Σ` equal 1, all other distances ≤1, and the three contacts force the minimum radius. In particular `D_Π=1`.

Suppose the base label of a point depends only on its orthogonal projection to a chosen subspace `U`, with `m=rank(proj_U|_{p₀⊥})≤5`. Permit arbitrary changes to `k` shared repair labels. The kernel sphere in `Σ` has dimension `5−m`, projects to a single point, and so uses at most `1+k` labels. A colour with diameter `<1` on this radius-1/2 sphere forbids antipodes, even after closing its class. By Lusternik–Schnirelmann/Borsuk–Ulam the sphere needs ≥`7−m` labels. Directly: for a closed antipode-free cover of `S^d` by `≤d+1` classes, apply Borsuk–Ulam to the distances to all but the last class (add zero coordinates to get `ℝ^d`). At the resulting antipodes with equal distances, no class except the last can contain either point, a contradiction. Thus `k≥6−m`. For any two-plane this is ≥4; for the contact plane `m=1` it is ≥5. This defeats a base of six sectors with two shared repair labels regardless of how the plane or patches are chosen. It does not defeat nonlinear reassignment of the base labels.

**Disjoint palettes fail on every two-plane `U` at `23/25`.** Use the same star without adding points. Write `c=proj_U(−p₀/2)` and choose a unit `v∈U∩p₀⊥`. For `|s|<9/50`, the fibre above `c+sv` is

`−p₀/2+sv+{z∈ker(proj_U|_{p₀⊥}): |z|²=1/4−s²}`,

since `sv` projects to itself and is orthogonal to the kernel. This sphere has dimension `5−m≥3` and diameter `√(1−4s²)>23/25`; the antipodal argument requires at least five labels on each such fibre. If `c≠0`, then `v⊥c` and `|c|tan(π/6)≤1/6<9/50`. Choose `s₀` between `1/6` and `9/50` avoiding sector boundaries at `c±s₀v`; the directions of these two points differ by `2 arctan(s₀/|c|)>π/3`. If `c=0`, choose `v` off the boundaries (all of `U` is perpendicular to `p₀`) and take opposite nonzero `s`. Thus two distinct sector interiors each need at least five labels. Disjoint sector palettes require at least ten labels, regardless of tie rules. This compact witness needs no sampling.

## 3. A finite symmetry obstruction beyond linear fans

Identify `p₀⊥` with `H={z∈ℝ⁷:Σ zᵢ=0}`. For each `A⊂[7]` of size 3 or 4 take `u_A=(1_A−|A|1/7)/|1_A−|A|1/7|`. Use the 70 points `−p₀/2+u_A/2` plus `p₀`, choosing any complementary pair as contacts `p₁,p₂` (admissibility as in §2). The star colours are `[7]` since the apex has its own. Suppose their cover of the 70 points is `S₇`-equivariant under simultaneous permutation of coordinates and labels; overlapping classes allowed. The list at `u_A` is a nonempty union of the two stabilizer orbits `A,Aᶜ`. At `u_{Aᶜ}=−u_A` lists must be disjoint for any cap `<1`, so both lists are single orbits. Equivariance forces all triples to use their own sets or all triples to use their complements.

- Own sets: all 4-sets also use their own sets. Choose two 4-sets meeting in one index. Their dot is `(1−16/7)/(12/7)=−3/4` and they share that label.
- Complements: choose two disjoint triples. Their dot is `(0−9/7)/(12/7)=−3/4` and their complementary lists share one label.

Either same-colour distance is `√(7/8)>23/25`. This rules out even nonlinear equivariant covers, not arbitrary 8-colouring. In fact, give triples three Kneser colours (contains 1, else contains 2, else neither); only disjoint triples are far at 23/25. Use three different colours on the complements and one on the apex. Hence this finite witness is 7-colourable without equivariance. The same lower bound applies to every equivariant cover of the continuum by restriction.

## 4. Conditional quantitative transfer just below the endpoint

Suppose an endpoint rule with uniform `T<23/25` is obtained. Write `r=1/3−ε` with `0≤ε≤1/200`; this proof does not assume an equilateral contact triangle. Let positive weights `mᵢ` support 0. For each `j`, `2r=Σᵢ mᵢ|pᵢ−pⱼ|²≤1−mⱼ`, so `mᵢ≥a=1/3−4ε≥47/150`. Also

`Σᵢ≠ⱼ mᵢmⱼ(1−|pᵢ−pⱼ|²)=1−Σ mᵢ²−2r≤2ε`,

hence `1−|pᵢ−pⱼ|²≤ε/a²` for every side. The successive polar angles `θᵢ` on the contact circle lie in `(0,π)` because the triangle contains 0 strictly. They obey `|cos θᵢ+1/2|≤ ε/(2ra²)`, using `3≤1/a²`. For `ε≤1/200` this is `<1/10` (`r≥197/600`), so the inverse cosine derivative is `≤5/4` between `cos θᵢ` and `−1/2`. Thus each angle differs from `2π/3` by at most `20ε` (`(5/4)/(2(197/600)(47/150)²)<20`). Put an equilateral unit triangle `pᵢ'` centered at 0 in the same plane, with its first ray equal to the ray of `p₁` and the same circular order. The second and third ray errors use their adjacent arcs to `p₁`. Since `√(1/3)<3/5` and `√r+√(1/3)>1`, `|pᵢ'−pᵢ|≤13ε`.

Choose `μ=1/(1+(65/2)ε)`. For all `x∈K`,

`|μx−pᵢ'| ≤ μ|x−pᵢ|+μ|pᵢ−pᵢ'|+(1−μ)|pᵢ'| ≤ μ+13με+(1−μ)√(1/3) ≤1`,

as `1−√(1/3)>2/5`. Thus `μK∪{p₁',p₂',p₃'}` is admissible at `1/3`. Pull back the endpoint cover to get diameter cap `T(1+(65/2)ε)`. This closes a strictly positive one-sided window *if* the endpoint cap is proved; e.g. any fixed `ε₀≤1/200` with `T(1+(65/2)ε₀)<23/25` works uniformly. It does not infer the whole band by continuity.

## 5. Exact projector pilot, not a lower bound on (B)

`projector.py`: let `u∈S³`, `P(u)=(uuᵀ−I/4)/√2` in the 9-dimensional real symmetric traceless space. Drop the two orthonormal axes `diag(1,1,1,−3)/√12` and `(E₃₄+E₄₃)/√2`. Write `t=u₄²`. Projected `P(e₁),P(e₂),P(e₃)` are unit equilateral centered at 0. A projected point lies in `B(0,√(1/3))` iff `t=0` or `3u₃²+2t≥1`: its squared norm is `3/8−(1−4t)²/24−tu₃²`. All pairwise distances remain ≤1 by orthogonal projection. For `u,v` the exact squared distance is

`1−(u·v)²−(2/3)(u₄²−v₄²)²−(u₃u₄−v₃v₄)²`.

Primitive integer rays normalized to the sphere give rational expressions. The script deduplicates by a seven-coordinate injective projection key, checks all distances, builds the inclusive `d²≥529/625` graph, and checks the SAT model. Boxes `[-2,2]⁴` and `[-3,3]⁴`: 201/789 distinct points and 2,506/37,194 edges (952/13,316 cross-lobe), both 8-SAT. This does not rule out other samples or larger inputs.

## 6. Unrestricted star lower bound: exclusive caps

Scale the radius-1/2 star sphere to `S⁵`. Suppose the star has a seven-colour cover of maximum star diameter `D<1`, hence angular class diameter `θ=2arcsin D`. Close the classes, then take open `η`-neighbourhoods `Uᵢ` with diameters `≤θ+2η<π`. Choose a subordinate continuous partition of unity `f` (e.g. normalized positive parts of `η−dist(x,Aᵢ)` for the closed classes). Then `g(x)=(f(x)−f(−x))/|f(x)−f(−x)|` is a well-defined odd map to the unit sphere of the sum-zero subspace of `ℝ⁷`, since the antipodal supports are disjoint. It is onto: missing a point and its antipode would permit odd normalized projection to a 4-sphere, violating Borsuk–Ulam.

Let `ε=π−θ−2η`. For each nontrivial subset `A⊂[7]`, choose a target with signs positive exactly on `A`, negative on `Aᶜ`. Take a preimage `z_A` and choose `z_{Aᶜ}=−z_A`. Then `z_A` belongs to all `Uᵢ` for `i∈A`, and its open angular `ε`-cap is covered only by labels in `A`: any point there is at angular distance `>θ+2η` from `−z_A`, which belongs to every complementary class. In particular the seven singleton `ε`-caps are pairwise disjoint. Some two of their centres have inner product ≥`−1/6` by expanding the squared norm of their sum. Thus `2ε≤arccos(−1/6)`. Letting `η→0` gives the unrestricted diameter floor

`D ≥ cos(arccos(−1/6)/4) ≈ 0.9071`.

This is below `23/25`; it is not a (B)-failure. On the contact-star witness the apex consumes the eighth label. For any threshold strictly smaller than the floor, compactness of `{1,…,8}^K` (closed finite edge constraints) also gives a finite obstruction at that smaller threshold, with the three contacts adjoined.

**Skew stars.** The same spherical problem persists below `1/3`: for `r∈(1/4,1/3]` use apex `√r e` and star `−√(r−1/4)e+(1/2)S(e⊥)`. Every point has norm squared `r`. The apex and any antipodal sphere pair positively span 0 in their triangle. The apex-to-star squared distance is `2r+2√(r(r−1/4))≤1`; the star has diameter 1. Its apex consumes a colour at `23/25` whenever `r≥(23/25)⁴/(4(23/25)²−1)=279841/931875` (square `√(r(r−1/4))≥529/1250−r`, whose right side is positive). This entire subband, including non-equilateral contact triangles, requires a seven-colour cap `<23/25` on the same sphere.

**Pairwise Boolean cap relaxation insufficient.** In a common convergent subsequence as `η→0`, the centres obey `z_{Aᶜ}=−z_A`, `z_A·z_B≥−c` when `A∩B≠∅`, and `z_A·z_B≤−γ` when `A∩B=∅`, with `c=2D²−1`, `γ=1−2c²` at the target. The first inequality uses the shared label; the second uses disjoint `ε`-caps. At `D=23/25` the entire 126-centre pairwise system is feasible **in rank six**: `boolean063.json` supplies 63 integer rays of coordinate sum zero (and antipodes for complements). `boolean_caps.py --check` uses signs and squared integer comparisons for all pairs. This is not a cover: in particular a common intersection of several forced caps must allow an intersection of their palettes, which the pairwise constraints do not impose.

## 7. Mixed-latitude exact pilot

`latitudes.py`: in `ℝ⊕p₀⊥` take points `x_{a,s,u}=−p₀/2+a e+s u`, `e=p₀/|p₀|`, with the eight rational `(a,s)` layers in the script and 168 normalized integer rays in the 6D sum-zero space. Test layer radial bounds exactly: `|x|²−1/3=a²+s²−1/4−a/√3≤0` and `|x−p₀|²−1=a²+s²−1/4−a√3≤0`. For any layer pair `(a,s),(b,t)`, its full maximum squared chord is `(a−b)²+(s+t)²≤1`, checked before the graph. Layer `(0,1/2)` plus apex contains the exact equilateral contacts. Pair threshold uses the exact sign of `(a−b)²+s²+t²−529/625−2st u·v` by integer radical comparison. The 1,345-point graph (54,180 edges, 52,248 mixed-layer) is 8-SAT with checked model: no witness in this single profile.

**Compact bridge.** §§1–2, 4 and 6 apply directly to compact sets; §3 is an exact restricted finite obstruction also valid on the compact star. For a future finite uniform strict `T`, compactness of the colouring space followed by closure gives compact cap `≤T`. No Lean claim.
