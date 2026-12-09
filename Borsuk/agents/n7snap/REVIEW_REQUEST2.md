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

Suppose the base label of a point depends only on its orthogonal projection to a chosen subspace `U`, with `m=rank(proj_U|_{p₀⊥})`. Permit arbitrary changes to `k` shared repair labels. The kernel sphere in `Σ` has dimension `5−m`, projects to a single point, and so uses at most `1+k` labels. A colour with diameter `<1` on this radius-1/2 sphere forbids antipodes, even after closing its class. By Lusternik–Schnirelmann/Borsuk–Ulam the sphere needs ≥`7−m` labels. Directly: for a closed antipode-free cover of `S^d` by `≤d+1` classes, apply Borsuk–Ulam to the distances to all but the last class (add zero coordinates to get `ℝ^d`). At the resulting antipodes with equal distances, no class except the last can contain either point, a contradiction. Thus `k≥6−m`. For any two-plane this is ≥4; for the contact plane `m=1` it is ≥5. This defeats a base of six sectors with two shared repair labels regardless of how the plane or patches are chosen. It does not defeat nonlinear reassignment of the base labels.

Even if each angular sector is given an arbitrary **disjoint** palette, the rule fails: add the planar circle `|w|=1/10` in `W` to the star. These points satisfy norm and diameter bounds by `1/10+1/√3<1`. Every one of six equal-angle sectors must receive a colour, but the planar projection of the star lies in an arc of directions of length `2π/3` (a chord from `p₁` to `p₂`), so even counting both endpoint ties it meets at most four of the closed sectors. At least two colours go outside the star; it needs at least seven by the same antipodal argument. The compact witness gives the barrier directly, not a limit of sampled cuts.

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

**Compact bridge.** §§1–2 and 4 work for compact sets directly; §3 is an exact restricted finite obstruction that also sits in the compact star. For a future finite uniform strict `T`, compactness of the colouring space followed by closure gives compact cap `≤T`. No Lean claim.
