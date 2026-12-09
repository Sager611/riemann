# Nearest-facet SNAP⁺ at 23/25 — review request

**Statement (certified; independent rational replay; review pending).** Let `K ⊂ ℝ⁷` be compact, diameter 1, with smallest ball `B(0,R)` and supporting four-contact simplex `Δ=conv(p₁,p₂,p₃,p₄)`, `0∈relint Δ`, `|pᵢ|=R`. Suppose `r=R²∈[317/1000,3/8]`. For **each** nearest facet `F` (distance from 0 to the facet plane), write `o_F` for the projection of 0 onto `aff F`, `R_F²=r−|o_F|²`. There exists `σ(x)=c+(23/25)x` with

- `σ(Ω)⊂B(o_F,R_F)`, where `Ω=B(0,R)∩⋂ᵢ B(pᵢ,1)` (closed balls);
- `|σ(x)−p|≤1` for all `x∈Ω`, `p∈F`.

The proof uses only three scalars and three ball inequalities in each mixed-distance test. Dimension is irrelevant once `Δ` exists.

## Geometry of the outer domain

Relabel so `p₄` is opposite `F`. The ball of radius `d=minᵢ dist(0,aff Fᵢ)` *in* `aff Δ` is contained in `Δ` by its facet halfspaces. Its tangency point `o_F` on the chosen plane lies in `relint F`: any other plane through the same boundary point at distance ≥`d` would have the same tangent plane and hence equal it. Write `o_F=−d e` with inward unit normal `e`; normalize coordinates by `R`:

```
α=d/R,   f=√(1−α²),   pᵢ/R=qᵢ−αe (i≤3), |qᵢ|=f,
p₄/R=v+βe,  β∈(0,1],  V=|v|²=1−β²,  v,qᵢ⊥e.
```

Here `β>0` follows from the positive barycentric weight of `p₄`. The simplex weights `mᵢ` satisfy `mᵢ=dᵢ/heightᵢ≥dᵢ/(R+dᵢ)≥α/(1+α)` (the height along the inward unit normal is at most `R+dᵢ`). Hence `α≤1/3` and `1−m₄≥3α/(1+α)`. Also `m₄=α/(α+β)` and `2r=∑ᵢ mᵢ|pᵢ−p₄|²≤1−m₄`. These give

`β(1−2r)≥2rα`, `β(1−2α)≥3α²` (X2). In particular `β>α>0`. The three `qᵢ` enclose 0 strictly; if `μᵢ` are its barycentric weights then `2rf²=∑ᵢⱼ μᵢμⱼ|pᵢ−pⱼ|²≤1−∑μᵢ²≤2/3` (X1).

For each side of `conv(qᵢ)`, let `h>0` be its distance to 0, `n` its outward unit normal, `ℓ` its length, and `2A` the central angle of the side. The three `Aᵢ` lie in `(0,π/2)`, sum to `π`, and `hᵢ=f cos Aᵢ`, `ℓᵢ=2f sin Aᵢ`. We have `Aᵢ≤g=arcsin(1/(2√r f))` by the edge lengths (`rf²≥8r/9>1/4`), so `Aᵢ≥π−2g` and

`√(f²−1/(4r))≤hᵢ≤H₁=1/(2rf)−f`.

The apex edge bounds give `qᵢ·v≥−L` with `L=1/(2r)−1−αβ`. By convexity of the triangle and its disk of radius `min hᵢ`, `L≥0` and `L²≥V(f²−1/(4r))` (X3).

For a side `(h,n)`, the corresponding tetrahedron side plane has equation `n·y+k(z+α)=h`, with `k=(h−n·v)/(β+α)` and inward halfspace `≤h`. Its distance from 0 is at least `α`, so `h−kα≥α√(1+k²)`, i.e. `k≤(h²−α²)/(2αh)`. Put `P=β−α`, `Q=(β+α)α²`. Substitution gives

`−n·v≤(P h²−Q)/(2αh)`.

Since `∑ℓᵢ nᵢ=0`, summing yields `Q≤P(∑ℓᵢhᵢ)/(∑ℓᵢ/hᵢ)=2P f²∏cos Aᵢ`. The identity uses `∑ sin(2Aᵢ)=4∏sin Aᵢ` and `∑tan Aᵢ=∏tan Aᵢ` (sum `Aᵢ=π`). For any `i`, `cos Aⱼ cos Aₖ≤(1−cos Aᵢ)/2` by product-to-sum. Thus `Q≤P hᵢ(f−hᵢ)≤P f²/4` (X4), and every `hᵢ≤H₂=f/2+√(f²/4−Q/P)`.

If `V>0`, take the first side hit by the ray `−v/√V` at radius `ρ`. Either side works at a vertex. The support bound gives `L≥ρ√V>0`, and `h≤ρ`, `−n·v=h√V/ρ≥hV/L`. Thus `K h²≥QL` for `K=P L−2αV`, so `K≥0` and `K L≥Q V` because `h≤L/√V` (X5). Also `K min(H₁,H₂)²≥QL` (X6). When `V=0`, `K=P L≥0`, `K L≥0`, and X6 follows from `P h²≥Q` on each side, including `L=0`.

## Sufficient homotheties

Put `λ=23/25`, `δ=f−λ>0` (since `α≤1/3`). Two possible leaves:

**F (fixed pivot).** If `λ(1+α)≤f+(1−λ)√(1/r−f²)`, use `σ(x)=λx−R u e`, `u=max(0,α−δ)`. Its normalized centre is at distance ≤`δ` from `o_F/R`, so (i). Its fixed point is `−Ru e/(1−λ)`; the inequality implies `u≤(1−λ)(α+√(1/r−f²))`. Since `α≤√(1/r−f²)`, the fixed point is within 1 of every facet vertex. Then (ii) follows by convexity of each `B(pᵢ,1)`.

**D (dual).** Let `a,b,k≥0`, `M=a+b+k`, `N=M−λ²>0`, and `κ=(a−λ)b/(M−λa)`. Choose normalized centre `C=(-α+z)e+κv` and `σ(x)=λx+RC`. For (i) require `J=δ²−κ²V≥0`; choose `z` nearest to `λw/M` in `[-√J,√J]`, where `w=aα−bβ`.

Write `X=x/R`, `Y=pᵢ/R−C`. The weighted ball inequalities for `pᵢ/R`, `p₄/R`, 0, with weights `a,b,k`, give

`|λX−Y|² ≤ |Y|²+(a+b)(1/r−1)+k + |(a−λ)pᵢ/R+b p₄/R+λ C|²/N`

by completing the square in `X` (discard `−N|X−W/N|²`). The cross term in `qᵢ·v` vanishes: `Nκ=(a−λ)(b+λκ)`. The normal term is `z²+(λz−w)²/N=w²/M+(M/N)(z−λw/M)²`. Therefore every squared mixed distance is at most

```
a+b + r [ k−a−b +(1+(a−λ)²/N)f²
            +(κ²+(b+λκ)²/N)V + w²/M
            +(M/N) max(0, |λw/M|−√J)² ].
```

A bound ≤1 proves (ii) simultaneously for the three vertices. It then holds for the entire facet by convexity.

## Exact cover and trust

`A_tree.txt` is a preorder binary cover. Initial box `r∈[floor(317·2³⁰/1000)/2³⁰,3/8]`, `α∈[0,ceil(2³⁰/3)/2³⁰]`, `β∈[0,1]` contains all parameters. `S j` splits coordinate `j=0,1,2` at its dyadic midpoint rounded down to the `2⁻³⁰` grid, including the midpoint in both children. `X j` rigorously contradicts necessity Xj above (strict inequality); `F` proves the pivot condition; `D a b k` selects the dual coefficients divided by 100. On a box the checker may clamp `L`, `K`, or `f²/4−Q/P` below at zero **only** in expressions using their necessary nonnegativity. X6 uses `H₁` alone if `P` cannot be divided by safely. There is no monotonic extrapolation from point samples. The interval cover includes the top and arbitrarily small positive weights via `α→0`.

`A_check.c` constructs and checks the cover using signed integer interval operations on a `2⁻³⁰` grid (the floating square-root *guess* is repaired and checked by exact integer inequalities). `A_replay.py` replays it independently with exact `Fraction` arithmetic and outward integer square roots using `isqrt`. Parser checks both subtrees and exhaustion, and rejects invalid leaves. 625 splits; leaves: 2 F, 322 X, 302 D. Negative dual and truncated tree mutations rejected under `python -O`. No Lean or native certificate claim.

Replay from root:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
bash .scratch/memcap.sh 290 120 uv run --no-project --with numpy python -O Borsuk/agents/n7snap/A_replay.py
```

## Scope and compact bridge

`J₀=σ(K)∪{p₁,p₂,p₃}` is compact, has diameter in `[λ,1]` and minimum ball `B(o_F,R_F)`: the positive convex weights of the three vertices give centroid `o_F`, so for any centre `c'` their weighted squared distances are `R_F²+|c'−o_F|²`. Rescale `J₀` to diameter 1. Its squared radius is at least `rf²≥317/1125>r₀(7)` and at most `1/3` by the three-contact bound; it has exactly three contacts *in a minimal support* since the radius exceeds `1/2` and the three displayed vertices support it. A uniform row-3 bound `T<23/25` on `[317/1125,1/3]` pulls back to a compact row-4 bound `T/λ<1`. No finite-to-compact limit is needed for (A); for a finite-only proof of (B) at a uniform strict `T`, use compactness of `{1,…,8}^J` then close each class to get diameters `≤T`. (B) remains open. This is neither a row-4 nor a Borsuk settlement.
