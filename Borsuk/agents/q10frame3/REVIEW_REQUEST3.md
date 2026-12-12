# Q10: two exterior edges, only one small-W edge

**Theorem for review.** Keep radius 1, diameter √3, the equilateral unit contacts, `ε=1/65536`, `D²=3−ε`, and the [reviewed RR2 setup](REVIEW_REQUEST2.md). The pre-freeze low component C contains an edge and has graph diameter ≤7; P consists of its noncontact high neighbours, and the induced exterior on the other noncontacts is two disjoint far edges and arbitrary isolates. Only **one** edge needs an endpoint with `|w|≤.17`. For every such finite input there is one generic chamber in which **every** permitted tie assignment has a joint full-list completion. No signed pressure or isolate-shore condition.

Use `x=w+b∈W⊕Π`, `L=max_i a_i·w`, transverse axis c, `z=c·b`, and `p=b−zc`. The lateral unit rays `f_j` are equilateral. Keep all prescribed colours: W owners for top/strip `S=L+z−max_j f_j·p≥H′=.4−1/20480` and the high band `z≥.7`; A₀ on remaining radius-.03 polar patches and the central ball `|x|≤.73`. A far pair has squared distance ≥D².

## 1. The old common .6 cap fails on an admissible nine-site input

In Π take orthonormal e,d,g. Along with the three contacts add lows `l±=±(√3/2)g`, the first exterior edge `u±=−e/2±(√3/2)d`, and the second `v_i=(1−s)a_i+h e` for i=1,2, with `h=2⁻¹⁰`, `s=h²`. The v norms squared are `1−s+s²`, the v edge has squared distance `3(1−s)²∈[D²,3]`, and the l and u edges are exact. Each v to a different contact has squared distance `3−2s+s²`; its own contact gives `s+s²`. The remaining cross pairs are short (u to v has square `2−s+s²+h`; all others are ≤2). Thus C is just the low pair, P empty, and both v have `|w|>.17`. Nine sites is the minimum for the contacts, a low edge and two exterior edges.

Every cross pair u,v has transverse unit dot −1/2; for any axis the smaller of its two unit heights is at most half the norm of the summed directions, namely .5. So no pair selection gives RR2's simultaneous `.6` heights. This bars that cap rule, not extension: `S(v_i)≥1−s−2h>.4` in every frame; v retain their proper forced colours, leaving only the u edge and the low edge on the reserves. All ties work. Reversing both v heights preserves the far graph and restores the old cap (cross dot +1/2). The 17-/28-site controls still concern reserve-only failures, not universal full-list failure.

## 2. Weaker common axis, asymmetric roll

For the first edge let d₁,d₂ be its transverse unit directions; the [RR2 projection bound](REVIEW_REQUEST2.md#1-one-transverse-bisector-for-both-edges) uses only its small endpoint and gives `|d₁+d₂|²<1.06`. Pick **either** endpoint v of the second edge, now with `|w_v|>.17` (otherwise RR2 applies). If `b_v≠0`, some first-edge endpoint u has `d_u·d_v≥(d₁+d₂)·d_v/2>−√1.06/2>−.515`. The bisector of these two unit directions gives both `α=z/|b|>.49`. This uses no transverse separation of the second edge. If `b_v=0`, point c along either first-edge endpoint's transverse direction, and set `α=1` by convention at v.

With nonzero lateral projections on the bisector their bearings are opposite. Measure bearings from `−p_u` and place rays at `θ, θ+120°, θ+240°`, where `cos θ=29/32=K` and `0<θ<30°`. Their closest angles to `−p_u` and `−p_v` are θ and `60°−θ`. Then for some j at each point, `−f_j·p≥κ|p|`, with κ=K at u and κ=.819 at v, since `cos(60°−θ)=(29+√549)/64>.819`. Also **every** ray satisfies `f_i·p≤K|p|` at both points: the closest ray to p is at least θ away. If both lateral projections vanish the inequalities hold for any roll.

## 3. Actual owners at the weaker heights

For either selected x, put `λ=|x|`, `a=|w|/λ`, `t=√(1−a²)`, `ℓ=L/λ`, and `k=(2−ε−λ²)/(2λ)`. A far mate gives `.732<λ≤1` and `0<k≤1`; every far y has `x̂·y≤−k`, and `k` decreases in λ. In the roll above, `|p|≤.872|b|` and `α−√(1−α²)>−.382`.

**Contact cone.** From the contact distances, `w∈(2−λ²)conv{a_i}`. Hence `ℓ≥E_d(a)` for any `d≥(2−λ²)/(2λ)`, where `E_d(a)=a/2` for `a≤d` and `E_d(a)=d/2+(√3/2)√(a²−d²)` for `a>d`. Indeed a bearing at angle β≤60° to an owner has adjacent outward normal at angle `60°−β` to the bearing. Its projection bound is `a cos(60°−β)≤d`, giving the formula when `a>d`. The floor E is increasing and concave **on each piece** (not across the join).

**Top or top-safe.** For any owner i use `n=(a_i,c−f_j)` with the chosen ray, `|n|²=3`, and `q=n·x̂≥ℓ+t(α+κ√(1−α²))`. If a far y were in top/strip of owner i, then `H′≤S(y)≤n·y≤−kq+√((1−k²)(3−q²))` by orthogonal decomposition. The upper bound decreases in nonnegative k,q. The table provides lower bounds ensuring `(H′+k₀q₀)²>(1−k₀²)(3−q₀²)`.

| λ (right closed) | d upper | a range to test | t coefficient F | k₀ | q₀ |
|---|---:|---:|---:|---:|---:|
| `.732–.78` | — | `[0,1]` | 1 | .892 | .5 |
| `.78–.85` | .893 | `[0,1]` | 1 | .751 | .835 |
| `.85–.89` | .752 | `[0,.90]` | 1 | .678 | 1 |
| `.89–.95` | .679 | `[0,.85]` | 1.203 | .577 | 1.19 |
| `.95–1`, u | .578 | `[0,.85]` | 1.277 | .49999 | 1.261 |
| `.95–1`, v | .578 | `[.17,.85]` | 1.203 | .49999 | 1.261 |

- Above the listed a cap, `S≥λ(E_d(a)−.382t)>.4` by monotonicity and the cap endpoint check. In the last three rows `α≥.9` is strictly top: `S≥λ(a/2+.464t)≥.89·.464>.4` by concavity in a. For the other α values, the F bounds follow by concavity in α on `[.49,1]` or `[.49,.9]` as appropriate.
- Minimize `E_d(a)+F√(1−a²)` at the a endpoints and at d when interior, by piecewise concavity (use `a/2` in the first row). At v, `a>.17` because `|w|>.17` and λ≤1. Each scalar bound is checked exactly below.

**Other frozen classes.** A same-owner band y has `w_x·w_y≥−|w_x||w_y|/2` (owner wedge 120°), `z_y≥.7` and `|p_y|,|w_y|≤√.51<.715`. Thus `−x·y≤.358|w_x|+.281|b_x|≤√(.358²+.281²)<(1−ε)/2`, too small for a far pair. The upper patch centres `f_i/2+(√3/2)c` have dot with x greater than or equal to `−.012|b|`; the lower centres `−(√3/2)f_i+c/2` give at least `−.441|b|` using the all-ray K bound. With patch radius .03 the squared distance is ≤`2+2·.471<D²`. Central loans are short to everything. Thus any residual selected point has its actual owner A, including A₀. All tied owners have the same L.

## 4. One frame, joint extension

Use the actual frozen colours and give residual u,v their owner colours. They are short to one another because the exterior induces a matching. The [short-component lemma](../q10frame2/REVIEW_REQUEST3.md#4-a-necessary-exterior-coupling-for-short-low-kernels) colours residual `C∪P` with two reserves; the independent remaining exterior takes the third. No high choice has been prescribed in advance and no pressure cases are needed. The strict top scores or strict support, band and patch margins persist for the two selected points in a common open neighbourhood, keeping the two support-ray indices. In particular the band separation is strict uniformly over its owner wedges, and the patch separation uses finitely many continuously moving centres. That neighbourhood meets a generic chamber for a finite input; all ties there work. The pointwise proof also works on compact inputs with the same structural hypotheses, without genericity, and gives the uniform diameter bound D/√3 in diameter-one units. With neither edge having a small-W endpoint there is no common-axis estimate here; unrestricted Q10 remains open.

**Exact replay:** `python -B -O Borsuk/agents/q10frame3/replay3.py` checks the nine-site full far graph and the scalar inequalities. `--mutate-cap` reverses the two v projections and must reject `old common cap restored`; `--mutate-capacity` lowers the last q bound to 1.25 and must reject `owner cone capacity: 1`. The geometry, concavity and perturbation arguments are analytic, not sampled.
