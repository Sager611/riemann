# What fails just above 773/2500?

**Certified, pending review:** the four-endpoint exclusion in §3.3 of [record 24829824](https://zenodo.org/records/24829824) is false at 309269/10⁶ for the published phase split and at 7731/25000 for Appendix A’s split. Both extend to seven-point Open3 sets with three bad phases on one labelled fibre. The fan at phase `1/2` splits both sets. The fixtures do not violate the cluster *measure* conclusion. The four tuples, not a globally smallest obstruction, are the witnesses for the relaxation.

## Exact coordinates and replay

Use the bisector chart of §3.1: `u(s,d,f) = (3−5s, √5 s, √15 d, √15 f)/√T₆`, `T₆ = (3−5s)² + 5s² + 15(d²+f²)`. Put `v(s,d,f)=J u(s,d,f)` with `J(C,Z,D,F)=((-2C+√5 Z)/3,(√5 C+2Z)/3,−F,−D)`; `R(φ)` rotates the first two coordinates positively. The two charts use complementary ray pairs of one regular-simplex cone. Put `h₀ = 0.13962`, `δ=h₀−β`. All decimals below are exact.

| r | β | d₁ | s₃ | d₂ | s₂′ |
|---:|---:|---:|---:|---:|---:|
| .309269 | .112 | .3180103 | .0876213 | .0393587 | .0652609 |
| .309240 | .114 | .3174680 | .0873471 | .0324616 | .0662951 |

Set `u₁=u(0,d₁,0)`, `v₃=v(s₃,0,−s₃)`, `u₂=u(0,d₂,0)`, `v₂=v(s₂′,0,−s₂′)`. Give all four radius `a=√r` for the relaxed witness. The inequalities verified in order are `D₁₃(h₀)<1`, `D₂₃(δ)<1`, `D₁₂(β)<1`, `D₂₂(0)>1` (squared distances of the indicated I–L pair). The support tests, `μ²≥(1/(2r)−1)²`, and `d₁≥|d₃|=0` all hold. This falsifies the hypothesis required by Lemma 2, not Lemma 2 as an implication.

For the actual input put `v₁=v(0,0,0)`, `u₃=u(0,−3s₃/(2−5s₃),0)`, `g₁=−u₁·v₁`, `g₃=−u₃·v₃`, `g₂=−u₂·v₂`. Take radii `bᵢ=√(1−r+rgᵢ²)−agᵢ` for `i=1,3`, and `b₂=[2(1+g₂)]⁻¹ᐟ²`. The three pairs at phases `0`, `m=β+10⁻⁷`, `h=h₀+2·10⁻⁷` are

- `(a u₁, b₁ v₁)`;
- `(b₂ R(m)u₂, b₂ R(m)v₂)`;
- `(b₃ R(h)u₃, a R(h)v₃)`.

Each pair has distance exactly one by the radius formula; the other twelve squared distances are strictly below one. The radii `bᵢ` are strictly between 0 and `a`. All three rotated pairs are in the same cone/label at their respective phases, with `h₀<h<a₂` and `β<m<h−δ`. In particular full compatibility and actual unit witnesses do not exclude a single interior bad phase.

Adjoin the radius-`a` direction `−(u₁+R(h)v₃)/‖u₁+R(h)v₃‖`. All six new squared distances lie strictly in `(0,1)`. This point and the two outer endpoints are affinely independent and balance with positive weights proportional to `(‖u₁+R(h)v₃‖,1,1)`. Their average squared distance from any trial centre `c` is `r+‖c‖²` with those weights normalised. Thus the seven-point set has diameter one, squared radius exactly `r`, and `ContactRep 3`.

For a full-dimensional example, the checker proves `u₁,v₁,R(h)v₃` independent by a positive projected three-coordinate determinant. Adjoin a point of norm `1/10` perpendicular to these three directions; every new distance is ≤`√r+1/10<1` for both radii, and affine rank is four because the centre is already in the affine span. Neither variant introduces a new unit pair.

Replay: `python -O Borsuk/agents/pull4/check_phase.py`. All signs use rational interval arithmetic with outward square roots and consecutive alternating Taylor sums. For the three unit pairs the possible closed-cell lists at phase `1/2` are disjoint, even allowing ties. Negative control: change the first radius to `3092/10000`; the first endpoint fails the support test.

## Scope and next decision

- **Not a sharp cutoff for the fan:** the compact-family argument in [REVIEW_REQUEST.md](REVIEW_REQUEST.md) extends Theorem 1 to some radius above 773/2500 with a uniform margin. No all-orientation obstruction at either fixture radius was shown.
- **Not just more tree nodes:** the same certified three-phase predicate is genuinely false at the first radius above. Changing phase constants or proving a bound on *measure* without forbidding a single middle phase remains open.
- **Open3 endpoint needs another chord type:** at `r_VF=(4−√6)/5`, a ray `a₄` and the normalized sum of the other three rays of its cone have inner product `−√(3/8)`. For every `r∈[r_VF,1/3]` continuously move the normalized sum toward the fixed ray within the cone until their inner product is `−(1/(2r)−1)`. At radius `√r` they give a unit pair. Add the opposite bisector at radius `√r`: the other two squared distances are `2r+2√(r(r−1/4))≤1`, and the triangle has a strictly positive centre representation. Projection of `−a₄` onto the cone has all three other rays active, so the two-ray label reduction cannot cover even these real Open3 inputs. This is a one-orientation obstruction, not a fan obstruction. See also the earlier vertex–facet barrier in [R096](../../rounds/R096.md).
