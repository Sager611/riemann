# Review request · all six-contact shapes in ℝ⁵

Please review the following paper theorem, especially the direction of the Gram bound, payment of the shared-coordinate loss, and whether the cells are genuinely nonlinear. [PROOF.md](PROOF.md) gives the full computations and replay commands. The [finite pilot](MAP.md) suggested the design but is **not an input to the proof**.

**Claim.** For every compact X⊂ℝ⁵ of diameter 1 and squared circumradius r∈[813/2000,5/12], a fixed partition into six parts of squared diameter ≤19999/20000 works on the entire outer body for every minimal support. That is, it covers the minimum ball intersected with the six closed unit balls around the support points, even though that intersection need not have diameter one. The interval has length 61/6000; the previous general lower endpoint was 33/80.

## Proof

Translate the centre to zero and take a minimal set of contacts pᵢ with 0 in their convex hull. Such contacts exist by strict separation and compactness (else shift the centre to decrease the radius). Minimality gives affine independence and positive weights λᵢ summing to one with Σλᵢpᵢ=0. For m support points, r=Σ_{i<j}λᵢλⱼ‖pᵢ−pⱼ‖²≤(m−1)/(2m). Thus r>2/5 forces m=6, spanning ℝ⁵.

Scale by √2. Put zᵢ=√2pᵢ and g=1−2r∈[1/6,.187]. The Gram matrix of z is H−g11ᵀ with H diagonal entries one and off-diagonal entries 1−‖pᵢ−pⱼ‖²≥0. Thus H≥I **entrywise**.

For x in the scaled outer body take x=−Σ hᵢzᵢ with h≥0 and min hᵢ=0. This is possible and unique because all lifts differ by a multiple of λ: subtract λ times the least ratio of a lift coordinate to the corresponding weight. Write

> P=Σ hᵢ, u=‖x‖²≤1−g, b=(1+g−u)/2≥g, L=b+gP, d=P−u/b.

Since ‖x−zᵢ‖²≤2, x·zᵢ≥−b, or Hh≤L1. Consequently 0≤hᵢ≤L and u=−Σhᵢ(x·zᵢ)≤bP; hence 0≤gd/L≤1.

Set τ=.0005+10(.187−g), k=5+2τ, a=1−kg. We have τ>0 and a>0 since kg increases to .935187. Give x the first label satisfying

> hᵢ ≤ τL + a(d−g d²/(2L)).

These closed cells cover because at least one hᵢ vanishes. At zᵢ the lift is λ/λᵢ−eᵢ; for j≠i we have hⱼ/L=λⱼ/g≥(1−5g)/g since Hλ=g1. This exceeds τ+a/(2g)=(1−5g)/(2g), an upper bound on the eligibility threshold divided by L. Thus each contact is in only its own cell. No point of the opposite unit-distance cap can be given that label by the strict bound proved below.

This is not just a subdivision of conic ties. For a regular unit-edge support take h=(.177,0,.08075+j,.08075−j,.08075,.08075), j∈{0,±.05}. With H=I, g=1/6, u=Σhᵢ²−gP²<.021 and max hᵢ<L; thus all three points are in the body. The threshold is >.178 at j=0 and <.177 at both other points. Hence part 2 contains both endpoints but not their midpoint, with strict decisions. These rational comparisons are in [check.py](check.py).

For scaled points x,y in a common closed cell i use primes for y, v=‖y‖², B=bb′ and q=u+v. Put W=dL′+d′L−gdd′. Since d²L′/L+d′²L/L′≥2dd′, the shared-coordinate loss satisfies hᵢL′+h′ᵢL≤2τLL′+aW. Therefore

> Σⱼ(L−hⱼ)(L′−h′ⱼ) ≥ LL′−hᵢL′−h′ᵢL ≥ (1−2τ)LL′−aW.

Use H≥I entrywise and h,h′≥0, then expand and cancel:

> x·y ≥ h·h′−gPP′ ≥ PL′+P′L−kLL′−gPP′−aW
>
> = −kB+a(Pb′+P′b+gPP′−W)
>
> = −kB+a(ub′/b+vb/b′+guv/B) ≥ −kB+a(q+guv/B).

Here P−d=u/b and (b′−b)(ub′−vb)≥0 because b decreases with u.

Suppose D=‖x−y‖²≥t=1.9999. Then q≤5/3<t and D≤q+2√(uv)≤2q, so q≥t/2 and uv≥(t−q)²/4. Use B≤z², z=(1+g−q/2)/2. The preceding dot bound gives

> t ≤ D ≤ F(g,q)=(2kg−1)q+2kz²−ag(t−q)²/(2z²).

This increases in g. Indeed (kg)′=k−20g≥1.261, kg≥.90, (ag)′=1−2kg+20g²<0, and z increases. The derivative 2q(k−20g)+2z(k−20z) of the first two terms is positive since q≥.99995, z≤.344 and k≥5.001.

At g=.187 the gap 2z²(t−F) is a quartic. Substitute q=(t/2+(5/3)s)/(1+s) and multiply by (1+s)⁴. The coefficients in ascending order exceed .00015, .12, .19, .09, .016 respectively, proving positivity on the entire closed interval, including the right endpoint by the leading coefficient. This contradiction proves the claim upon undoing the scaling. Taking suprema separately in every part gives the same uniform margin. For bounded nonclosed sets apply the result to the closure and restrict.

## Verification scope

- [check.py](check.py): exact coefficients, derivative estimates, nonconvexity, parameter tests.
- [verify.py](verify.py): independent direct rational boxes in g,q; no monotonicity reduction. Both closed halves required on each split. 368 leaves, depth 21.
- [Envelope.lean](Envelope.lean): independent proof of the shared-coordinate payment, cancellation identity and positive quartic on the larger interval through 1.7. Standard axioms only. Not a formalization of the full geometry.
- Both arithmetic checks reject three adverse parameter substitutions; the second rejects a missing label. These controls do not establish an impossibility at other radii.

General radii below .4065, outside the existing low-radius theorem and special support cases, remain open. No unrestricted negative inference follows from any sampling gap.
