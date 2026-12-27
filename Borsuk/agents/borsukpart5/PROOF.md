# Six overlapping cells on the five-dimensional contact body

**Theorem (paper proof for review).** Let X⊂ℝ⁵ be compact of diameter one, with minimum enclosing ball centred at zero and **squared** radius

> 813/2000 ≤ r ≤ 5/12.

For **every** minimal support, the entire outer body (the minimum ball intersected with the closed unit balls about the support points) admits a fixed partition into six parts of squared diameter ≤19999/20000. The rule uses only the ordered support. The interval length is 61/6000>.01. This lowers the all-shape endpoint from [33/80](../borsukfix5/PROOF.md) by .006. No claim is made for all shapes between the small-radius regime and 813/2000.

The [sampling pilot](MAP.md) suggested anchoring colours to individual contacts, with room for several choices at a point. The proof uses no sampling assumption. It pays for non-nearest labels from the slack in a weighted sum of the contact constraints. The resulting parts need not be convex, even with perfectly regular contacts.

## 1. Coordinates

By the minimum-ball characterization, 0 lies in the convex hull of X's points on the sphere. Indeed a strict separating vector would give a centre shift reducing the radius, using compactness. Take any minimal such support p₁,…,pₘ. Its weights λᵢ>0 sum to one, and minimality gives affine independence (otherwise perturb the weights to remove a point). Thus m≤6. The variance identity gives

> r = Σ_{i<j} λᵢλⱼ ‖pᵢ−pⱼ‖² ≤ (m−1)/(2m).

Since r>2/5, **m=6** and the support spans. Scale the outer body and contacts by √2, writing zᵢ=√2pᵢ and g=1−2r∈[1/6,.187]. Put H=I+Δ, where Δ has zero diagonal and Δᵢⱼ=1−‖pᵢ−pⱼ‖²≥0 off the diagonal. The Gram matrix of z is H−g11ᵀ. The matrix **H dominates I entrywise**, not necessarily in semidefinite order.

For a point x in the scaled outer body choose coefficients

> x=−Σ hᵢzᵢ, h≥0, min hᵢ=0, P=Σ hᵢ.

This is unambiguous: all lifts differ by a multiple of λ, so given any lift h⁰ subtract λ minⱼ(h⁰ⱼ/λⱼ). No conditioning or shape constant is required.

Write u=‖x‖²≤1−g, b=(1+g−u)/2≥g, L=b+gP. Since ‖x−zᵢ‖²≤2, we have x·zᵢ≥−b. Equivalently

> Hh ≤ L1, 0≤hᵢ≤L, u=−Σ hᵢ(x·zᵢ) ≤ bP.

Define the nonnegative slack d=P−u/b. In fact bd=Σ hᵢ(b+x·zᵢ).

## 2. Rule

All terminating decimals are exact. Put

> τ=.0005+10(.187−g), k=5+2τ, a=1−kg.

Here τ>0 and a>0 (kg increases to .935187). Use the closed cells

> **i is eligible at x iff** hᵢ ≤ τL + a(d−g d²/(2L)). (1)

Take the least eligible i to partition. This covers: 0≤gd/L≤1, and some hᵢ vanishes. The rule depends on radius **and** direction within the ball, not on the unknown X. A point on a unit-distance cap opposite a contact cannot get that contact's label: this also follows from the strict diameter bound below once the contact's label is known. Indeed for x=zᵢ the lift is λ/λᵢ−eᵢ, so i is eligible. All points belong to at least one cell and each label contains its own contact exclusively, since for j≠i,

> hⱼ/L = λⱼ/g ≥ (1−5g)/g ≥ .065/.187,
> (τL+a(d−gd²/(2L)))/L ≤ τ+a/(2g) = (1/g−5)/2.

For the comparison use λⱼ≥1−5g, from Hλ=g1 and nonnegative Δ, and (1−5g)/g>(1/g−5)/2.

### Not a simplex fan

Near zero the positive τ gives full overlap. More strongly, the actual second part can be nonconvex. Take the regular unit-edge support (g=1/6, H=I) and

> h=(.177,0,.08075+j,.08075−j,.08075,.08075), j=0,±.05.

All three points lie in the scaled body: u=Σhᵢ²−gP²<.021 and max hᵢ<L. In (1) the right side is >.178 for j=0 and <.177 for j=±.05. Thus both endpoints have label 2, while their midpoint has label 1. All three label decisions persist on neighbourhoods, so this is not just a choice of ties on conic faces.

## 3. Shared-label inequality

For two points x,y in a common **closed cell**, prime the notation for y and put v=‖y‖², q=u+v, B=bb′. The overlap in the shared coordinate i gives

> Σⱼ(L−hⱼ)(L′−h′ⱼ) ≥ LL′−hᵢL′−h′ᵢL ≥ (1−2τ)LL′−aW,
>
> W=dL′+d′L−gdd′.

The second inequality follows from (1) and d²L′/L+d′²L/L′≥2dd′. This is the reason for the quadratic slack term. Consequently

> x·y = hᵀHh′−gPP′ ≥ h·h′−gPP′
>
> ≥ PL′+P′L−kLL′−gPP′−aW
>
> = −kB+a(Pb′+P′b+gPP′−W)
>
> = −kB+a(ub′/b+vb/b′+guv/B) ≥ −kB+a(q+guv/B). (2)

The penultimate identity substitutes P=u/b+d and P′=v/b′+d′. In the last inequality the difference of the mixed terms from q is (b′−b)(ub′−vb)/B≥0 since b decreases with u.

## 4. Scalar certificate

Suppose D=‖x−y‖²≥t=1.9999. Then q≤2−2g≤5/3<t. By Cauchy, D≤q+2√(uv)≤2q, hence q≥t/2 and uv≥(t−q)²/4. Also B≤z² where z=(1+g−q/2)/2. By (2),

> D ≤ (2kg−1)q+2kz²−ag(t−q)²/(2z²) =: F(g,q). (3)

It suffices to check g=.187. Indeed (kg)′=k−20g≥1.261, so kg is increasing. Also (ag)′=1−2kg+20g²<0, using kg≥.90. Since z>0 increases, the negative term in (3) increases. The derivative of the first two terms is
2q(k−20g)+2z(k−20z)>0
by q≥.99995, z≤.344, k≥5.001.

At g=.187 define the gap polynomial

> G(q)=2z²(t−(2kg−1)q−2kz²)+ag(t−q)².

It is positive throughout [t/2,5/3]. For a short rational check substitute q=(t/2+(5/3)s)/(1+s). In order from degree 0 to 4, the coefficients of (1+s)⁴G(q) exceed

> .00015, .12, .19, .09, .016.

Thus G>0 including the right endpoint by the leading coefficient. This contradicts D≥t. Undoing the √2 scaling, each closed cell has squared diameter ≤t/2<1. The conclusion therefore also holds for nonclosed bounded X by restricting the partition obtained for its closure.

## 5. Parameter selection and limits

Within the sufficient test (3), increasing τ for fixed g increases F. The maximum payment of the form α(d−gd²/(2L)) in the shared-label cancellation above is α=a: for equal slacks and L the arithmetic–geometric mean bound in that step is equality. This is a limit of the payment estimate, not of all cells. At g=.187, q=t/2, the endpoint condition on τ changes sign between .0009 and .001. The chosen .0005 leaves a positive margin while allowing τ to grow to >.20 at the regular end. Even with τ=0 the endpoint test already fails at g=.1871 (r=.40645); improving past that obstruction needs more than retuning τ in (3).

## 6. Verification

- [check.py](check.py) certifies the derivative bounds, all five polynomial coefficients, the two endpoint payment tests and nonconvexity with exact fractions.
- [verify.py](verify.py) independently verifies the two-variable bound, without differentiating or using the polynomial. On a closed rectangle [g₀,g₁]×[q₀,q₁] use k≤K=k(g₀), a≥A=1−K g₁ and B≤Z=((1+g₁−q₀/2)/2)². Accept only if A>0 and
  q₁+2KZ−2A(q₀+g₀(t−q₁)²/(4Z))<t.
  Otherwise bisect and require both closed children. This covers the entire rectangle with 368 leaves, maximum depth 21.
- [Envelope.lean](Envelope.lean) checks the payment inequality after multiplying through by LL′, the shared-label cancellation and the positive quartic independently on the slightly larger interval [t/2,1.7]. It does not formalize the geometric proof.
- Negative controls: the two arithmetic checks must both reject raising the g endpoint to .1871, raising τ at .187 to .001, or lowering t to 1.99. The second additionally rejects dropping one label on the regular body by checking the six contacts. The parameter failures are not geometric impossibility claims.

Replay from repository root (the sample search is not needed):

```sh
python3 Borsuk/agents/borsukpart5/check.py
python3 Borsuk/agents/borsukpart5/verify.py
lake env lean Borsuk/agents/borsukpart5/Envelope.lean
(cd Borsuk/agents/borsukpart5 && shasum -a 256 -c SHA256SUMS)
```
