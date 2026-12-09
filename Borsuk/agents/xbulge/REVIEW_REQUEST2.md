# Nearby-contact borrowing: exact blocker at every subunit threshold

**Review requested.** The split-ring construction below rules out the radius family with Theorem R contact placement and the original D3E deep trigger. It does not rule out a neutral reserve or freeing near-neighbours by a continuous depth test.

## Rule under test

Fix one orthogonal quarter frame on Π and four distinct quarter colours. Use the fifth colour as reserve; two contacts use distinct quarter colours and the third uses the reserve (Theorem R). Each noncontact may take its quarter colour, the reserve, or the colour of any **nearest** contact at Euclidean distance ≤ρ; allow all exact nearest ties, and even both incident colours at a closed quarter boundary. Use ρ=1/4 as the original control, but allow any ρ including ∞ in the test, even chosen per point. Any D3E-deep noncontact (unit neighbour of a contact and excess ≥√2; include the zero-projection limit) is free. Points with zero Π-projection can also be free. All other rules that require a specific subset to go to reserve are stricter. A colouring must separate every pair at distance ≥T.

## B and 435 controls

In wave 1's B let a be the shallow triangle side, D the deep triangle side, and D*=√3−1. The three shallow points have unique nearest contacts and distance squared 2(1−a)/3 to them. For T≥D*, **all B instances work iff ρ²≥2(1−T)/3**: when a≥T and loans are available, pair the shallow points with their contacts and use one free colour for all deep points. Here 2(1−T)/3<T² and D<T. When a<T, put the shallow triple together in an unused quarter colour and the deep triple in the other unused colour. If the radius is smaller, choose T<a<1−3ρ²/2: no loan is available and the shallow triple needs three colours. The radius necessity also holds with closed boundary ties if using wave 1's second shallow ray.

For any M and any fixed ρ>0, B can be set up as a successful borrowing control at every T>√(2−√3): take D→D* so √(1−D)<T and E>M, then a→1. Give each contact its own shallow point and a cyclically different deep point; the two deep-to-class distances tend to √(1−D). For T≤√(2−√3), take D near D* so D>T: the three contacts and three deep points already form a T-far K₆. No sweep of a,D is needed. The 435-point instance still admits the exact 0.95 colouring from wave 1: all 432 noncontacts are deep, so radius and quarter choices do not constrain them.

## RING — any radius, all phases, even with three arbitrarily deep bulges

**Claim.** For every 0<T<1 and finite M there is a finite admissible endpoint set, exact over ℚ(√3), on which the rule fails for every frame and every radius, with three deep points on different sides of excess >M. It also fails if the loan may be to **any** contact within 1/2 (not just a nearest contact).

**Compatible ring limit.** Write pᵢ for the equilateral contacts and put λ=√21−4, B=√(1−λ²)/2. For each i and unit u∈Π consider `zᵢ(u)=−λ pᵢ+B u`. The distance squared from zᵢ to pᵢ is `(1+λ)²/3+B²=1`; to either other contact it is 1−λ. Norm squared is `(3+λ²)/12<1/3`. Within one ring distances are ≤2B<1. Between rings i≠j the squared distance is `λ²+B²|u−v|²`, equal to 1 at v=−u and never larger. Thus the three full rings and contacts are compatible.

**Split each ring.** Replace (λ,B) by rational (a,b) strictly below and sufficiently close to them. All noncontact distances to contacts and other noncontacts now have strict uniform upper slack (for the contact bounds use the formulas above, or continuity at the two non-owning contacts). Add the small rational displacement e pₖ for each k≠i, giving two copies `xᵢₖ(u)=−a pᵢ+e pₖ+b u`. Choose e>0 below that slack and retain strict interior norm. The unique nearest contact is k: its inner product with the W-part is a/6+e/3, the other non-owning contact's is a/6−e/6, and pᵢ's is −a/3−e/6. Every contact distance stays >1/2 since the limiting minimum √(1−λ)>1/2. By taking the perturbations small enough, uniformly in i,k,u, every xᵢₖ is T-far from pᵢ and every pair xᵢₖ(u),xⱼₗ(v) with i≠j is T-far whenever |u+v|<η for some η>0. This follows from the unit distances in the limit and uniform continuity, or from the unperturbed cross squared distance `1−B²|u+v|²`. No ring point is a unit neighbour of any contact after the perturbation. Thus none is D3E-deep under the stated trigger.

**Finite all-phase obstruction.** Take the same rational net on each split ring, with angular gap <min(π/2,η/2); rational half-angle points `( (1−s²)/(1+s²), 2s/(1+s²) )` for 0≤s<1 and quarter turns suffice. For any two distinct quarters, their closures after negating the second have a point in common (the whole arc for opposite quarters, one endpoint for adjacent quarters). Taking the nearest net direction **strictly inside** each quarter on the appropriate side of that point and its antipode gives |u+v|<η. Now let pᵢ,pⱼ occupy these quarter colours, and pₖ the reserve. The T-far pair xᵢₖ(u),xⱼₖ(v) cannot use its default colours (each is T-far from the corresponding contact). Each can borrow only pₖ's colour, already the reserve. Hence both are forced to the reserve. This contradicts T-separation in every frame, including with boundary ties.

**Adjoin deep points.** As in B, add `yᵢ=−D pᵢ+V u₀` with D=√3H−1 and rational H,V>0, H²+V²=1, H→1. These are mutually compatible and E=D²/V²→∞. Their squared distances to the split rings are bounded by `(a+e+D)²/3+(b+V)²<1` for a<3/5, e<1/100, D<3/4, b<1/2, V<1/20. They cause no change in the lists of the original ring vertices. All noncontacts are strictly within the circumball, so no different supporting contacts can evade the obstruction. ∎

## Exact replay and scope

`borrow.py`: a=29/50, b=203/500, e=1/1000, 32 rational directions, three deep additions. At T=19/20: 198 points, 3,198 far edges, six unit edges (contact triangle + deep-to-own contact), 9/9 all-phase covers, DRAT-checked representative UNSAT. Angular checker treats each open chamber and each boundary separately; a regression deletes the boundary requirement and detects the false cover. The same exact instance admits a checked colouring at the aligned closed frame if all three contacts occupy quarter colours and the reserve is neutral. That placement is not the rule under test.

This construction uses the discontinuous exact-unit D3E trigger: the limiting rings themselves are deep (excess `2+(1−λ²)/12`). A rule freeing geometric deep bulges or permitting arbitrary non-nearest loans beyond 1/2 is not refuted here. The unrestricted endpoint and the uniform finite-to-compact obligation are unchanged.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
for f in test_repair repair borrow; do
  bash .scratch/memcap.sh 290 60 uv run --no-project --with numpy python -O "Borsuk/agents/xbulge/$f.py" || exit
done
```
