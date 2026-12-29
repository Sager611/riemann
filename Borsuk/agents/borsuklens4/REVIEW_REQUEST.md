# Free-ball dichotomy: review requested

The exact statements and full arguments are in [PROOF.md](PROOF.md), reproduced below. The principal claims to audit are:

1. §3: 13 is sharp for finite failure of **the specified last-point assignment**, allowing all eligible centres, orientations, endpoint roles, pairs and wall ties. Check the partner count, closed-to-open quadrant convention and strict endpoint constraints.
2. §§4–7: for every √3/2<R<1 there are exactly-three-contact bodies with all diameters surrounded; there are also bodies with genuine free pairs on which endpoint-only repairs fail for all choices. Both fail the single-projection rule with one exception. Check width, contacts after weighted averaging and after radial pinning, and that both obstructions are nonvacuous on the free example. The underlying rank-two obstruction is prior work, not claimed as new.
3. §§1–2 and §7: direct lens estimate extends to nonminimal centres; compact Helly needs a closed trial or a limit, and four indispensable blockers can become arbitrarily weak, even on a smooth example.
4. §8: verify arithmetic and labels with `python3 -O check.py`. Check the indicated margin is an upper bound only for the finite samples. The numerical study establishes neither optimality nor a continuous partition.

No general free-case solution or disproof of Borsuk's conjecture is claimed.

---

# Diameter lenses in four dimensions

**Result for review: both assignment rules fail.** §3 gives a sharp 13-point obstruction to the last-point rule. §§4–5 give explicit all-surrounded bodies with exactly three contacts and all diameter directions. §6 defeats both rules on one body even when free pairs exist. §7 shows why retaining four blockers can leave almost the entire lens. No five-part theorem for the general free or surrounded case is claimed.

Put a=√3/2 and D=2a. Throughout X⊂ℝ⁴ is compact, diam X=D and X fits in a ball of radius below 1. Its least enclosing radius squared is 3r.

## 1. Free balls and a direct proof of Lemma A

Fix a diameter ±ae after translating its midpoint to 0; |e|=1. Write z=se+p with p⊥e. A containing ball with this diameter on its boundary has centre c∈e⊥ and radius √(a²+|c|²) by subtraction of the boundary equalities. Its exact condition is

> g(z):=(|z|²−a²)/2 ≤ p·c for every z∈X.     (1)

Thus the diameter is free iff the closed convex set C in e⊥ given by (1) meets |c|<1/2. If C≠∅ it has a unique closest point c₀ to 0, so a sequence of radii tending to 1 from above does not establish freedom. The distinction |c₀|=1/2 versus |c₀|>1/2 is real. When C is empty not even an arbitrarily large finite ball works.

**Lemma A, corrected and generalised.** Assume (1) with 0<h=|c|<a, let f=c/h and write p=t f+b where b∈{e,f}⊥. Put N={g<0}∩X, M=X∖N. For any z,w∈M neither of which is ±ae,

> b(z)·b(w)≥0 implies |z−w|<D.

*Proof.* The lens |z±ae|≤2a gives g(z)≤a(a−|s|). Write u=g(z)/a, v=g(w)/a. Then on M,

> 0≤u≤a,  |s|≤a−u,  t≥au/h.

Consequently

> (D²−|z−w|²)/2 ≥ b(z)·b(w)+t(z)t(w)−uv ≥ b(z)·b(w)+(a²/h²−1)uv.

Equality at D with nonnegative transverse product forces uv=0. Say u=0. Equality in the axial estimate requires |s(z)|=a unless v=a. But v=a implies |w|=√3a=1.5 and s(w)=0; this makes w and the endpoints an equilateral triangle of side D, impossible since the enclosing radius is <1. Hence z is ±ae. ∎

No minimality, contact assumption or even membership of the ball centre in the convex hull is needed. In particular this covers limiting h=1/2, and even balls of radius below √(3/2), provided the input has least radius below 1. This avoids the monotonicity substitution of the earlier [Lemma A](../borsukgap4/LEMMA_A.md) and its equality cases.

**Zero displacement.** If c=0, X is in the diameter ball itself. The span of the endpoints is then a line, not a plane; Lemma A as stated need not hold for an arbitrary enlarged plane (a second orthogonal diameter in it suffices). Use the five closed Voronoi cones of a regular simplex centred at the origin instead. Each contains no antipodal nonzero vectors, since a vector and its negative in one cone have equal products with all simplex vertices. Thus its compact intersection with X has diameter <2a.

For h>0 the four closed quadrants of b on M, excluding both endpoints, have no diameter, and N can take either endpoint. This does not yet bound the diameters of the closures.

## 2. What Helly actually gives

For any **closed** trial radius q in centre space, if C misses |c|≤q then at most four inequalities (1) already witness this. Indeed the failed intersections have a finite subfamily by compactness of the closed ball. Helly in dimension three then gives either four halfspaces alone or the ball and at most three halfspaces. This is stronger than five. For finite X we may equally use the open ball: Helly does not require closedness for a finite convex family. Equivalently, if 0<dist(0,C)<∞ for a finite system then the nearest point is certified by at most three active inequalities: it is a nonnegative linear combination of their normals by normal-cone separation and conic Carathéodory. Taking products with any feasible c gives c₀·c≥|c₀|².

For compact X, being surrounded is equivalent to such a finite failure at **every** q<1/2, but the witnesses can depend on q. One cannot demand a single finite subfamily at the strict threshold.

**Counterexample.** Use orthonormal e,f,k and take ±ae together with
> zᵥ⁺, zᵥ⁻ = (a−v²/(3a)) e + u f ± v k,     u=v²/3+v⁴,     v=1/(10n), n≥1.

These points converge to ae. Their common defect is g=v²/6+(u²+v⁴/(9a²))/2. Since u/v²≤.344, we have 0<g<v²/6+.14v⁴<min(u/2,v²/3). Thus both lens conditions hold strictly. The entire cluster lies within .11 of ae, so the diameter D is unique. Its minimum enclosing radius is <1: the ball of radius .95 centred at .05e suffices by the displayed coordinates. The two signs imply c·f≥g/u→1/2. Centre f/2 satisfies (1), but no smaller norm can. Every finite subfamily admits a strictly smaller multiple of f. This refutes the proposed strict compact Helly statement within the required radius band.

**Not all blockers need be exterior.** Keep ±ae. Add z with s=a−.08/a, p=.08f+tk and g=.05, where t>0 is chosen from |p|²=.10+.16−.08²/a². Add w with s=√(a²−.01), p=−.1k and g=0. These obey the two lens inequalities, |z−w|<1 and are inside the ball of radius .99 centred at .10e (the endpoints are too). They imply c·k≤0 and c·f≥.625. The sole exterior point z permits c=.05p/|p|² of norm <.11; the interior-or-boundary constraints cannot in general be discarded. The example remains true if w is moved slightly inward along e by continuity of the strict infeasibility for the closed half-ball.

**Uniformity.** For any fixed ρ₀<1, translate each compact input into the ball of radius √ρ₀ about 0. The collection of all such nonempty compact sets of diameter D is compact in Hausdorff distance by the compact hyperspace theorem and continuity of diameter. A five-cover of diameter ≤d<D at X covers every sufficiently near input after thickening by (D−d)/4, with new bound (D+d)/2. A finite subcover therefore gives a common ratio T<1 once individual strict covers exist. This conclusion needs genuine strict bounds on each piece, not merely the absence of diameter pairs in nonclosed parts. It also does not follow from the free subcase alone unless its limits are covered.


## 3. Finite obstruction to **all** choices in the unmodified last-point rule

Here eligible balls have radius <1 as in the definition of free (the example also handles ≤1). The rule puts the open diameter ball N and one endpoint in one class, assigns each remaining nonendpoint to a quadrant containing its projection, and puts the last endpoint in any one quadrant class. Even allowing arbitrary assignment on quadrant boundaries, this can fail for every free pair, centre, ordering and rotation on one X. In this example X itself is easily colourable.

Use coordinates e,f and a two-plane U orthogonal to them. Take x=ae, y=−ae, A=1.499f, u=10⁻⁶, t=√(3au), B=√(au−u²), and the ten points

> zᵢ± = ±(a−u)e+t f+Bvᵢ,   vᵢ=(cos(2πi/5),sin(2πi/5))∈U, 0≤i<5.

Their defect is g=au, hence zᵢ+ is at distance D from y and zᵢ− from x. Distances within a ring are ≤2B. Squared distances across rings are at most 4(a−u)²+4B²=4a²−4au. A has squared distance 1.499²+a²<3 from each endpoint and even less from each ring since 2au<2·1.499t. Thus the listed edges with xy are all diameters. The centre .4995f satisfies (1) because g(A)=.7485005<1.499·.4995 and au<.4995t. Therefore r<1/3 and xy is free.

Consider any ball of radius ≤1 through y containing X. Write its centre d e+q, q⊥e. Containment of x implies d≥0. The radius implies |q|≤.5. If zᵢ+ were also on its boundary then

> (2a−u)d=au−q·(tf+Bvᵢ) ≤ au+.5√(4au−u²),

so d<.001. Containment of A then gives q·f≥(.7485005−ad)/1.499>.498. Hence the U-component of q has length <.05, so q·(tf+Bvᵢ)>.498t−.05B>au, a contradiction. By reflection the same applies at x. Thus the central diameter is the **only** free one, even if the radius threshold is relaxed to ≤1.

For every admissible centre of a ball through both endpoints, d=0 and the angle α of q to f satisfies cos α≥2·.7485005/1.499>.998, sin α<.064. Under an isometric identification of {e,q}⊥ with U, orthogonal projection of tf+Bvᵢ differs from Bvᵢ by at most t sin α+B(1−cos α). The ratio to B is <.12 since t/B<1.74. The projected bearings therefore change by at most arcsin(.12)<π/20. Every open quadrant contains one of the projected bearings: choose an original vᵢ within π/5 of its bisector. All these points are exterior. Thus, whichever endpoint is last, each colour class has an unavoidable partner of that endpoint. Changing centres or choosing a different free pair cannot help. This obstruction uses 13 points, not limiting directions. The three classes {x}, {y}, X∖{x,y} already suffice, since no other diameter exists.


### Exact obstruction for the literal rule, and a compact patch

For a fixed ordered pair (x,y) and centre, y last, ignore diameter margins momentarily. The literal rule fails iff the nonzero transverse projections of y's partners other than x meet **every open** quadrant. Indeed any such partner has g>0: equality g=0 on the D-sphere about y forces x. If one open quadrant is clear, move every partner on its boundary to a different quadrant, including all zero projections. Conversely interior partners are forced. Taking the universal quantifier over admissible ordered diameters and centres gives the all-choices criterion; §3 realises it.

**Minimality for the literal rule.** A finite counterexample with a free pair needs at least 13 points. For a fixed free pair xy, each endpoint needs at least five other partners: four bearings on a circle leave a gap of at least π/2 and hence an empty open quadrant. No point can partner both endpoints since an equilateral triangle of side D has enclosing radius 1. This gives ≥12 points. If exactly 12, every point other than x,y is a partner of just one of them.

Take a least-norm c for this pair. It is nonzero (each partner has g>0), and some inequality other than the endpoints is tight since there are finitely many. Say z partners y and is tight. Then yz is also free, so z must have at least six partners. None of y's other partners can partner z, by the equilateral argument. Therefore **all** five partners w of x other than y must partner z. By §1 they all satisfy b(w)·b(z)<0 for the original pair and centre. Their bearings lie in an open semicircle, contradicting blockage at x. This rules out 12 and proves minimality.

For compact X, avoiding an edge is not enough. Here is a strict, stronger local rule. Let F be any closed subset of X meeting every diameter twice (for example the compact set of all diameter endpoints). A strict cover of F extends to X by taking sufficiently small relative neighbourhoods and then assigning the compact remainder to any class: no point of the remainder has any D-partner in X.

Choose radii δ,ε>0 with δ+ε<D, and in F take the caps |z−x|≤δ, |z−y|≤ε. On the compact remainder L={|z−x|≥δ, |z−y|≥ε} use {g≤0} for the first colour and the four closed quadrant pieces of {g≥0} for the other colours. If L∩{g≤0} contains an antipodal pair, remove its g=0 boundary by using {g≤−τ} and {g≥−τ} for sufficiently small τ>0. The four quadrants stay strict by compactness, since at τ=0 they were strict by §1. The first class now lies strictly inside the diameter ball.

In particular, suppose x is isolated in F and the nonzero projected bearings of the partners of y other than x are disjoint from a **closed** quadrant Q, with no zero projections of those partners. Then a strict partition exists. Put x into colour one. The compact set of remaining points of F in M with b∈Q has distance uniformly <D from y if we exclude a small neighbourhood of y (the excluded points themselves are automatically close to y). Thus one can first put a small closed neighbourhood of y in Q's colour. More precisely, take the compact Q-piece of (F∖{x})∩M including y; no point of it is at distance D from y. Adjoin a small y-cap, so its distances to that piece and to itself stay <D. Away from the y-cap and x all other quadrant pieces are strict. Apply the τ perturbation on the remainder as above, including the Q-piece, using compactness of the already chosen cap. Colour one can include x because every other point in it has norm bounded strictly below a. This handles accumulation at y. If both endpoints accumulate, the analogous two-cap test requires the x-cap to avoid D-pairs with the residual first class; this condition is not automatic. The unmodified rule does not settle the free case.


## 4. All-surrounded examples on the entire open range

**Theorem.** For every a<R<1 there is an explicit convex body X of diameter 2a, least enclosing radius R and exactly three supporting contacts needed, with the following properties:
- Every direction in S³ is a diameter direction. Every diameter is surrounded: **no** ball of any radius can contain X and have both endpoints on its sphere.
- No partition relying on any one planar linear projection, even with arbitrarily many ordinary projected parts and one arbitrary exceptional part, can have a strict diameter reduction (§5 gives precise quantifiers).
- Nevertheless a five-part partition exists by normal directions, with an explicit margin.

**Construction.** Let f be a fixed axis. In a plane with coordinates (t,s) take the intersection H of the three closed disks of radius D centred at the vertices
> (1,0), (−1/2,a), (−1/2,−a).

H has constant width D: the exposed arc about each vertex runs between the other vertices, since each supporting circle is clipped by the other two disks exactly there. The outer normals on that arc are opposite to the normal sector of its centre vertex. More explicitly the normals of the arc centred at (1,0) have angles [150°,210°] and the normal sector at (1,0) has angles [−30°,30°]; the other sectors follow by rotations through 120°. They cover the circle and in each direction the two support points differ by D times the unit normal. Strict convexity gives uniqueness. Also H lies inside the unit disk: on the first arc the squared norm is 1+D²+2D cos θ≤1, and similarly for the other arcs. Only the vertices attain 1.

Revolve H about f to get W={t f+v : v⊥f, (t,|v|)∈H}. This is convex by symmetry of H and the triangle inequality. Its support function at a unit vector n is the support function of H at (n·f, |n−(n·f)f|), so W has constant width D, lies in the unit ball, and has as contacts f and the sphere −f/2+a S²⊂−f/2+f⊥. Every meridian plane contains a contact triangle centred at 0. Put

> τ=(R−a)/(1−a),     X=τW+(1−τ)B(0,a).

By support addition X has the same constant width, hence diameter D. Its contacts with the R-ball are exactly R times the contacts above, by equality in the triangle inequality. The centroid identity on any meridian contact triangle forces least radius R and centre 0, and a pair cannot suffice since 2R>D. Its contact triangles have sides RD<D.

**Directions, midpoints, smoothness.** Write w(n) for the support point of W, obtained by lifting the meridian support point. Constant width forces uniqueness: given opposing support planes at distance D, every pair of points on opposite faces has distance at least D, hence must be aligned. Thus
> x(n)=τw(n)+(1−τ)an,  x(n)−x(−n)=Dn,  m(n)=τ(w(n)−an)=m(−n).

Every diameter has this form by taking its direction. The map n↦x(n) is continuous by uniqueness and compactness. This parametrises the whole joint distribution, not just its coordinate ranges. In a meridian vertex sector, w(n)=v is the corresponding unit vertex; in its opposite sector w(n)=v+Dn. Thus
> τ(1−a)≤|m(n)|≤τ/2.

Indeed on a vertex sector |m|²=τ²(1+a²−2a cos θ), where θ∈[−30°,30°] is measured from the vertex; the other endpoint gives the same midpoint. Both extremes occur. For a uniform n on S³ the polar angle φ to f has density (2/π)sin²φ on [0,π], independently of the uniform transverse bearing on S². The preceding formulas give its pushforward to the midpoint distribution.

The point x(n) has unique supporting unit normal n: it belongs to a ball of radius (1−τ)a contained in X and tangent there, centred at τw(n). Any supporting plane must support that ball at x(n). If a ball contains X and touches at x(n) and x(−n), its two outward normals there are n and −n; hence its radius is a. This contradicts R>a. This proves the claimed all-surrounded property without an appeal to numerical separation.


## 5. Projection obstruction and positive rule for the same examples

**Projection theorem ([earlier obstruction, §4](../borsuksector4/PROOF.md), recalled here).** On any compact convex body of constant width D in ℝ⁴, choose an arbitrary affine projection P of rank at most two. Even allowing **one arbitrary exceptional class E** of diameter <D, colouring the rest by P alone cannot yield classes all of diameter <D. This includes any number of ordinary colours and any choice of origin. For finite ordinary fans with strict diameters the same conclusion holds if points on projected walls can choose either adjacent colour.

*Proof.* The kernel of the linear part contains a two-plane. Let L be its unit circle. Each n∈L has unique continuous support point x(n), with x(n)−x(−n)=Dn, by the width argument of §4. Hence Px(n)=Px(−n). Set F={n∈L:x(n)∈closure E}. This set is closed and disjoint from −F since diam closure E<D. If F∪(−F)=L, the two nonempty disjoint closed sets disconnect L. Thus for some n neither endpoint is even in closure E. They must get the same ordinary colour, a contradiction.

For a finite fan with arbitrary ties, assume the walls have empty interior in the projection space and are closed there (for rank two this holds for sectors and quadrants). Replace both endpoints z by (1−ε)z+εw for the **same** w∈X. Their projections remain identical and the attainable common projections have interior, so w can be chosen to avoid the walls. For ε small both points remain outside E. Their distance is (1−ε)D, which exceeds the maximum of the finitely many strict ordinary diameters for ε small enough. This version does not assume any boundary tie convention. ∎

In particular both five planar sectors and four quadrants with one spare ball fail on every X of §4. Nothing here rules out multiple projection planes or multiple exceptional classes.

**Five colours for §4.** Take five unit vertices of a regular simplex centred at 0. For each boundary point x(n) choose a vertex maximising its product with n. The maximum is ≥1/4 because the simplex contains the ball of radius 1/4: its facets have equations vᵢ·z=−1/4. Two normals assigned the same vertex thus have |n−n′|≤2√15/4, by |n+n′|≥1/2. Their boundary points have distance at most
> D(τ+(1−τ)√15/4)<D.

Extend along rays from 0, which is interior (W contains the ball of radius D−1 by the meridian disks). By convexity in each radial multiplier distances are bounded by the maximum of the boundary bound and R<D. Thus these are counterexamples only to the proposed rule, not to the Borsuk claim.

**Scope of the obstruction.** Every compact input in the brief can be embedded in a constant-width completion K with the same least radius R, by the [completion argument](../borsuksector4/PROOF.md#1-balanced-diameters). For R>a the same smoothing τK+(1−τ)B(0,a) has least radius τR+(1−τ)a: the minimal contacts scaled by this radius still surround 0, and the triangle inequality gives containment. The normal and projection arguments apply verbatim. Hence smooth all-surrounded bodies approximate every such completion. Their explicit diameter bound degenerates as τ→1; passing to the limit would require a uniform margin.


## 6. Simultaneous barrier even when some diameter is free

**Theorem.** For every a<R<1 there exists a compact convex X of least enclosing radius R, with three supporting contacts and a free diameter, defeating *both* of the following strategies on the same input:
1. choose any free diameter, either ordering, any eligible enclosing ball and any quadrant rotation; use Lemma A's assignment outside small endpoint caps, assigning at least one endpoint to an ordinary quadrant colour;
2. choose any planar projection, with one unrestricted exceptional colour, as in §5.

Here 'small' is explicit: the two cap radii may be anything strictly below
> d₀ = D√(2−2a/R)>0.

Within the caps even arbitrary colour changes are allowed, and all quadrant-wall ties may be resolved arbitrarily. Outside the caps points with g>0 and nonzero transverse projection in an open quadrant have that quadrant's colour. The other points need not follow any particular rule. This is a barrier to strict diameter bounds; it does not assert a monochromatic diameter for a nonclosed part.

*Construction.* Fix orthogonal unit vectors e,f and h=√(R²−a²). Take ±ae and A=(h+R)f. These are contacts of the ball B(hf,R). The distances from A to the two endpoints have square a²+(h+R)²<3, since h+R<1.5. The centre lies strictly inside the contact triangle, forcing least radius R and exactly three necessary contacts. Adjoin B(hf,D−R), which preserves diameter D, and maximally extend, obtaining a body K of constant width D inside B(hf,R) by the [completion argument](../borsuksector4/PROOF.md#1-balanced-diameters). This is X. The original diameter remains free; §5 applies to every planar projection independently of the choice of pair.

*Why every free choice fails.* In fact take any constant-width D body with least radius R>a, and any diameter x,y admitting a containing ball B(c,R′), R′≤1, touching both. Normalise x=ae, y=−ae, c=h′f, h′>0. The sphere gives a supporting plane at x with outward normal n=(x−c)/R′. By constant width there is an actual point
> z=x−Dn,     |z−y|=D√(2−2a/R′)≥d₀,     |z−x|=D.

It lies in span(e,f) with g(z)=a(a+s(z))>0, where s(z)=a−Da/R′>−a. Thus z is strictly outside the diameter ball, beyond both caps, and has zero transverse projection. For each open quadrant there are interior points of X approaching z with projection in that quadrant: the inner ball B(hf,D−R) used in the construction is centred on the *original* axis, which need not lie in the new plane, but X contains B(c,D−R′). Indeed every point of the latter ball has distances ≤D to X and belongs to X by completeness. Equivalently a width-D body equals the intersection of its D-balls: if a point is separated by a support plane then its distance from the opposite support point exceeds D. Approach z on segments to the inner ball using all four quadrants. For sufficiently short segments these points have g>0 and are still outside both caps. Every ordinary colour has z in its closure and hence cannot take x while retaining diameter <D. Interchanging x,y gives the same conclusion for y. This proves the barrier. ∎

This example attacks both rules with a *nonvacuous* free choice. The smooth examples of §4 attack the dichotomy from the other side: there is no free pair and the proposed projection rule fails. Neither barrier excludes replacing the planar rule on an additional neighbourhood of the partner z, using more than one exceptional class, or exploiting the body to recolour whole fibres.


## 7. Sharp worst case for a fixed lens plus blockers

The number of necessary blockers does **not** by itself imply an appreciable cut. Here is a precise worst-case statement for the relaxation that retains the diameter lens, one prescribed outer ball, and one Helly witness.

Fix a<R<1 and let L=B(0,R)∩B(ae,D)∩B(−ae,D), with closed balls. For ε>0 choose v₁,…,v₄ the unit vertices of a regular tetrahedron centred at 0 in e⊥, and set
> x=ae, y=−ae, zᵢ=(a−ε)e+√(3aε)vᵢ.

For all sufficiently small ε these points lie in L, x,y are the unique diameter pair of the six-point set, and the four zᵢ make it surrounded. Indeed g(zᵢ)=(aε+ε²)/2 lies strictly between 0 and aε; the zᵢ approach x. Summing (1) gives a contradiction for every c, and any three constraints admit a centre of norm 3g(zᵢ)/√(3aε)→0, taking the direction opposite to the omitted vertex. Thus four exterior blockers are sometimes **necessary**, not just sufficient. One can also require the true least radius to equal R: add an equilateral triangle of radius R centred at 0 in e⊥. Its mutual distances are RD<D, its squared distances to x,y are R²+a²<3, so all cross distances to the zᵢ are strict by continuity. There is still just the one surrounded diameter. The exhibited four constraints are still a minimal obstructing subfamily, although other subfamilies may now obstruct too.

Let Lε=L∩⋂ᵢB(zᵢ,D). With δ=√(ε²+3aε) and λ=δ/(D−a),
> (1−λ)L ⊂ Lε ⊂ L.

Indeed for p∈L, |(1−λ)p−zᵢ|≤(1−λ)D+λa+δ=D. Hence for the optimal five-part maximum diameter d₅,
> (1−λ)d₅(L) ≤ d₅(Lε) ≤ d₅(L).

In particular, at each R the **supremum** over these four-blocker relaxations is exactly d₅(L). Any uniform T for this family also suffices on the uncut L: first colour each finite subset after scaling by 1−λ, then pass to a constant subsequence of its finitely many colourings as λ→0 and use finite graph compactness for edges >TD. This is a genuine worst case for these fixed bodies, not an obstruction to *choosing* better blockers, retaining additional contacts, or adapting a cover to X. The relaxation can have diameter >D.

The nonfixity of the radial centre does not rescue the assertion that a blocker must be strong. In a translated outer ball with x,y strictly inside, the same construction works for the six points, and the inclusion follows because 0 still belongs to the convex lens. Analogous two- and three-point configurations use an antipodal pair and an equilateral triangle instead of a tetrahedron.


### Exactly three contacts, not just three needed

To remove even the extra contacts in §4, fix unit vectors v₁,v₂,v₃ forming an equilateral triangle centred at 0. Take the weighted Minkowski average W₀=(3W₁+W₂)/4 of the two revolved bodies with respective axes v₁ and v₂. Width is additive under Minkowski addition, and a unit vector n is a unit contact of this average iff it is a contact of both summands (strict convexity of the unit ball). The common contacts are exactly v₁,v₂,v₃: apart from v₁,v₂ a contact must have n·v₁=n·v₂=−1/2, forcing n·v₃=1. Use W₀ instead of W in §4. Every proof there except the one-axis midpoint distribution goes through unchanged; its midpoint map is the same weighted average of the two corresponding maps. Thus even three **and only three** contacts do not restrict the directions of surrounded diameters.

### Four arbitrarily weak, indispensable blockers on that same example

In the weighted example X=τW₀+(1−τ)B(0,a), take e=−v₁, x=x(e), y=x(−e). The first summand W₁ has w₁(n)=v₁+Dn for n within 30° of e, by the meridian vertex formula. In the support-point sum for x freeze the other summands and vary w₁ and the radius-a ball point with n. This gives points of X
> z(n)=x+ℓ(n−e),   ℓ=3τD/4+(1−τ)a=a(1+τ/2)>a.

Relative to the midpoint of xy take nᵢ=e cos θ+uᵢ sin θ, where uᵢ are the four tetrahedral directions in e⊥ and 0<θ<π/6. Then z(nᵢ) has s=a−ℓ(1−cos θ), p=ℓ sin θ uᵢ and g=ℓ(ℓ−a)(1−cos θ)>0. Summing proves surrounding. Removing any one inequality permits a centre opposite the missing direction of norm 3(ℓ−a)tan(θ/2), below 1/2 for small θ. Thus even on the exactly-three-contact smooth example there are minimal four-point witnesses for one of its diameters converging to an endpoint. The loss of the cuts is real for this choice of witness, not a feature peculiar to sparse sets.

### Exactly three contacts also in §6

In §6 put o=hf and let u₁,u₂,u₃ be the unit directions from o to x,y,A. Before completing, augment the inner ball by points o−(D−R+δ(v))v for every unit vector v. Choose δ(v) to be the minimum of (R−a)/2 and half the least slack D−|−(D−R)v−Ruᵢ| over the three contacts. It is continuous, nonnegative, and positive except at the three directions uᵢ. These added points have radius <a about o, so are pairwise compatible and compatible with the inner ball. The triangle inequality gives compatibility with the three contacts. Complete as before. Every point o+Rv with v not among the three directions now has distance D+δ(v)>D from an added point. Thus the completed body has precisely the desired three contacts, and every obstruction of §6 is unchanged.

### Portable local form of the simultaneous obstruction

If all diameters have the surrounding property, no assignment of centres can begin Lemma A. If there is a free choice in a constant-width body of least radius R>a, the following is forced at both endpoints: each quadrant colour must be modified in every neighbourhood of the partner z of §6 whenever that colour is used at the endpoint. This does not depend on regularity of the quadrants away from the contact plane, only on finding points of each of the four colours arbitrarily close to z. In particular a finite number of additional cuts cannot rescue a single-projection rule if all same-fibre colours agree off the cut boundaries, by §5.


## 8. Finite tests, not a proof about a lens

All six bodies are intersections of a closed outer ball of radius .99999 with closed D-balls about ±ae and the listed sites. Coordinates are axial first, then three transverse coordinates. Except for the separate control the extra sites are positive-defect blockers: their transverse components sum to zero. The outer ball is a relaxation; its centre need not be the actual least centre.

|Case|Axial coordinate and transverse arrangement|Outer centre|1,500 conflicts|2,400 conflicts|2,400 achieved ratio|
|---|---|---|---:|---:|---:|
|contacts|0, equatorial equilateral triangle of radius .99999 (control)|0|0|0|.99977505|
|large4|.85, (.12i,.12j,.12ij) for i,j=±1|0|165|298|.99968668|
|large3|.85, equilateral triangle of radius .20|0|75|379|.99968825|
|medium|.85, opposite vectors of length .20|0|155|201|.99977377|
|weak|.866, opposite vectors of length .008|0|189|7,146|.99973508|
|slide|as weak|(0,0,0,.49)|0|0|.99953915|

Ratios in the last column round **up**. Conflicts are solver search counts, not monochromatic pairs in the returned colouring. The weak body was the most expensive at 2,400 points. A coarser .98 search with 1,500 points stopped after 30,000 conflicts on large4, large3, medium and weak. This does not show infeasibility. No five-colour lower obstruction was obtained at .9998.

[check.py](check.py) regenerates the point lists from [cuts.py](cuts.py) with seed 29. It checks all integer point memberships with rounding margins, checks the [labels](labels/) on all pairs at squared threshold 3·9998²·10⁶, and checks rational slack in §§2–3. Scale is 10⁷; coordinate differences are bounded by 4·10⁷, so 4(4·10⁷)² fits signed 64-bit arithmetic. Replay with NumPy and python-sat from this directory:

    python3 -O check.py

For a fresh search use `python3 cuts.py 2400 29 12000 weak`; substitute any row name or 1500 for the sample size. [scan.py](scan.py) probes the lower ratios. These finite labels upper-bound only the sampled optima. The structural worst-case statement in §7 concerns whole relaxations and does not rely on these experiments.

