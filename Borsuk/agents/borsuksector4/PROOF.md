# Balanced diameters instead of sector witnesses

**Result for review:** two exceptional colours are necessary in general and sufficient with arbitrarily many ordinary planar colours (§§4,8). With just three ordinary planar colours, both exceptions cannot be confined to the high transverse region (§9). These are barriers for particular rules, not a five-part theorem.

Scale lengths by √3. Write D=√3, s=D/2, R=√ρ=√(3r), h=√(ρ−s²). Let X be compact of diameter D in the ball of radius R about 0, s ≤ R ≤ 1.

## 1. Balanced diameters

**Lemma.** There is one compact set K containing X, still of diameter D and still inside the ball of radius R, such that in every linear two-plane U there is a unit vector e and a vector m ⟂ e, |m| ≤ h, with m±se in K. The choices in distinct planes are automatically compatible. In particular there are three mutually orthogonal such directions: after one in a prescribed plane, choose the next in its orthogonal complement and the third perpendicular to the first two.

*Proof.* First adjoin the ball of radius D−R about 0. No new distance exceeds D. Take an inclusion-maximal extension K of diameter D by Zorn (a chain union stays bounded and has diameter D). Necessarily K is the intersection of the closed D-balls about its points, so is compact and convex. The adjoined ball ensures |z|≤R for every z∈K, by testing its point furthest from z.

For completeness here is the support argument of [§1](../borsukjoint6/REVIEW_REQUEST.md) in this setting. Fix unit e and maximise e·x over K. The active unit vectors n=(x−y)/D with y∈K at distance D form a nonempty compact set: otherwise x is interior. They satisfy n·x≥(D²−R²)/(2D)>0, so their positive cone is closed. If e were not in it, separate by v with v·e>0 and v·n≤0 for all active n. Subtracting a sufficiently small positive multiple of x makes the latter inequalities uniformly strict. Then x+tv stays inside every defining ball for all small t>0: strict negative derivative near the active centres and uniform slack off that neighbourhood. This contradicts maximality of e·x.

Thus e=Σaᵢnᵢ with aᵢ≥0 and Σaᵢ≥1. For z∈K each 2D nᵢ·(z−x)≤−|z−x|², hence 2D e·(z−x)≤−|z−x|². So x=x(e) is unique and x−De∈K. By the diameter bound this point is x(−e). Compactness and uniqueness give continuity. Hence m(e)=x(e)−se is continuous and even, so m(e)·e is odd and has a zero on the circle in U. The radius bound gives |m(e)|²≤ρ−s² there. ∎

**Consequence.** For the contact plane W take U=W⊥. Rotate transverse coordinates so e=e₃. Then m=(a,b,0,c), c≥0 after reflection. Only three real parameters remain for a fixed contact triangle, or two on |m|=h. One need only split the original X, so auxiliary endpoints need not be coloured unless they belong to X.

**Barrier.** Taking K itself as input defeats every partition test by five **closed** projection sectors. For each projection plane V use U=V⊥. Both endpoints project to the same point, so one fixed pair for that V blocks all rotations, even at zero projection. For any requested ρ use as initial sites three regular contacts of radius R and a centred transverse pair ±se₃. All distances are ≤D (3ρ≤3, ρ+s²≤3), and the contacts force the minimum ball by averaging squared distances. Completion preserves it. This is not a counterexample to Borsuk.
## 2. A sharp three-parameter family

**Lemma.** In the same completion let V be a fixed plane and U=V⊥. Put B=max |P_U z| over K. In suitable U coordinates, K contains

> P=(u,B,0),  Q=(u,B−D,0),   s≤B≤R,   |u|²≤ρ−B²

and is contained in |P_U z|≤B. Here u∈V. Neither a phase change nor a dimension count over arbitrary pairs is needed.

Indeed B≥s by constant width. A maximiser P supports in direction P_U P/B, so its unique opposite Q differs by D times this vector. When V is the contact plane, the complete constraints from the contacts on this pair are |u−pᵢ|²+B²≤3; those for Q follow from D−B≤B. In particular at B=R only u=0 remains. At B=s the U projection is the full disk of radius s, by width in each direction.

**Sharpness as a single-pair parametrisation.** For any fixed contact triangle with R>s, all triples (u,B) satisfying these inequalities occur as a maximum-projection pair in a compact X: take the contacts and the two displayed points. They fit the ball and give its diameter, and the contacts force its radius. There is an open three-dimensional family near u=0 and s<B<R. This sufficiency is for X, not for retaining that exact B upon completion.

**Longest side.** For three contacts one may simultaneously use a balanced chord parallel to V near the longest side pᵢpⱼ. Put μ=arccos(s/R), γ=∠(pᵢ,−pⱼ)≤60°. On the arc from pᵢ/R to −pⱼ/R the odd support excess x(e)·e−s goes from R−s to s−R. At a zero set α=∠(pᵢ,e), β=γ−α; the supports ±s give α,β≥μ. Write the chord endpoints as af+w±se, w∈U, with f the unit vector in V perpendicular to e toward pᵢ. Then

> a²+|w|²≤h²,    (a−R sin t)²+|w|²≤4s²−(s+R cos t)²  (t=α,β).

These are the outer ball and opposite-contact distance bounds. If the side has length D, then γ=2μ, α=β=μ, a=h, w=0. The whole parameter window has width γ−2μ, shrinking to zero as ρ→1.

## 3. A folded sphere defeats the combined transverse rule

**Barrier, all .322 ≤ r < 1/3.** There is a compact example with three supporting contacts on which no choice of transverse diameter e works for the following rule. Use one arbitrary colour N, and give every remaining point a colour according to its projected quadrant in span{x,y}⊥, for x,y the endpoints of that diameter. The axes may be chosen after the pair, with arbitrary tie-breaking. The five parts cannot all have diameter < D. Even completing the example as in §1, and trying closed 72° sectors in every plane first, does not help. This is a rule obstruction, not a Borsuk counterexample.

**Construction.** Use W=span{e₁,e₂}, U=W⊥. Put ε=1−R ∈ (0,.02), t=ε/4 and b=R/2−4ε>0. Take the contacts

> p₀=−R e₂,   p±=R(±s e₁+e₂/2)

and the image F of the unit sphere in span{e₁} ⊕ U under

> Z(v)=t e₁+s v+b |v₁| e₂.

For any v,w the squared distance is s²|v−w|²+b²(|v₁|−|w₁|)² ≤ s²(|v−w|²+|v+w|²)=D². Equality holds for every w=−v. Also

> |Z(v)|² ≤ s²+t²+2st+b² < R²,

since the difference of the middle expression and R² divided by ε is (3/4)(1+R)+s/2−4R+(16+1/16)ε < 0. Distance squared to p₀ is at most 2R²+2Rb<3. For p± the squared distance is convex in v₁ on each half of [−1,1] after cancelling s²v₁² against the transverse square. At 0 it is at most (sR+t)²+R²/4+s²<3, and at ±1 at most

> (s(1+R)+t)²+16ε² = 3−4s(s−1/4)ε+((s−1/4)²+16)ε² <3.

The contacts satisfy their mutual bounds, and their average is zero. Thus X=F∪{p₀,p±} has exactly those contacts, diameter D and squared radius ρ in scaled units.

**Failure.** For any unit e∈U the endpoints x,y=t e₁±s e lie in F and are the unique diameter in direction e, even in a completion (§1). This works simultaneously for the balanced and maximum-height choices: all e occur and the projection on U is the disk of radius s. Their span is span{e₁,e}. Let d be a unit vector of U perpendicular to e, so the quadrant plane is span{e₂,d}.

For 0≤θ≤π put v(θ)=cos θ e+sin θ e₁. The continuous endpoint paths Z(±v(θ)) form diameter pairs and exchange ends between 0 and π. For 0<θ<π both project to b sin θ e₂. If the ray is interior to a quadrant, one endpoint must lie in N. Even on a boundary at least one must lie in the closure of N: otherwise both endpoints have neighbourhoods disjoint from N. Perturb ±v(θ) to (±v(θ)+λd)/√(1+λ²) with λ>0 small. The two projections coincide strictly inside the same quadrant. Their distance tends to D, contradicting a strictly smaller diameter for that colour.

Consequently the two closed sets of θ where the respective endpoints are in the closure of N cover [0,π], by taking limits at the ends too. They are disjoint since that closure has diameter <D. One must be all of [0,π], impossible since the ends exchange. ∎

## 4. General obstruction: one exception cannot repair a planar rule

**Theorem.** On *every* convex body K of constant width D in ℝ⁴, choose an arbitrary exceptional class N, any affine projection L to a plane, and colour K∖N by a function of L alone. The conclusion is unchanged if this is required only over a dense set of projected points, with all other points assigned arbitrarily. No such finite colouring has every part of diameter <D.

*Proof.* Take a unit semicircle e(θ) in ker(linear part of L). The two continuous support endpoints x(e(θ)), x(−e(θ)) are at distance D, have identical images and exchange ends. Existence, uniqueness and continuity follow from constant width: the support planes are D apart, and two opposite support points must differ by De since the diameter is D.

If neither endpoint belongs to the closure of N, move both an arbitrarily small way toward the same interior ball. More explicitly, choose a ball B inside K. For small λ>0, the points (1−λ)x(±e)+λz, z∈B, stay outside N by compact boundedness. Their common image ranges over a relative open ball in L(K) as z ranges over the interior of B. Choose z for which the rule is deterministic there. The points have the same colour and separation (1−λ)D, contradicting the maximum of finitely many strict diameter bounds as λ↓0. Hence at every θ at least one endpoint belongs to the closure of N. The connectedness and exchange argument of §3 finishes. ∎

In particular no choice of the quadrant plane, translations, use of a second pair to choose the frame, or replacement of quadrants by other planar cells with ties confined to boundaries of empty interior fixes this rule. This does not exclude using the second pair to *change colours within fibres*, or using two exceptional colours.

## 5. Two chords: a second exception still cannot save the diametral ball

For two unit directions e,f let m,n be midpoints of diameter pairs parallel to them and set q=m−n. Their four cross-distances are ≤D exactly when

> |q|² + 2s |q·(e±f)| ≤ 2s²(1∓e·f)

for both signs, by expansion. In particular for e⊥f one needs |q|²+2s(|q·e|+|q·f|)≤2s². This can be imposed with the two sets of contact and sphere inequalities; together they suffice to realise the two chords by taking the finite union with the contacts.

**Two-exception barrier.** For every .322 ≤ r < 1/3 there is a three-contact X for which no finite colouring of the following kind works:

- One colour is contained in the closed ball with diameter any transverse diameter of X.
- A second colour is completely arbitrary; it may in particular come from any second diameter or choice of complementary frame.
- The rest are determined by projection to the contact plane W, with arbitrary behaviour allowed off a dense subset of the projection.

The same applies with the first colour contained in *any one* closed ball of radius s centred in W. Here and below a projected colour rule means that, on each deterministic fibre, **all nonexceptional points share one colour**.

*Proof.* Use the regular contacts of §3. Choose 0<η≤1/100. Adjoin all points

> z(w,e) = w + √(s²−3|w|²/4) e,

where e ranges over the unit circle of U and w over the closed first quadrant of W with |w|≤η. The squared norm is s²+|w|²/4 < ρ. Squared distances to contacts are ≤ρ+s²+η²/4+2Rη<3. For any two of these points the squared distance is at most

> |w−w′|² + 2(s²−3|w|²/4)+2(s²−3|w′|²/4) ≤ 3−(|w|²+|w′|²)/2,

since w·w′≥0. Thus the set is compact and has exactly the required radius and diameter. Every transverse diameter has endpoints ±se and midpoint 0. This last assertion persists in any completion, by uniqueness in each direction.

Fix the first ball centre a∈W. Near w=0 all nonzero w give points outside that ball, because |z−a|²=s²+|w|²/4+|a|²−2a·w > s² for sufficiently small |w|>0, including for a=0. For every unit e∈U at least one of ±se belongs to the closure of the second colour: otherwise choose arbitrarily small w in the open quadrant at a deterministic projected point. Then z(w,e), z(w,−e) have the same residual colour and separation tending to D. The two closed sets of directions selected by the second colour are disjoint, cover the circle and are exchanged by negation. This contradicts connectedness as in §3. ∎

This example still defeats the rule on any completion for the original W, since the argument uses an open set of projected points. It does not exclude two unrestricted exceptional colours, or a rule in which the remaining colours use both planes.

## 6. Sharpness near the kernel: two unrestricted exceptions suffice

**Theorem.** For any X as in §1 (contacts not needed) and any plane W, there are two explicit compact sets of diameter <D such that every diameter x,y of X with |P_W(x−y)|≤ 3/100 meets their union. Here “meets” means at least one endpoint belongs to the union. This includes all coincident-projection pairs. In a constant-width K, every choice of exact kernel diameter lies in the same fibre; one exceptional class cannot even hit all those pairs, by the semicircle argument.

*Proof.* Use K as in §1 and the extremal pair P,Q from §2 for W. Write the coordinates in U=W⊥ as (j,z), where j points towards P's projection. In K take the two closed sets

> ±j ≥ 0,   z ≥ −.03,   j²+z² ≥ .731².

Each has squared diameter at most 2+2(1−.731²+.03) <3: the W dot product is at least −(1−.731²), and the U dot product at least −.03.

Take the given pair with x−y=Dd, choosing the sign so d_z≥0. Then |P_U x|≥√(3−.03²)−R > .731. If z(x)≥0 we are done. Otherwise set A=P if d_j≥0, A=Q if d_j<0, and H=|P_W(x−A)|. Both P and Q have z=0. Their j coordinates are the maximum and minimum in K, respectively. Using |A−y|²≤D² gives

> H²+z(x)² ≤ |x−A|² ≤ 2D d·(x−A) ≤ 2·.03 H.

Thus z(x)²≤.03²−(H−.03)², as required. Intersect both sets with X. ∎

For a fixed X this also catches sufficiently near diameters in the indicated closed band if one widens the two sets slightly: all three numerical inequalities relevant to the diameter margin and the transverse threshold are strict. Equivalently, the remaining compact region after removing relative interiors of the widened sets has no diameters in the band, hence has a uniform gap there. This does not claim uniformity over X.

## 7. Exact limit of that repair

The two sets of §6 plus three ordinary angular sectors on W **do not** suffice, even allowing an arbitrary transverse frame, arbitrary orientation of the sectors and arbitrary ties. This holds simultaneously for .322≤r<1/3 and with exactly three contacts.

Use the regular contacts of §3 and put a=.98, b=.63, c=√(3−(a+b)²). Let w point along p₀ with length c. For three evenly spaced unit vectors nᵢ∈U take

> xᵢ=a nᵢ,   yᵢ=w−b nᵢ.

Take the convex hull with the three contacts. Both squared norms a² and c²+b² are <.966. Distances among the x's or among the y's are ≤D. All squared cross-distances are ≤c²+(a+b)²=3 with equality for each corresponding pair. Distances from contacts to the x's have square ≤1+a²<3, to the y's ≤1+c²+b²+c<3. Convexification preserves diameter; strict convexity of the outer ball ensures the only contacts are the original three.

For any transverse coordinates one xᵢ has z≤−a/2, and its partner has transverse norm b<.731. Neither can even approach a set of §6. Since the origin is interior (the two centred triangles span complementary planes), choose any interior point v whose W bearing is arbitrarily close to w's bearing. Move both endpoints slightly towards v. The y endpoint can be made to have bearing strictly inside a sector incident to w and the perturbed x endpoint has that same sector, by choosing the bearing of v in its interior. Their distance tends to D. This rules out the stated combination, including its limit versions with thresholds z≥−q and transverse norm ≥p whenever q<a/2 and p>b.

## 8. Exact exception count with unrestricted finite planar colours

**Corollary.** For compact X of diameter √3 and radius ≤1 and *every* W there is a partition of squared diameters ≤2.9999 using two exceptional colours plus finitely many colours determined only by P_W. On the examples of §1 the minimum exception count, with no bound on the number of ordinary finite colours, is exactly two. This does not address the requirement of only three ordinary colours.

*Proof.* Repeat §6 with z≥−.032. The two sets have squared diameter at most 2+2(1−.731²+.032)<2.9999. Give overlaps to the first set. On the remaining points use any finite partition of the projected disk with planar diameters ≤.03, e.g. a grid of side .02. Suppose a same-colour pair in the latter partition has squared distance ≥2.9999. Then |P_U x|≥√(2.9999−.03²)−R > .731, and, choosing x with z(x)≥z(y), the same argument gives

> H²+z(x)² ≤ .0001+2·.03H

if z(x)<0: expand |A−y|² with x−y in place of Dd. Hence z(x)²≤.001<.032². This puts x in an exception, a contradiction. The lower bound is §4. ∎

## 9. Two high exceptions plus **any three** planar colours fail

This strengthens §7. In each radius of the gap there is a compact three-contact X for which no five-colouring with strictly smaller diameters can have both properties:

1. Two exceptional colours are confined to points of transverse norm **at least .715**.
2. On the other points three colours are determined by planar projection to the contact plane, even if this condition is imposed only over a dense set of projected points.

Here no angular rule, connectedness or particular shape of any colour is assumed.

*Proof.* Take the regular contacts of §3, and write wᵢ=(.6/R)pᵢ for i=0,1,2. Take five evenly spaced unit vectors nⱼ in U. Put

> a=√3/(2 cos 18°),  b=√(3−.6²)−a,  c=√(3−3·.6²)−b.

Then .9105<a<.9107, .714<b<.715 and .67<c<.68 (square, using cos²18°=(5+√5)/8). Take the convex hull of the contacts, five high points xⱼ=a nⱼ, and the ten low lifts at each wᵢ:

> wᵢ−b nⱼ,   wᵢ+c nⱼ   (0≤j<5).

High and low points have squared norms ≤max(a²,.36+b²)<.966. Squared distances to contacts are ≤1+.36+b²+.6<3. The high points have diameter D, with diameter graph a five-cycle (join indices differing by two). High-to-low squared distances are at most .36+(a+b)²=3, attained by each xⱼ and the negative lift at index j over **each** wᵢ. Low-to-low transverse distances are bounded by b+c: for unlike signs this is immediate; for like signs use 2b cos 18° < 1.37 < b+c. Hence squared distances between low points are ≤3·.6²+(b+c)²=3, attained between opposite-sign lifts of the same index at any two distinct sites wᵢ. The contacts thus remain the only sphere points and force the required minimum ball. The origin is interior by the two centred polygons.

At least one xⱼ lies outside the closures of both exceptions since a five-cycle is not bipartite, and neither closure can contain a diameter edge. Its three negative lifts and three positive lifts (same j) are also outside both closures by the strict height bounds. These seven points produce four fibres over 0,w₀,w₁,w₂ with a diameter edge between every two fibres.

To handle arbitrary ties, replace all points in each fibre by (1−λ)z+λv, with the same v for that fibre chosen in a small interior ball so the resulting common projection belongs to the dense deterministic set. This works independently at all four sites and the perturbed points still avoid both exceptions for sufficiently small λ. Four fibres must repeat an ordinary colour, giving a same-colour pair with distance arbitrarily close to D. This contradicts strict reduction. ∎
