# A contact cap and four cones

**Reviewed: [accepted](review/R2_2027-01-02.md), no corrections ([request](REVIEW_REQUEST_RIM.md)).** Let X in ℝ⁴ have diameter 1, with smallest enclosing ball
of squared radius .322≤r≤1/3 supported by three contacts. Choose a longest side
of their triangle. Under (R) below, X splits into five parts of diameter ≤.994.
No finiteness assumption. This does not settle the three-contact band.

## Coordinates and extra hypothesis

Let M be the chosen side's midpoint. Use coordinates (u/√3,z,b) from M:
the first axis points toward the ball centre, z runs along the side, and
b=(x,y) is perpendicular to the contact plane. Write h=|b|, w²=z²+h², F=u²/3+w².
The extra hypothesis, for every site, is
> (R) F + .999 h ≤ 3/4.

For example, (R) follows if X has a radius-1/2 ring around M in the b plane,
even just samples with unit directions having support ≥.999 in every direction
(a regular 71-gon suffices). Expand the distance to a sample opposite b.
Such a ring in X requires side length 1 by the ball constraint. For (R) alone
take equilateral contacts of side .99, radius ρ=.99/√3, and one planar site
opposite a contact at radius 1−ρ. Diameter is 1 and F≤3(.99)²/4 throughout.
Conversely (R) is not automatic: for equilateral unit contacts add one point at transverse
height 1/2 directly over the ball centre. Its contact distances squared are
7/12, but F+.999h=1/3+.4995.

Let d be the chosen side length, a the distance from M to the centre, e=√3a.
The largest central gap is ≥120° and <180° (the centre is inside; antipodal
contacts are impossible). Thus
> 1≥d≥√(3r)>.982,  a²=r−d²/4,  .268<a≤√r/2,  .464<e≤.5.

Colour u≥U=e+.511 with one cap colour. By the midpoint identity its squared
diameter is ≤4(1−.511²)/3=.985172. Else maximize the four scores
> ±x+z/√2,  ±y−z/√2.

Break ties arbitrarily. We bound even the closed cones at u≤U.

## Two site bounds

The ball and the two side contacts give
> F ≤ 1/4 + 2eu/3,  F ≤ .75 + .0085 − d|z|.

For u<0 we also have F≤.363+.96u. Indeed write the third contact as
(a+l,k,0) in unscaled coordinates, l>0 (the centre is inside), l²+k²=r.
The two side distances imply 2al+d|k|≤1−2r≤.356. Hence |k|<.055:
.536√(.322−t²)+.982t is concave and >.356 at .055 and .363,
and t≥.363 already contradicts the linear term. Thus l>.564, a+l>.832.
For u<0 we have |z|≤.5, so distance to this contact gives
F≤1−.832²+.055+2(.832)u/√3 ≤.363+.96u.

In every noncap cone:
> F + .688 w ≤ .75; if h≥√(2/3)w then F + .815 w ≤ .75.

The second follows from (R). For the first, w≤.38 suffices directly when
0≤u≤1.011, and u<0 gives F≤.25, w≤.5. Otherwise violation implies
h/w<.688/.999 and |z|/w<(.688+.0085/.38)/.982, whose squares sum to <1.

## Why two scalar maxima suffice

Take two sites in the same cone. By symmetry use +x, so x≥0 and x+√2z≥|y|.
The three generating rays in (z,x,y) are (1,0,±√2), (−1,√2,0), giving unit
generators of pairwise product −1/3. Two unit directions in the cone have
product ≥−1/√3. Indeed minimize the product on its spherical triangle.
An interior minimizer would require antipodes, impossible. Against a vertex
the opposite edge gives ≥−1/√3 by normalizing a convex combination (norm
≥1/√3); incident edges give ≥−1/3. For interiors of distinct edges sharing
vertex g, stationarity toward g gives p·g=D q·g, q·g=D p·g for the two
unit directions with product D. At a negative minimum |D|<1, so both are
perpendicular to g. Projecting the other two vertices off g gives D=−1/2.
Two points on one edge give ≥−1/3.

Usually take K=1.578. If both sites have h<√(2/3)w then each has
z>w/√3 (the sign follows from the cone), so their residual product is
≥−ww'/3; take K=4/3. Hence, with v the second axial coordinate and
2ww'≤w²+w'², squared distance is at most
> (u−v)²/3 + K(w²+w'²).                                           (1)

For K=1.578 label the two sites so their available coefficients γ in
F+γw≤.75 are .815 and .688. For K=4/3 use .688 twice.
At 0≤u≤U bound w² by the lesser of
> A(u)=1/4+(u−u²)/3,   Bγ(u)=(√(γ²+3−4u²/3)−γ)²/4.

The change A→B is at mγ=3(1−γ²)/(2+6γ²), by squaring (the other root is
3/2). Thus .168<m₁<.169 for γ=.815, .326<m₂<.327 for γ=.688.
On a B branch (1) is convex in that coordinate alone: second derivative
≥(2/3)(1−K+Kγ/√(γ²+3))>0. So test just mγ and U on that branch.

On u≤0 use Aₑ(u)=1/4+(2eu−u²)/3. Discard u<−.19: there the stronger bound
.363+.96u−u²/3 makes (1) increasing in u for all v≤U, and at −.19 that
bound is ≤Aₑ(−.19). After reducing B branches, if neither coordinate is U,
(1) increases on each remaining Aₑ or A branch: the derivative times 3 is
2Ke−2(K−1)u−2v on the negative branch, K−2(K−1)u−2v on the positive,
both positive up to .327. If the other coordinate is U, both derivatives
are negative (e≤.5, U≥.975, u≥−.19). Thus it suffices to test:

- Both switches: for K=1.578 the bound is
  .159²/3+1.578(A(.169)+A(.327))<.988; for K=4/3 use 8A(.327)/3.
- Both U: Bγ(U)≤B₂(.975)<.159 where B₂ denotes γ=.688, giving <.502.
- One U and the other −.19: use K=1.578 and B₂(U). The result is convex
  in e (same B calculation, plus a linear term). At e=.464 and .5 respectively,
  B₂(U)<.159 and .1463 (substitute each bound b in b+.688√b+U²/3>.75).
  Hence (U+.19)²/3+1.578(b+Aₑ(−.19)) is <.98608 and <.98724 respectively.

Thus (1) is <.988<.994². Closed pieces work even for infinite inputs.

## Why the choice of apex matters

Take equilateral unit contacts and the regular 512-gon on the radius-1/2
transverse ring at M. Each ring point has distance 1 to the opposite contact P
and distance √(1/2) to either base contact. All lie on the same sphere of
squared radius 1/3; the triangle supports it. All distances are ≤1.

If either other contact is chosen as apex, the ring has u=3/4 and P has u=0
in that new frame (the projection of M=−P/2 from the circumcentre onto the
new axis is 1/(4√3)). Thus P consumes one noncap colour. On this ring each
winning sector of the four scores is a closed interval of length ≤π, paired
antipodally with the opposite one, with ties only at boundaries. This follows
by comparing |x|−|y| with a constant on each quadrant. Empty sectors are allowed.

To reach diameter .9999, the consumed sector must have no grid point in its
interior. Its length is at most one grid spacing. Its opposite then holds at
most two sites. Of the remaining two sectors one must get ≥255 sites, spanning
≥254 spacings in a semicircle. This gives distance ≥cos(2π/512)>.9999.
Even rotating the transverse axes x,y freely and resolving ties adaptively cannot repair
those two choices. This obstruction also works for any four consecutive sectors
of length ≤π with opposite sectors antipodal and disjoint interiors.
It is not a counterexample for the correct apex or rule C.
