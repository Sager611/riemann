# ℝ⁵ row 4 at r = 3/8: angular-guard obstruction and three uniform subcases

[R2](review/R2_2026-12-09.md) found no gaps except in the §C barrier; the height argument below corrects that gap. No Lean or full-endpoint claim.

Let \(V=\mathbb R^3\), \(\Pi=\mathbb R^2\), and let \(p_i\in V\) be the four even-minus sign triples divided by \(2\sqrt2\). Set \(R^2=3/8\). An admissible \(X\subset V\oplus\Pi\) contains these contacts, lies in \(\bar B(0,R)\), and has diameter 1. The mean squared distance of the contacts to a centre \(o\) is \(R^2+|o|^2\), so the enclosing radius is \(R\) and the centre is 0. A support of at most three points cannot give this radius: the weighted squared-distance identity bounds its squared radius by \((1-1/3)/2\).

## A. Exact obstruction even with adaptive sector widths

**Rule.** Choose any three consecutive angular sectors in \(\Pi\) with disjoint interiors covering the circle. Give two sectors one spare colour each and recycle the third to the four nearest-contact colours. Points \(x=(w,b)\) with \(|b|\le s\) always use a nearest contact; other points use their sector's rule. Widths, rotation, recycled sector, cutoff and ties may depend on the set. One **144-point admissible set** forces a part of diameter **exactly 1** for every such rule with \(0\le s<q=\sqrt{(31/200)^2+(16/257)^2}>1/6\). In particular the neighbouring cutoff \(5/32\) fails. No obstruction to individual contact borrowing in dedicated sectors is claimed.

**Points.** Identify \(\Pi\) with \(\mathbb C\). Let
\[
 a=255/514,\quad t=16/257,\quad c=31/200,\quad q=\sqrt{c^2+t^2},\quad
 \beta=2\arctan(t/c),\quad \theta=2\arctan(10^{-4}),\quad \gamma=2\arctan(10^{-9}).
\]
For \(j=0,1,2\), use cyclic orthonormal axes \(e_j\) in \(V\), put \(u_j=e^{2\pi i j/3}\) and \(v_{j,\sigma}=e_j\cos\theta+\sigma e_{j+1}\sin\theta\), \(\sigma=\pm1\). Include the six doublets
\[
 x_{j,\sigma}=(a v_{j,\sigma},q u_j e^{i\sigma(\beta+\gamma)}),\qquad
 y_{j,\sigma}=(-a v_{j,\sigma},q u_j e^{i\sigma\gamma}).
\]
Also include the contacts and the 128 points \((p_1/4,\tfrac12 e^{2\pi i k/128})\), \(0\le k<128\). The latter all have unique nearest contact 1.

**Admissibility.** Each doublet is unit: \(a^2+t^2=1/4\) and its transverse chord is \(2t\). Each shallow point has norm squared \(1/4+c^2<3/8\). Its squared contact distances are at most \(5/8+c^2+a(\cos\theta+\sin\theta)/\sqrt2<1\). Within a patch \(j\), crossing between opposite axial signs of different doublets gives squared distance \(4a^2\cos^2\theta+4(t\cos\gamma+c\sin\gamma)^2<1\); equal axial signs give at most \(4a^2\sin^2\theta+4q^2<1\). Between patches the axial distance is at most \(\sqrt2 a+2a\theta<3/4\), and transverse distance at most \(2q<2/5\). The polygon points have norm squared \(35/128<3/8\), pair distances at most 1, and squared contact distances at most \(75/128+1/4<1\). Between polygon and patches the squared distance is less than \((2/3)^2+(7/10)^2<1\), since \(|p_1/4|<1/6\) and \(q<1/5\). Thus every noncontact point lies strictly inside the enclosing sphere. Reselecting contacts does not change the available support.

**All angles.** In each patch the two angular intervals are \([\gamma,d]\) and \([-d,-\gamma]\) about its centre, where \(d=\beta+\gamma<\pi/4-1/80\): \(\cos d>18/25\), \(\cos(\pi/4)<283/400\), and cosine is 1-Lipschitz. Write \(W=\pi+\pi/64\). We have \(W+4d<2\pi\) and \(W+d<4\pi/3\). A sector of width \(>W\) contains a strict antipodal pair of the polygon: the open range of first endpoints with their antipode also interior has length \(>\pi/64\), the grid spacing. Such a pair is monochromatic whether the sector is dedicated or recycled.

Otherwise all widths are \(\le W\). An arc **captures** a patch chord if both endpoints are interior. A noncapturing arc containing a patch centre has at most \(d\) of room on each side of the centre (room \(>d\) on either side captures that chord). Hence it has width \(\le2d\), and at most one arc is that narrow by \(W+4d<2\pi\). If every centre lies in at least one capturing arc, there must be at least two capturing arcs: one arc containing all three centres would have width \(\ge4\pi/3>W\). Otherwise rotate the centre in a noncapturing arc to 0, writing that arc as \([-l,r]\) with \(l,r\le d\). The other centres \(2\pi/3,4\pi/3\) must be in distinct remaining arcs: an arc from \(r\), or to \(2\pi-l\), containing both has width \(\ge4\pi/3-d>W\). Both remaining arcs capture, since neither can be narrow. Thus at least one dedicated arc captures a unit chord. This proof permits zero-width arcs and arbitrary boundary ties: the offending endpoints are strict. All offending heights are at least \(q>s\). The obstruction is already finite, independent of the requested margin.

## B. Pair identities

Identify \(V\) isometrically with \(\mathbf1^\perp\subset\mathbb R^4\) by taking \(p_i=(e_i-\mathbf1/4)/\sqrt2\). For \(x=(w,b)\), write \(h=|b|\), \(\lambda=\mathbf1/4+\sqrt2 w\), \(\delta=3/8-|x|^2\). Then \(\sum\lambda_i=1\), \(|\lambda+\delta\mathbf1|^2=1-2h^2+4\delta^2\), and \(|x-p_i|^2=1-\delta-\lambda_i\), so \(\lambda_i+\delta\ge0\). Nearest contacts maximize \(\lambda\). For a second point use \((h',\mu,\eta,b')\); put \(D=\delta+\eta\). Then
\[
 |x-y|^2=1-F-2b\cdot b',\qquad F=(\lambda+\delta\mathbf1)\cdot(\mu+\eta\mathbf1)-4\delta\eta\ge-D^2.
\]
For a common nearest contact \(i\), normalize the shifted coordinates to probabilities. Each is a convex combination of uniforms on nonempty subsets containing \(i\) (sort with \(i\) first; use successive differences). The dot product of any two such uniforms is \(\ge1/6\): if one set has size 1 or 4 it is \(\ge1/4\); size pairs \((2,2),(2,3),(3,3)\) give \(\ge1/4,1/6,2/9\), respectively. Hence
\[
 F\ge(1+4D-2D^2)/6\ge1/6 \quad(0\le D\le3/4).
\]
The maximum of each shifted vector is also at least its squared norm divided by its sum. Taking just coordinate \(i\) in the dot product gives
\[
 F\ge\frac{(1-2h^2)(1-2(h')^2)}{(1+2D)^2}-D^2.
\]
In particular, if \(\min(h,h')\le5/32\), the first bound for \(D\ge9/200\), and the second for \(D\le9/200\), give \(F>39/200\). The respective lower bounds are \(23519/120000\) and \((487/512)(1/4)/(109/100)^2-(9/200)^2\). Now \(2hh'\le5\sqrt6/64<24/125\), so \(|x-y|^2<997/1000\), even on nearest-cell ties.

## C. Double-cap rule for a strip of width ≤3/8

**Claim.** If the transverse projection has width \(\le3/8\) in some direction, six parts suffice with squared diameters \(\le1535/1536\), without an orbit-defect hypothesis.

Choose that direction as the \(v\)-axis and write \(b=(z,v)\), so \(|v-v'|\le3/8\) and \(vv'\ge-(3/8)^2/4\). Set \(a=7/32\), \(k=2a^2=49/512\), \(L=(3/8)^2/2=9/128\), \(\varepsilon=1/1536\). Use one spare colour on each cap \(z\ge a\) and \(z\le-a\); within \(|z|\le a\) use nearest contacts. In a central contact part, B bounds squared distance by \(5/6+k+L=1-\varepsilon\). For a cap pair with squared distance \(s_2\ge1-\varepsilon\), the midpoint \(m\) has \(|m|^2\ge a^2\). Thus \(D=3/4-s_2/2-2|m|^2\le475/3072\). Also \(zz'\ge a^2\), so
\[
 1-s_2\ge k-L-D^2\ge 13/512-(475/3072)^2>\varepsilon,
\]
a contradiction. The bounds hold on all closed boundaries. A doublet \((\pm e_0/2,u/8)\) for transverse unit \(u\), together with the contacts, is admissible (squared contact distances \(\le5/8+1/64+1/(2\sqrt2)<1\)). It has width zero in the perpendicular direction but squared saturated diameter at least \(17/16\).

The width condition cannot simply be removed: on the full circle over \(w=p_1/4\) of radius \(1/2\), plus contacts, any two parallel cuts leave a part of diameter 1, even with independent offsets and set-dependent frame. Take heights \(z\to0^+\) off both cuts in one fixed band, possibly exterior: a sufficiently small positive interval contains no cut, even when both cuts are zero. At each such height the two circle points share the band's spare label or their unique nearest-contact label, and their separation \(2\sqrt{1/4-z^2}\) tends to 1. For each \(T<1\), choose a pair at distance \(>T\) for each frame and cut configuration. Both points stay strictly in that band on an open parameter neighbourhood. Directions and ordered cutpoints clipped to \([-1,1]\) form a compact space, so a finite subcover gives finitely many pairs; adding the contacts gives one finite admissible obstruction to that margin. Clipping does not change band membership on the circle.

**Near-top transfer in this subclass.** Fix \(T>\sqrt{1535/1536}\), \(T<1\). Otherwise choose compact four-contact counterexamples with \(r\to3/8\) and the same width bound relative to their actual contact spans. Rotate the spans and chosen width axes to fixed ones; take a Hausdorff limit in the common ball and limits of the four contact points and weights. The chain \(2r\le1-\sum w_i^2\le3/4\) from the weighted squared-distance identity forces equal weights and all unit contact edges in the limit. The width bound is preserved, so the limit lies in this endpoint subclass. Its six parts thicken to cover the approximants, with at most twice the Hausdorff distance added to the diameters (or use any slightly larger thickening). This contradicts \(T\). This says nothing about the near-top band at larger width or the rest of the row.

## D. Adaptive guard on the nearest-contact conflict core, not on all X

**Claim.** Put \(\tau=997/1000\) and let \(E\subset X\) be the endpoints of the pairs with squared distance \(\ge\tau\) and a common nearest contact (whether or not a tie is chosen). Define
\[
 S(E)^2=\sup_{(w,b),(w',b')\in E}\bigl(|w-w'|^2+(|b|+|b'|)^2\bigr)
\]
including equal endpoints; set it to zero for empty \(E\). If \(S(E)^2\le51/50\), six parts have squared diameters \(\le\tau\). No bound on \(S(X)\) is required.

**Rule and proof.** Freeze \(X\setminus E\) at nearest contacts. Partition the plane into three 120° sectors in any frame. Only on \(E\), recycle one sector to nearest contacts and give each other sector one spare. Same-contact pairs involving a frozen point are short by definition. By B, every point of \(E\) has height \(>5/32\). Every other same-label pair shares a sector, hence \(b\cdot b'\ge-hh'/2\) and its squared distance is at most \(S(E)^2-hh'\le51/50-(5/32)^2<\tau\). This holds on sector boundaries as well. In particular one gets the invariant-input rule, but the core screen tests only points actually needing repair.

**Exact discrimination.** The 144-point obstruction passes D without rotating: shallow points on opposite axial signs within one patch have disjoint nearest lists (different signs of contact coordinate \(j\)); all other potentially same-nearest shallow pairs are short by A, including patch–contact pairs (the nearest squared distance is \(\le R^2+1/4+c^2\) since the maximum contact dot product is nonnegative). Contacts are not in the core. The core is exactly the polygon, so \(S(E)^2=1\). Yet \(S(X)^2\ge1+4c^2>51/50\) from any shallow chord, and the polygon forces transverse width \(\ge\cos(\pi/128)>3/8\) in every direction.

## E. Shifted planar cover for a thin core

**Claim.** If some two-plane \(L\) has \(\operatorname{diam}(P_{L^\perp}E)\le1/10\), six parts have squared diameters \(\le499/500\). No width or saturation bound needed. Freeze \(X\setminus E\) as in D. Cover the planar projection of \(E\) by three parts of squared diameter \(\le247/250\) using the lemma below, recycle one to nearest contacts and give the other two distinct spare labels. Core pairs in any part have squared distance \(\le247/250+1/100=499/500\). Pairs involving a frozen point are short by D's definition.

**Planar lemma (including the Jung endpoint).** Every planar set of diameter \(\le1\) has such a three-cover. Take its closure and minimum ball with squared radius \(r\le1/3\) from the contact variance identity and at most three supporting contacts. For \(r\le247/750\), three central 120° sectors give part diameter squared \(\le3r\). Otherwise there is an enclosing support triple, with positive weights and the centre in the interior of its triangle. The consecutive angular gaps belong to \((0,\pi)\) and each has cosine \(\ge1-1/(2r)>-128/247\). With \(\psi=11/500\), \(\cos(2\pi/3+\psi)\le-1/2+\psi^2/4-(43/50)(\psi-\psi^3/6)<-128/247\). Thus each gap is within \(2\psi\) of \(2\pi/3\) by their sum. Compare to a centred regular triple of radius \(1/\sqrt3\) sharing the first direction: each vertex moves by at most \(1/250+(29/50)2\psi\) (radius change \(<1/250\)). All squared distances from the set to its regular sites are then \(\le1+e\), \(e=3/50\).

Partition by nearest regular site. In three barycentric coordinates \(\lambda\), \(\delta=1/3-|x|^2\), we have \(\lambda_i\ge-\delta-e\) and \(|x-y|^2=1-F\), \(F=\delta+\eta+\lambda\cdot\mu\). For a pair with common maximum index the shifted nonnegative vectors \(\lambda+(\delta+e)\mathbf1,\mu+(\eta+e)\mathbf1\) have product at that coordinate at least one ninth the product of their sums. Hence \(F\ge1/9-4e/3-2e^2+D(1/3-2e-D/2)\). If squared distance were \(\ge247/250\), the parallelogram identity gives \(D\le(4/3-247/250)/2<1/5\); the bracket is positive and \(F>3/250\), a contradiction. This also covers ties.

**Strict gain.** Keep the contacts; over \(w=p_1/4\) put tips with transverse vectors \((3/10,\pm1/2)\) and square vertices \((\pm2/5,0),(0,\pm2/5)\). The tips are unit apart, square diameter is \(4/5\), and cross distances are \(\le\sqrt{17/50}+2/5<\sqrt\tau\). Norm and contact-distance squares are bounded by \(3/128+17/50<3/8\) and \(75/128+17/50<1\). Width is at least \(2\sqrt2/5\); \(E\) consists of the tips, so \(S(E)^2=34/25\) and C and D do not apply. Their cosine \(-8/17>-1/2\) also blocks the centred core rule at the phase with a sector bisecting the pair. But \(E\) is contained in a line, so E applies.

## F. Exact residual and next decision

**Residual outside C–E.** In \(V\oplus\Pi\) keep the original tetrahedron and add a unit regular tetrahedron of even-minus sign triples times \(1/(2\sqrt2)\) on the three axes \((e_0,f_1,f_2)\), where \((f_1,f_2)\) is orthonormal transverse. Cross distances squared are \(1/2\) for equal \(e_0\)-sign, 1 for unequal signs. Both added points of each sign have the same nearest list (the two original contacts of that sign), giving exactly the added tetrahedron as the core. Its squared saturation is \(3/2\) (opposite axial signs), and the projected square's width is at least \(1/\sqrt2\). For any two-plane, its orthogonal complement intersects the three-space of the added tetrahedron in a unit direction. The variance of the tetrahedron's projections onto that direction is \(1/8\), so its width is at least \(1/\sqrt2\) by taking mean squares about the interval midpoint. Thus E's thinness condition fails too. Number the four transverse directions \(0,\pi/2,\pi,3\pi/2\); recycle \([-\pi/12,7\pi/12]\) and dedicate the other two equal sectors. Only the nearest labels can be shared by adjacent added points there, and their nearest lists are disjoint. Reselecting contacts cannot enforce the three hypotheses: any support chooses one whole pair of each sign. Its span is the axial direction and the two chosen pair directions; the two unused pair directions are orthogonal to that span, giving the same geometry.

**Bridge and next rule.** C–E give one strict finite margin, e.g. \(T=\sqrt{3071/3072}\), directly also for compact/bounded admissible inputs satisfying their hypotheses: assign overlaps arbitrarily, and suprema/closures do not worsen the stated bounds. No unrestricted endpoint margin, full lower-row transfer, or settlement follows. For arbitrary finite \(X\), freeze \(X\setminus E\); give each core point in a dedicated sector its nearest contact **or** the sector's spare. With a fixed nearest choice and sector tie convention, same-contact far pairs forbid choosing contact twice; same-sector far pairs forbid choosing spare twice. Recycled labels are forced. Seek one orientation with satisfiable clauses uniformly at \(\tau\), or an exact all-frame obstruction to these lists. A falsifier allowing arbitrary ties must also handle critical boundary orientations, not only open phase intervals.

## Replay

`check.py` checks the rational inequalities (including the angle and width constants); all-frame coverage is the argument in A, not a sampled grid.

```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 \
  bash .scratch/memcap.sh 290 15 uv run --no-project --with numpy python -O Borsuk/agents/n5row4/check.py
```

Expected: `Exact guard, slab and core inequalities OK`. `--mutate-gap` must fail at `cross chord`.
