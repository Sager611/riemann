# Four-contact endpoint in ℝ⁸: every cutoff of the recycled regular fan fails

Review requested. One finite admissible set forces a monochromatic unit pair for every cutoff, frame, recycled cone and tie-break. No claim against unrestricted nine-colouring.

Use the notation and proved identities in `REVIEW_REQUEST.md`: regular tetrahedral contacts \(p_i\), barycentric vector \(\lambda=\mathbf1/4+\sqrt2w\), height \(h=|z|\), deficit \(\delta=3/8-|x|^2\), \(|x-y|^2=1-B-2z\cdot z'\) where \(B=\delta+\eta+\lambda\cdot\mu\ge-4\delta\eta\). In \(F_a\), points of height ≤a go to a nearest contact; above a use five dedicated cones of a regular central six-cone fan in Π and one recycled cone that also sends points to a nearest contact.

## 1. Every incident cone meets a pole's latitude

Let \(v_0,\ldots,v_5\) be the unit regular simplex sites and \(C_i\) their maximum-score cones. If a unit \(e\in C_i\), some \(j\ne i\) has \(e\cdot v_j\ge -e\cdot v_i/5\ge-1/5\). Thus the ray \(-v_j\in C_i\) has dot ≤1/5 with e. For any \(1/5<c<1\), perturb this ray toward \(v_i\) to a strict interior direction still having dot <c. The normalized segment from e to that direction stays in the strict interior except possibly at e and meets \(e\cdot u=c\). This holds for **every** incident cone, even at a multiway tie.

## 2. Barrier below the sharp threshold \(\sqrt{5/72}\)

Fix \(0<h<\sqrt{5/72}\) and choose \(1/5<c\le1/4\) sufficiently close to 1/5. Put \(t=h^2\), \(w_0^2=1/4-(1-c)t/2\). For orthogonal unit axial splits \(b_1=(1,1,-1,-1)/2\), \(b_2=(1,-1,1,-1)/2\) and transverse pole \(e\), add
\[
P_i=(w_0 b_i,h e_i),\qquad L_i=\{(-w_0 b_i,h u): |u|=1,\ e_i\cdot u=c\},\qquad e_1=e,\quad e_2=-e.
\]
Each pole is at distance 1 from its entire latitude: \(4w_0^2+2t(1-c)=1\). Latitude diameters ≤2h<1. Cross-family distances squared ≤\(2w_0^2+4t<1\). All deficits equal \(\delta=1/8-(1+c)t/2>0\), all minimum barycentric coordinates equal \(1/4-w_0/\sqrt2\). The contacts are allowed iff \(2(1/4+\delta)^2-w_0^2\ge0\). At c=1/5 this difference is \((18/25)(t-5/72)(t-5/8)>0\); it stays positive for c sufficiently close. Thus the tetrahedron and the two pole–latitude families are admissible; only the tetrahedral contacts lie on the minimum sphere.

For any frame and recycled cone, at least one pole direction is outside that closed cone (it cannot contain both antipodes). If a<h, that pole must choose a dedicated cone. By §1 **every** eligible cone contains a strict-interior unit neighbour from its latitude. A part therefore has diameter exactly 1, regardless of ties. This applies e.g. to \(a=21/128\) with \(h=1/6,c=1/4\): \(w_0^2=23/96,\ \delta=31/288\); the contact inequality holds since \((103/288)^2-23/192=673/82944>0\).

**Finite bridge at distance 1.** For any frame and recycled index, keep one pole outside that cone and one strict unit neighbour per cone incident to the pole. In an open neighbourhood the pole remains outside the recycled cone, no new maximizer at the pole appears, and all selected neighbours retain their strict labels. Compactness of O(5) times the six recycled choices gives a finite subcover. The four contacts and the finitely many selected points defeat every frame, all cutoffs a<h, and all tie-breaking. No limit in the target diameter is used.

**Defect.** With only the tetrahedron, poles and latitudes, the orbit-closure squared diameter is \(4w_0^2+4t=1+2(1+c)t\): it is realized by a pole/own-latitude pair of orbits; other family pairs have axial separation squared ≤\(2w_0^2\), and contact pairs stay admissible. The finite witness has the same defect. The rational parameters above give \(77/72>65/64\). For each fixed \(0\le a<\sqrt{5/72}\) the blocker defects approach \(1+(12/5)a^2\) from above (take \(h\downarrow a,\ c\downarrow1/5\)).

**Sharp angle limit.** If a unit chord has heights h,h′ and normalized transverse dot \(\gamma\ge1/5\), then \(2\gamma hh'=-B\le4\delta\eta\le(\delta+\eta)^2\). The parallelogram law gives \(\delta+\eta\le1/4-(h^2+h'^2+2\gamma hh')/2\). Hence \(\sqrt{2\gamma hh'}+(1+\gamma)hh'\le1/4\), forcing \(\min(h,h')\le\sqrt{5/72}\). The pole–latitude construction at boundary parameters \(c=1/5,\ h^2=5/72\) attains equality in this chord bound (not claimed as a strict all-frame obstruction at equality).

## 3. One witness excludes **all** cutoffs, even set-dependent

Use \((b_1,b_2,b_3)\) as axial coordinates, \(b_3=(1,-1,-1,1)/2\). In §2 put the poles/latitudes on **axes 2 and 3** rather than 1 and 2. Fix \(h=.257,\ c=.21\). With \(P=\sqrt2 w_0\), we have \(P^2=.44782129<.6692^2\) and \(2(1/4+\delta)=.67008071>.6692\), verifying the contact constraint. All terminating decimals here are exact rationals.

Add two full transverse orbits with axial centres \(W_L=(\ell_*,\epsilon,\epsilon)/\sqrt2\), \(W_H=(-j,k,k)/\sqrt2\) in these coordinates, and radii h and \(1/2\) respectively. Put
\[
\epsilon=.0001,\quad j=.207,\quad k=.2071,\quad \ell=.66955,\quad R=1-(h+1/2)^2=.426951,\quad
\ell_*=-j+\sqrt{2R-2(k-\epsilon)^2}.
\]
Both nearest contacts are uniquely 1 because \(\ell_*>\epsilon>0\) and k>j>0. For verification, the tetrahedral sign triples in these coordinates are (+++), (+−−), (−+−), (−−+); at \(w=(x,y,z)/\sqrt2\) the barycentric coordinate is \(1/4+\sigma\cdot(x,y,z)/2\). Here are the exact slack checks (each row must be positive):

| Check | Slack |
|---|---:|
| \(R-[(j+\epsilon)^2+2(k-\epsilon)^2]/2\) | .362656795 |
| \([(j+\ell)^2+2(k-\epsilon)^2]/2-R\) | .00006795125 |
| low contact, using \(\ell\): \(3/8-h^2-(\ell^2+2\epsilon^2)/2+1/4-\ell/2\) | .00002738875 |
| high contact: \(1/8-(j^2+2k^2)/2+1/4-(j+2k)/2\) | .00008509 |
| high orbit vs. either pole/latitude axis: \(R-(P^2+j^2+2k^2)/2-.6692 k\) | .000134125 |
| low orbit vs. either axis: \(1-4h^2-(P^2+\ell^2+2\epsilon^2)/2-.6692\epsilon\) | .28767782375 |

The first two imply \(\epsilon<\ell_*<\ell\). The low contact inequality remains valid at \(\ell_*\) (decreasing \(\ell\) increases deficit and least λ). Both deficits are positive directly from the norm bounds at \(\ell\) and at \(W_H\). Thus only the original four points are contacts. The last two check the **full-orbit** upper bounds on all cross distances from the added orbits to the two latitude families. Within each added orbit the diameter is ≤1, and between them the strongest squared distance is exactly \(|W_L-W_H|^2+(h+1/2)^2=1\), attained at opposite directions. This proves admissibility; after orbit closure the whole witness still has squared diameter \(1+2(1+c)h^2=1.15983858\) by §2.

If \(a<h\), the pole argument applies unchanged. If \(h\le a<1/2\), take a high-orbit point strictly inside the recycled cone. Its opposite-direction low-orbit partner goes to contact 1, as does the high point, so they give a unit pair. If \(a\ge1/2\), the same pair both go to contact 1 directly. For the finite bridge, at each frame/recycled choice retain that pair as well as the pole's strict neighbours from §2. High interior membership persists in an open neighbourhood. A **single** finite subcover therefore supplies an admissible set defeating every cutoff (including a=h), orientation and tie-break at exact distance 1.

## Scope and escape

This closes the entire central regular \(F_a\) family. It does not exclude the wave-1 small-defect theorem or settle the endpoint. At a≥h the obstruction even survives arbitrary pure classes if high points may only reuse their nearest contact: opposite low partners forbid colour 1 on the high sphere, leaving five classes. Five closed antipodal-free classes cannot cover \(S^4\) by Borsuk–Ulam (apply it to the four distances to the first four closed classes, using a positive constant for an empty class; neither antipode can lie there, so both lie in the fifth). For fixed margin \(T<1\), take a finite sufficiently fine net in the high sphere and its opposite low partners; thickening its five classes by \(<(1-T)/2\) would give such a closed cover. This extra scope concerns a uniform margin, not exact finite unit-pair failure for arbitrary labels.

**The witness does split into nine.** Give contacts their own labels, and each pole and latitude a nearest-contact label (the lists within a family are disjoint). Give the entire low orbit **contact 2**, not its nearest contact 1; its squared distance to contact 2 is <1 since \(\lambda_2=1/4+(\ell_*-2\epsilon)/2>0\). Split the high orbit by six regular cones using contact 1 and five new labels. Its within-cone squared diameters are ≤\((1+1/\sqrt2)/2\); it is safely separated from any same-label contact and latitude by the verified bounds, and never shares a label with the low orbit. All other same-label distances are strictly below 1 by the cross-family bounds. So the next rule must change label eligibility, not just tune this cutoff or rotate this fan. A concrete next screen is second-contact list assignment for mixed low–recycled unit conflicts.

**Second label is individually safe.** Write \(A=\lambda+\delta\mathbf1\) and \(S=1+4\delta\le5/2\). Since \(|A|^2=1-2h^2+4\delta^2\le S^2-2h^2\), the second-largest \(A_i\) is ≥\((S-\sqrt{S^2-2h^2})/3\ge2h^2/15\). For either endpoint of a same-nearest unit pair, Chapter C of the first review request gives \(2hh'\ge1/6\); since \(h'\le\sqrt{3/8}\), \(h^2\ge1/54\). Its second contact is therefore at squared distance ≤\(1-1/405\). This bounds only the point-to-contact distance; conflicts among reassigned points remain open.
