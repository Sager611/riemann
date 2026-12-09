# Three-contact endpoint: sharp sector cutoff; spare-palette obstruction

Exact arguments, fresh review pending. No Lean or unrestricted nine-colour claim.

Let \(R=1/\sqrt3\), \(W\oplus\Pi=\mathbb R^2\oplus\mathbb R^6\), and \(p_i=R a_i\) for unit planar vectors 120° apart. An admissible set contains the contacts, lies in \(\overline B(0,R)\), and has diameter 1; hence it lies in \(\Omega_3\). The average squared distance from any centre \(z\) to the contacts is \(R^2+|z|^2\), so the minimal ball is the stated one. A planar sector partition has disjoint interiors, one common apex, and at most as many distinct boundary rays as sectors. A point may take any incident label on a boundary; all other restrictions below apply even if ties depend on the full point.

## A. Plain centred sectors: sharp cutoff \(D_*=\sqrt3/2\)

**Upper bound.** Six centred 60° sectors give squared part diameters \(\le\min(1/3+D^2,\,1/2+2D^2/3)\), where \(D=\operatorname{diam}(\operatorname{proj}_\Pi X)\). Indeed, for a same-sector pair write \(a=|w_x|\ge c=|w_y|\), \(b=|b_x|\), \(d=|b_y|\), \(S=|x-y|^2\). Then
\[
|w_x-w_y|^2\le a^2+c^2-ac\le a^2,\qquad
S\le 2R^2-ac+2bd\le 2R^2+2Rb\le 3/2-2a^2.
\]
A pair touching a transverse norm \(\le h<R/2\) is safe, with \(S\le2/3+2Rh<1\) from the first inequality for \(S\). The last step uses \(2Rb\le 2b^2+R^2/2\) and \(b^2\le R^2-a^2\). Combine two copies of \(S\le a^2+D^2\) with the last bound. For any fixed \(D_0<D_*\) this gives one uniform strict \(T<1\) on \(D\le D_0\) (take it above the square root of the bound), directly for finite and compact inputs. The inequalities include zero projections and closed sectors. The bound transfers to smaller squared radius \(r\) by replacing \(1/3,1/2\) by \(r,3r/2\); in particular a fixed \(D_0<\sqrt{1299}/50\) gives the n=7 target \(<23/25\). At \(D=D_*\) a same-sector unit pair must have \(a=1/2,c=0,b=R/2,d=R\), with antiparallel transverse components: equality in the combined bounds forces \(a^2=1/4\) and equality in dropping \(ac\), replacing \(d\) by \(R\) and bounding transverse separation by \(b+d\).

**Sharpness, even with adaptive phase and sector widths.** For every \(D_0>D_*\), one exact 17-point admissible set with \(D\le D_0\) defeats all partitions into at most six centred planar sectors with no spares. For \(D_0=D_*\) there is one such set per \(T<1\) defeating a strict \(T\) margin.

Take rational \(0<q\le 1/4\) and set
\[
c=\frac{2q}{1+q^2},\quad \sigma=\frac{1-q^2}{1+q^2},\quad
 a=\frac{\sqrt3\,\sigma-c}{2},\quad \rho=\frac{\sigma+\sqrt3\,c}{2}.
\]
Then \(a^2+\rho^2=c^2+\sigma^2=1\), \(ac-\rho\sigma=-1/2\), and \(0<c<a\le\sqrt3/2\), since \(c\le8/17,\sigma\ge15/17\). For \(j=1,\ldots,7\) let \(u_j\) be the unit ray in \(W\) at angle \(2\arctan(j/200)\) from \(a_0\). Let \(v_j\) be its image under one isometric embedding of \(W\) into \(\Pi\). Take the contacts and
\[
x_j=R(a u_j,\rho v_j),\qquad y_j=R(c u_j,-\sigma v_j).
\]
These points have norm \(R\). The ray sines are at most \(7/100\) and cosines exceed \(3/4\). For \(i=1,2\), the negative contact products of either planar component are bounded by \(R(\sqrt3/2+21/200)/2<R/2\) in magnitude (use \(a_i=-a_0/2\pm(\sqrt3/2)a_0^\perp\)); the product with \(a_0\) is nonnegative. Thus every noncontact is strictly within unit distance of every contact. With \(g=u_j\cdot u_k=v_j\cdot v_k>1/2\), squared distances within either family are \(2(1-g)/3\); cross distances squared are \((2+g)/3\). In particular \(|x_j-y_j|=1\). The transverse diameter is exactly \(D_q=R(\rho+\sigma)\): matched pairs attain it; other cross pairs are bounded by the sum of radii; the within-family transverse distances are \(\le R\) because \(g>1/2\). Also \(D_q>D_*\) since \(3(\sigma-1)+\sqrt3 c>0\); \(D_q\to D_*\) as \(q\downarrow0\).

At least one of the seven distinct rays is not a boundary, so its pair gets the same label regardless of phase, widths or ties. If \(D_0>D_*\) choose \(q\) small enough. If \(D_0=D_*\) contract every transverse coordinate by \(D_*/D_q\); this preserves admissibility and labels and gives matched-pair square \(1-D_q^2+D_*^2\to1\). All coordinates in these witnesses are in \(\mathbb Q(\sqrt3)\) in suitable orthonormal axes. The specified triple is the only possible minimal contact triple: at radius \(R\) three supporting points must all be unit apart, by the weighted distance identity \(R^2=\sum_{i<j}\lambda_i\lambda_j|p_i-p_j|^2\le(1-\sum_i\lambda_i^2)/2\le1/3\); noncontacts have only their matched unit edge (none after contraction). Exact QA at \(q=1/100\): integer \(\mathbb Q(\sqrt3)\) arithmetic checked 17 norms, 136 distances, exactly 10 unit pairs, and \(D_q>D_*\) attained by the matched pairs.

## B. Three spares cannot repair sectors, even with an adaptive apex

**Rule barred.** Up to six planar sectors plus three shared spare labels. Every point may use any incident sector label or any spare label. This is more permissive than restricting spares to high transverse components. Both the planar sectors and all actual label choices may depend on the whole input. For every \(T<1\) one finite admissible input defeats this rule. One compact input defeats every such rule at subunit diameter.

**Local necessity.** Any full transverse sphere of radius \(s\) at one fixed \(w\) needs at least seven labels for diameter \(<2s\). Its sphere is \(S^5\): close the classes, preserving their diameters, and apply Borsuk–Ulam. In fact if six closed sets cover \(S^5\), map a point to its distances from the first five (pad by duplicating a nonempty set). Some antipodal pair has equal images. If either point is in one of those five, so is the other; otherwise both are in the sixth.

**Compact witness.** Take the contacts and \(K_0=\{(w,b):|w|\le1/4,\ |w|^2+|b|^2\le1/4\}\). The patch lies in the radius-\(1/2\) ball; its contact distances squared are \(\le7/12+R/2<1\). The only radius-\(R\) points are the three contacts. For any \(T<1\), there is a nonempty open disk of \(w\)'s near 0 with slice radius \(\sqrt{1/4-|w|^2}>T/2\). Choose \(w\) off all boundary rays and the apex; the slice can use only one sector label and three spares. Local necessity contradicts the claimed cap. In contrast, unrestricted nine-colouring works on this witness: cut the radius-\(1/2\) ball by a central regular 8-simplex fan. Its closed cones contain no nonzero antipodal pair (equalities of every score difference would force zero); hence compact cell traces have subunit diameter. Add the contacts to distinct parts, using the strict contact-to-patch bound.

**Uniform finite obstruction, explicit.** Given \(0<T<1\), take an integer \(m\ge5\), \(m>4/(1-T)\), and set \(h=m/(m^2+1)\), \(s=(m^2-1)/(2(m^2+1))\). Take the contacts and fourteen fibres at distinct \(w_j\) on the radius-\(h\) circle, e.g. \(w_j=h u_j\) using the preceding rational ray formula for \(1\le j\le14\). In each use the points \((w_j,s z/|z|)\) for integer \(0\ne z\in[-m,m]^6\). All fibres lie in \(K_0\) since \(h<1/4\) and \(h^2+s^2=1/4\). At most twelve projections lie on the six boundary rays (a ray meets the circle at most twice), and at most one more is the apex. The remaining fibre lies in a single sector interior even for a translated apex. Rounding \(m u\) for \(u\in S^5\) gives a nonzero \(z\) with \(|z/m-u|\le\sqrt6/(2m)\), so normalization gives a \(3/m\)-net. For each label take the union of closed slice balls of radius \(3s/m\) about its net points. The resulting closed sets cover the slice. If there are at most six labels, one set contains antipodes and its label has a net pair at distance \(\ge 2s(1-3/m)>1-4/m>T\) (triangle inequality). This same finite exact input works against every allowed sector choice. No claim of a fixed finite unit-distance obstruction.

**Scope and decision.** Each generic near-unit fibre needs seven eligible labels, i.e. at least three nonincident sector labels beyond its own and three spares. The same proof bars using four to six sectors with all remaining labels as spares (at most six labels on the generic fibre). It also bars exclusive whole-fibre peeling with any split of the nine labels: if contacts must stay in the sectors, there must be at least three sectors; a nonapex fibre restricted to either its incident sector labels (at most two) or the spares has at most six options. Three sectors with six shared spares and elective use of the incident label are not barred. Nor are rules that borrow enough nonincident labels. The endpoint itself remains open.

Suggested TREE: `n=8 row 3 endpoint: six W-sectors give a uniform margin on each D≤D₀<√3/2 (sharp cutoff); general inputs open.`

Suggested NOGO: `n=8 row 3: ≤6 W-sectors + three shared spares fail even with adaptive phase/apex; near-unit transverse fibres need seven local labels (finite exact witness per T<1).`
