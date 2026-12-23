# Q8 at \(r=3/8\): eliminate full-circle cores before orienting returns

Review requested. These theorems do not settle the unrestricted endpoint.

**Results.** On jointly admissible coaxial conformal half-unit circles, no unit edge has a common dedicated cone at either common-axis sign, for every roll and with ties. On arcs needing only individual full-circle contact feasibility, surviving internal conflicts use actual arc endpoints only. Eliminate the continuous core by an exact compact exterior kernel with at most three conflict arrows per passage. For axial slopes \(\le1/6\) one common axis works at squared cutoff \(499/500\) with arbitrary low exterior; for slopes uniformly \(<1/6\) the same cutoff permits arbitrary compact exterior whose high transverse vectors have nonnegative pairwise products. Neither result assumes finite components, finite phase holonomy, separated returns, or a common half-ball.

## 1. Inputs and audit

Let \(V,\Pi\) be orthogonal Euclidean 3-spaces, the four centred regular unit contacts \(p_i\) in \(V\), \(R^2=3/8\), and the guard \(s=5/32\). An admissible compact \(X\subset\overline B(0,R)\) contains the contacts and has diameter one. Use the [full closed branches](../n6cov7/REVIEW_REQUEST.md#2-exact-compact-vertex-cover-reduction-no-branch-copies): \(Q\) is low or high recycled, \(E_C\) is same-nearest-contact unit pairs, \(E_D\) is common-high-dedicated-cone unit pairs. Both orders of each conflict are understood. A compact sign cover consists of compact sets \(C,D\) covering \(X\), with \(C^2\cap E_C=D^2\cap E_D=\varnothing\) and \(D\cap Q=\varnothing\); overlap is permitted. It gives exactly the same existence test as the compact vertex-cover criterion: from its selector \(S\), use a small closed tube for \(D\) and the complement of its open tube for \(C\); conversely \(D\) is a selector.

Let \(A\subset V\), \(B\subset\Pi\) be fixed 2-planes, identify each isometrically with \(\mathbb R^2\), and fix unit normals \(e,n\), respectively. A support circle is
\[
 x_i(u)=c_i+(\alpha_i O_i u,\beta_i u),\qquad
 |u|=1,\quad O_i\in O(2),\quad c_i\in\mathbb R e\oplus\mathbb R n,\quad
 \alpha_i,\beta_i\ge0,\quad\alpha_i^2+\beta_i^2=1/4 .
\]
The notation inside the pair uses \(A\oplus B\). Require a nonempty compact family of these parameters whose **complete circles** and the contacts are jointly admissible. Let \(X=P\cup H\) with \(P,H\) compact and \(P\) contained in their union. In particular actual full circles suffice. If using an arc envelope, complete-circle compatibility is an extra hypothesis; no point outside \(X\) is a pin, lender, or kernel witness.

In the [infinite-holonomy fixture](../borsukreturn/HOLONOMY.md) the three circles have this form, with axial slopes \(0,20/401,20/401\). Different centres are allowed. Their unit matchings do survive the nearest mask (unique nearest 0). The inherited negative transverse-dot bound excludes every shared fan cone, so raw holonomy there does not imply even one dedicated arrow. In the [coupled fixture](../borsukreturn/COUPLED.md) the displacement along \(a_i\) has a nonzero axial component but the displacement along \(v_i\) has zero axial component: its axial projection is rank one, not conformal. Its pinned sheet switch is not excluded by the theorem below. We use neither a finite-chart description nor the assertion that an interior matching preserves phase. The hypotheses here concern actual site geometry, not angular mask strings.

## 2. Why no unit pair in the core can share a dedicated cone

Write \(b=\beta_i\beta_j,\ p=\alpha_i\alpha_j,\ a=(\alpha_i+\alpha_j)/2,\ z=bv+pO_i^{\mathsf T}O_jv,\ k=|z|\). Orthogonality gives
\[
 |x_i(u)-x_j(v)|^2=|c_i-c_j|^2+\tfrac12-2u\cdot z .
\]
The maximum over the full first circle, with \(v\) fixed, is \(|c_i-c_j|^2+1/2+2k\le1\); for an actual unit pair it is 1. In a dedicated cone for axis \(\pm n\), the planar projections lie in the same closed \(120^\circ\) sector: the three dedicated sites have identical longitudinal scores, so their mutual comparisons are exactly planar sector comparisons. For \(k>0\), unit matching has \(u=-z/k\); a shared sector gives \(v\cdot z\le k/2\), also true for \(k=0\). Since \(|z-bv|=p\),
\[
 k^2+b^2-bk\le p^2,\qquad b^2=(1/4-\alpha_i^2)(1/4-\alpha_j^2).
 \tag{1}
\]

**Contact bound on \(k\).** Write \(h_l=p_l\cdot e\), \(L_l=\sqrt{3/8-h_l^2}\), so \(\sum_l h_l=0,\ \sum_l h_l^2=1/2\); the latter follows from \(\sum_l p_l p_l^{\mathsf T}=\tfrac12 I_V\) for a unit regular tetrahedron. Maximizing distance to contact \(l\) over the full circle gives
\[
 |c_i-h_l e|^2\le3/8+h_l^2-2\alpha_i L_l.
\]
Averaging the expanded inequalities with nonnegative weights of sum one gives \(|c_i-h_* e|^2\le3/8+h_*^2-2\alpha_i L_*\), where \(h_*,L_*\) are weighted means. If some \(|h_l|\le1/4\), use that contact; every centre is in the same-centred disk with squared radius at most \(7/16-(\sqrt5/2)\alpha_i\). Otherwise there are two positive and two negative \(h_l\) (three of one sign have sum of magnitudes \(>3/4>R\)). Let \(f,-t\) be the smallest positive and least-magnitude negative; \(f^2+t^2\le1/4\) and \(f^2,t^2\in[1/16,3/16]\). Use weights \(t/(f+t)\), \(f/(f+t)\), giving \(h_*=0\) and weighted squared height \(ft\le1/8\). The chord lower bound for \(z\mapsto\sqrt{3/8-z}\) on \([0,3/16]\) now gives \(L_*\ge R/3+\sqrt3/6>49/100\). Every centre has squared norm at most \(3/8-(49/50)\alpha_i\).

Either bound gives \(0\le\alpha_i,\alpha_j\le49/125\), so all planar projections are nonzero. Also \(|c_i-c_j|^2/2\le|c_i-h_*e|^2+|c_j-h_*e|^2\). For a unit pair this gives \(k\ge-5/8+\sqrt5\,a\) in the first case, and \(k\ge-1/2+(49/25)a\) in the second. Both imply
\[
 k\ge-5/8+(559/250)a .
 \tag{2}
\]

**Scalar contradiction.** Here decimals denote exact rationals. With \(m=.392\) and \(0\le x,y\le m,\ x+y\le2t\), \(x^2+y^2\le m^2+(2t-m)^2\): if both \(\le t\), use \(2t^2\); otherwise for the larger \(u>t\) bound by \(u^2+(2t-u)^2=2t^2+2(u-t)^2\). Also \(p\le a^2\), \(b\le1/4-a^2\) by arithmetic–geometric mean, and \(b^2-p^2=1/16-(\alpha_i^2+\alpha_j^2)/4\).

- \(a\le .33\): \(b^2-p^2\ge .006128\), \(p^2\le .33^4<3(.006128)\). But (1) implies \(p^2\ge3b^2/4\), a contradiction.
- \(.33<a\le .34\): \(b^2-p^2\ge .003348\), \(b\le.1411\), \(k\ge .11288\). Thus \(k(b-k)\le .11288(.1411-.11288)<.003348\); use \(k\ge .11288>.1411/2\). This contradicts (1).
- \(.34<a\le .392\): (2) gives \(k>(7/6)a^2\) since the difference is positive at \(.34\) and its change is \((a-.34)(559/250-(7/6)(a+.34))\ge0\). As (1) implies \(p^2\ge3k^2/4\), this contradicts \(p\le a^2\), also for \(p=0\).

Consequently \(E_D\cap P^2=\varnothing\) for **every roll of either sign of this one common axis**. There is a common positive internal dedicated gap (and positive comparison tolerance) on the whole class: the two circle parameters, contacts, axes, roll and two phases belong to a compact space, and pairwise full-circle and contact compatibility and the score comparisons are closed. A near-unit near-mask sequence would limit to the excluded unit pair. No assumption on exterior phases is involved.

**Actual arcs, without simultaneous full extensions.** Instead of requiring the complete support circles jointly admissible, require only that each complete circle is individually admissible with the contacts. Retain admissibility of the **actual** input. At an actual unit pair, if either phase is a two-sided accumulation point of its actual circle trace, the distance as a function of that phase is a sinusoid bounded by 1 along the actual trace. A nonzero derivative would violate one of the two sides; a strict local minimum would violate both. Thus it is at its full maximum about the fixed partner (also if constant), so \(|c_i-c_j|^2+1/2+2k=1\) still holds (swap the endpoints if needed). All of (1)–(2) therefore applies. In particular for any finite union of closed arcs or points on such circles, internal \(E_D\) has **both endpoints** among the finitely many actual arc endpoints or isolated sites \(K\). This removes the genuinely phase-changing interior transitions from the dedicated mask, even when globally extending the arcs would be incompatible. Full circles need no seams; each full circle point is two-sided.

This exclusion of two-sided **unit** transitions persists in a uniform neighbourhood of the circle model. Measure closeness by the supremum distance between synchronous unit-phase parametrizations of each actual Euclidean circle and a nominal conformal half-unit circle with the common \(A,B,e,n\); allow the actual plane, radius, and centre to vary. Require each actual full support feasible with the contacts. Otherwise a sequence with model error \(\downarrow0\), offending exact unit pair and common-axis frame has a convergent subsequence of both support parameters, phases and frames. At the two-sided endpoint every phase on the actual full circle has distance \(\le1\) to its partner by the sinusoid argument. This is a closed condition, even if the limiting actual phase domain loses its interior. The limiting full-circle maximum about the fixed partner is 1, and §2 contradicts the limiting dedicated comparison. This is not a uniform near-unit assertion for shrinking arc domains lacking the full-circle maximum condition.

## 3. Exact compact exterior kernel

This step only needs \(E_D\cap P^2=\varnothing\) in the chosen frame. Treat \(P,H\) as compact copies for the proof. If they overlap, all tests use the actual endpoint coordinates and pull back every intrinsic conflict to every available pair of copies. Folding the two compact sign sets by union preserves all tests and covers \(X\); any true sign cover pulls back. No independent geometric placement or tie relaxation is allowed.

Choose compact exterior sign sets \(C_H,D_H\) covering \(H\), satisfying its original same-sign conflicts and \(D_H\cap Q=\varnothing\). For \(L=C,D\), let \(N_L(U)=\{p\in P:\exists h\in U,\ (p,h)\in E_L\}\). Put
\[
 F=(Q\cap P)\cup N_D(D_H),\qquad G=N_C(C_H).
\]
These are compact by closedness and compact projection. Extension is **equivalent** to
\[
 F\cap G=\varnothing,\qquad (F\times F)\cap E_C=\varnothing. \tag{3}
\]
Necessity: every core point of \(F\) is forbidden to use \(D\), and every point of \(G\) is forbidden to use \(C\), so each is forced to the other sign. For sufficiency, a sufficiently small closed core tube of \(F\) is disjoint from \(G\) and has no internal \(E_C\) edge (compactness; take the limit of any offending sequence as the radii tend to zero). Use this tube for \(C_P\) and the complement of the open tube for \(D_P\). They cover the core, avoid the forbidden signs, and satisfy all cross conflicts jointly. Empty sets use empty tubes. This proof does not orient components one at a time.

Equivalently add exactly these closed, actual-witness constraints on \(H\) (all indicated interior sites in \(P\); \(q,q'\in Q\cap P\)):

| Witness | Constraint |
|---|---|
| \(q\,E_C\,q'\) | reject frame |
| \(h\,E_C\,q\) | forbid \(C_h\) |
| \(h\,E_D\,p\,E_C\,q\) | forbid \(D_h\) |
| \(h\,E_D\,p\,E_C\,h'\) | forbid \(D_h,C_{h'}\) together |
| \(h\,E_D\,p\,E_C\,p'\,E_D\,h'\) | forbid \(D_h,D_{h'}\) together |

This is exactly expansion of (3), including loops, coincident witnesses, and the original pin tests on \(H\). It also describes the alternating paths with no pin in the interior: a path segment entering and leaving \(P\) has at most one internal conflict arrow, so at most three arrows per passage; pins give precisely the core-only and unary rows. If \(H\) is finite, ordinary 2-SAT on its actual sites is exact, even for uncountably many core returns; there is no bound on the input circle count or exterior cardinality in (3). For infinite \(H\), use compact sign sets in (3), not finite exact-unit colourability. In particular the exterior projection does not separate shared lenders or manufacture a compact orientation from an infinite collection of merely pointwise choices.

**Arc endpoints.** If internal \(E_D\) lies in \(K^2\) for a compact actual set \(K\subset P\), use \(H'=H\cup K\) with all its true comparisons. One may take the projection of \(E_D\cap P^2\), which is compact and in the arc case contains only boundary exceptions (finite for finitely many arcs). Include \(K\cap C_{H'}\) in \(F\), and otherwise keep (3), ignoring internal dedicated conflicts on the core copy only. If a core endpoint uses \(D\), its exterior copy cannot use \(C\), so must use \(D\). The exterior check of \(E_D\cap K^2\) enforces the ignored conflicts after folding. Conversely, from a true compact selector take its tube sign sets at radii \(\rho\) on \(P\) and \(2\rho\) on \(H'\). Both tubes satisfy the original tests for sufficiently small \(\rho>0\); no core dedicated site can at the same time use exterior contact. The empty selector uses only contact. Thus the modified kernel is exact even for compact infinite boundary sets, with all endpoint identifications; the new force uses only equality of actual sites, not a phase-changing comparison. With finite algebraically presented arcs and finite algebraic exterior, the kernel constraints and the finite sign choices are first-order over the reals in the roll sine and cosine. Quantifier elimination decides the successful rolls at both common-axis signs, including every tie, without a phase atlas.

## 4. One joint frame with a strict cutoff for small slopes

Let all \(\alpha_i\le1/6\). Then \(p\le1/36,\ b\ge2/9\), and full-circle compatibility gives \(|c_i-c_j|^2\le1/2-2(b-p)\le1/9\). The longitudinal coordinates have span \(\le1/3\). Choose the sign of \(n\) with largest signed coordinate \(q_i\le1/6\): the smaller of the two maxima is at most half the span. This single sign works for every roll. In the plane \(B\), the dedicated directions \(f_j\) are \(120^\circ\) apart. A core point can recycle only if
\[
 \tfrac12\le\max_j f_j\cdot u\le\sqrt2\,q_i/\beta_i\le\tfrac12 .
\]
The minimum \(\tfrac12\) is attained at exactly the three planar sector seams. Thus all recycled core points have one of these three azimuths; any pair of them has angle at most \(120^\circ\). If both signs achieve largest signed coordinate \(1/6\), both extremes are attained. A support circle at the chosen extreme and any support circle at the opposite extreme saturate the centre-span bound: their centres differ by \(n/3\) up to sign, both slopes are \(1/6\), and their axial maps are opposite (with this centre separation, \(|bv+pO_i^{\mathsf T}O_jv|\le b-p\) for every phase \(v\), forcing \(O_i^{\mathsf T}O_j=-I\)). The opposite circle therefore fixes the entire circle at the chosen extreme. There are at most three recycled core sites, including ties, and no recycled core site if the chosen maximum is smaller. In particular none recycle at any fixed slope bound \(a_0<1/6\), since the span \(\le2a_0\) and \(\sqrt2\,a_0/\sqrt{1/4-a_0^2}<1/2\).

For any core pair with planar angle at most \(120^\circ\), \(u\cdot z\ge-b/2-p\); its distance squared is at most the fixed-partner full-circle maximum minus \(b-4p\), hence \(\le8/9\). This controls **all** dedicated traces on \(P\), as well as pairs of recycled core sites. By the [guard and contact estimates](../n6row4/REVIEW_REQUEST.md#1-two-exact-pair-inequalities), same-nearest pairs involving a low point have squared distance \(<997/1000\). For same-nearest pairs with nonnegative transverse dot the bound is \(\le5/6\) by \(F\ge1/6\) in the shifted distance identity.

- At slopes \(\le1/6\) and all \(H\) low, contact \(H\) and the recycled core, and dedicate the rest.
- At fixed slopes \(\le a_0<1/6\), contact all \(H\) and dedicate all \(P\), provided high points in \(H\) have nonnegative pairwise transverse dots. No condition on mixed \(P,H\) incidences or on the roll.

In the first rule use a small closed contact tube in \(P\) about the closed recycled trace and dedicate the closed core complement of the open tube; use an empty tube if the trace is empty. This yields compact branch parts with squared diameters \(<499/500\). The same cutoff holds with **one common positive comparison enlargement** in each class: for tolerance \(\eta\) take for contact in \(P\) the recycler comparison enlarged by \(2\eta\), and for dedication the closed core where the recycler loses to some site by at least \(2\eta\). The two domains cover \(P\), and the latter avoids the \(\eta\)-enlarged recycler. Core heights are \(\ge\sqrt2/3\); exterior uses contact only. If enlarged same-colour pairs approached the cutoff for \(\eta\downarrow0\), take limits in the bounded site and circle pair parameters and frames. Signed \(q_i\le1/6\) and all closed compatibility conditions survive, including the three seam ties. In the strict-slope class, the strict eligibility gap persists uniformly; for exterior limits either at least one is low or the transverse dot is nonnegative (pass to a subsequence with a fixed case, using the closed weak low bound). The limiting pairs are bounded by \(8/9,997/1000,5/6\) as applicable, all \(<499/500\). This contradicts failure and supplies a uniform enlargement without a bound on the number of circles or other sites.

For the general kernel (§3), a successful compact sign cover likewise has some strict cutoff and comparison enlargement: thicken its two domains slightly in the ambient space and apply the same compact limit argument to mask and unit violations. This persists in a Hausdorff neighbourhood of the input for the chosen frame; finitely many neighbourhoods give uniform thresholds on a compact passing family. No margin on a family whose limit fails (3) is inferred.

## 5. Checks and open implication

[Controls](CONTROLS.md) give an actual two-centre input with a lender unit to both full circles and a separate exact slope-limit activation. [MaskBounds.lean](MaskBounds.lean) checks the scalar dedicated exclusion and numerical leaves, not the geometric contact-to-scalar reduction. [ExteriorKernel.lean](ExteriorKernel.lean) checks compact forced-set extension and cross-trace projection; the full-list equivalence, geometric proofs, and comparison-margin argument remain paper proofs. See [replay](REPLAY.md).

**Open.** For arbitrary compact exterior, even with a conformal core, (3) can still require an unresolved compact orientation in the exterior projection; the theorem rules out unbounded internal core propagation, not unbounded exterior passages. For a general admissible set there is no automatic cylinder decomposition or joint frame with a passing kernel. A needed implication is simultaneous clearance, or actual incompatibility, of the projected mixed and dedicated constraints and unary pins in one common frame (including all ties); neither raw unit holonomy nor separate component wins decides it.
