# Q9 residual: prism reduction and an arbitrary-reserve obstruction

Proofs submitted for fresh review. The residual nine-colour implication is open.

**First test (`witness.py`).** The inherited 28-point set takes eight colours at deficit \(9/134\), or nine with nearest labels and all gates in a reserve spanning \(52/67\). Both have worst squared diameter \(219419/224450\). The forced-span argument applies only below \(9/134\); discard a mandatory width-\(3/4\) reserve under that restriction. Keeping every other label nearest and reserving just the four marked gates improves the replay bound to \(95013/112225\).

## 1. Untruncated one-sided prisms

Fix the unit regular 7-simplex \(V\) in \(\mathbb R^8\), centroid 0, hyperplane \(H\), and \(W=\bigcap_{v\in V}\overline B(v,1)\). Write points as \((p,s)\) with \(p\in H\), height \(s\). Let \(P_i\) consist of points with \(v_i\) a nearest anchor (ties included). The poles \(a_\pm=(0,\pm3/4)\) complete \(V\) to regular unit 8-simplices.

**Claim.** In \(W\cap P_i\), a pair of heights of the same sign (zero allowed) has distance at most 1, with equality only for \(\{v_i,a_+\}\) or \(\{v_i,a_-\}\). No outward bound or apex cut is needed.

**Proof.** Reflect/order so the heights satisfy \(0\le s\le t\). Put \(C=W\cap H\), and \(f(q)=\min_j(1-\|q-v_j\|^2)\), so a fibre over \(q\in C\) has \(t^2\le f(q)\). Write the second projection as \(rq\), \(0\le r\le1\), \(q\in\partial C\) on the same ray. At projection 0 take \(r=0,q=v_i\). The cones \(P_i\cap H\) have apex 0, so \(q\in P_i\). The first projection \(p\) also lies in \(C\cap P_i\). Then

\[
 d^2\le\|p-rq\|^2+f(rq)=\|p\|^2+9/16+2r\bigl(\min_j\langle q,v_j\rangle-\langle p,q\rangle\bigr).
\]

This is affine in \(r\). At 1, \(f(q)=0\), and the value is \(\|p-q\|^2<1\) by the reviewed dimension-7 simplex cell bound (`../simplex8/proof.md`, Theorem A). At 0 it is \(\|p\|^2+9/16\le1\), with equality only when \(p=v_i\): in barycentrics \(\mu\), \(\|p\|^2=(\|\mu\|^2-1/8)/2\), \(\|\mu\|^2\le1+2\min\mu\) on \(C\), and a nonnegative vector of sum 1 has squared norm 1 only at an anchor. Equality therefore forces \(r=0,t=3/4,s=0\). ∎

**Consequences.** Put \(W_\eta=W\setminus(B(a_+,\eta)\cup B(a_-,\eta))\), \(0<\eta\le1/4\). By compactness one \(D_\eta<1\) bounds the diameters of the 16 closed half-prisms on \(W_\eta\). In a same-prism pair, if one endpoint has \(|s|\le\epsilon\), project it to \(H\) (still in \(W_\eta\cap P_i\)) to obtain \(d\le D_\eta+\epsilon\). Thus only opposite wings can conflict, with a uniform central belt \(0<\epsilon<1-D_\eta\). A compact compatible set containing either pole is covered by Theorem B after adjoining \(V\); every other compact set lies in some \(W_\eta\).

### An actual-set fibre test

After adjoining \(V\), take the closed convex hull \(K\) (diameter unchanged). Assume neither pole is present. Let \(E_\pm\) be the positive/negative endpoints of same-prism unit pairs in \(K\), allowing all tied maxima. These are compact: their defining pair sets are closed once restricted to the two wings by the belt bound. If one \(E_\pm\) has diameter \(<1\), take its small closed neighbourhood as reserve and remove the corresponding open neighbourhood from every prism. The remaining closed traces contain no unit pair, yielding nine parts. If \(E_\pm\) is empty the prisms alone work.

In particular, reserve works on the positive wing if every \(x\in E_+\) has a point of \(K\) strictly below it on its vertical fibre. For a unit pair \(x,z\in E_+\), lowering the lower endpoint would increase the distance beyond 1. The negative version reverses height. Thus a compact counterexample must have a same-sign unit pair **in each** \(E_\pm\), and the endpoint closer to the plane on each such pair has a singleton fibre and a negative barycentric coordinate. Indeed it cannot move toward the plane by the preceding comparison or away from the plane by its opposite-wing unit partner; if its barycentrics were nonnegative, its projection would be in \(\operatorname{conv}V\subset K\). Quantitative variant: if every positive endpoint of a same-prism pair at distance \(>T_0>D_\eta+\epsilon\) has a companion \(\sigma>0\) directly below in \(K\), choose all those endpoints as reserve. Any two are at squared distance \(\le1-\sigma^2\) by lowering the lower one; the base classes have diameter \(\le T_0\).

## 2. Exact 16-point obstruction, even with a two-sided reserve

Here use centred **barycentric** vectors \(p=\mu-\mathbf1/8\), so \(d^2=\|p-p'\|^2/2+(s-s')^2\) and \(W\) iff \(\|p\|^2/2+s^2\le7/16+\min\mu\). Let \(S=0123\), \(A=0145\); use label pair \((i,j)=(0,6)\) for \(S\), \((4,2)\) for \(A\). For \(R=S,A\), put \(r_R=\mathbf1_R-\mathbf1_{R^c}\), \(f_R=e_i-e_j\), \(w_R=(4f_R-r_R)/3\). Define

\[
\begin{gathered}
 (\alpha,d,b)=(1408/8313,264/8313,7175/16626),\quad (\rho,\beta)=(937/938,75/3752),\quad \ell=(1-10\alpha-2d)/8,\\
 p_R=\rho r_R/4+\beta w_R,\quad M_R=(\alpha+d)(e_i+e_j-\mathbf1/4),\quad U_R=-\alpha r_R+(\alpha+d)f_R,\\
 g=3(\alpha+d)^2/4+3\alpha^2+d^2,\quad k=\rho(d-3\alpha)/2+2\beta(\alpha+d),\quad h=\sqrt{3/4-g+k}-b.
\end{gathered}
\]

Include \(V\), two layers \((\pm p_S,h),(\pm p_A,-h)\) (two points per sign), and gates \((M_S\pm U_S,-b),(M_A\pm U_A,b)\). Matching means same \(R\) and same choice of \(\pm\) on layer/gate. The unique nearest labels in each pair are \(i,j\) respectively. The next-label deficits are \(4\beta/3=25/938\) on layers and \(2d>25/938\) on gates.

**Exact geometry.** Substitution gives \(1/5<h<41/200\), \(43/100<b<11/25\), \(g<49/400\), \(k<0\), and \(-1/10<\ell<-1/32\). Each layer has \(\|p_R\|^2=1/2\), \(\min\mu=1/8-\rho/4-\beta\); \(h^2+\rho/4+\beta<5/16\) gives strict \(W\). Gates have projected squared radius \(g\), minimum \(\ell\), and \(g+b^2<7/16+\ell\). So no off-anchor point has a unit anchor edge. On each layer, the pair is unit. For opposite layers, \(r_S\cdot r_A=0\) and \(\|p_R-r_R/4\|<1/25\), so \(d^2<1/2+2/25+4h^2<1\). Same-sign layer/gate distances squared are \(\le(1/2+\sqrt g)^2+(b-h)^2<1\). Since \(p_R\cdot M_R=0\) and \(p_R\cdot U_R=k\), opposite-sign layer/gate pairs have squared distance 1 if matching, \(1+2k<1\) otherwise.

Within each gate pair \(d^2=2\|U_R\|^2=12\alpha^2+4d^2<1\). Across opposite gates, \(U_S\perp U_A\) because \(r_S\cdot r_A=f_S\cdot f_A=0\), \(r_S\cdot f_A=-2\), \(r_A\cdot f_S=2\); both are orthogonal to \(M_S-M_A\). The four cross distances squared equal \(4b^2+8\alpha^2+4\alpha d+4d^2=1\). This accounts for all 120 pairs and gives 38 unit pairs.

**Residual scope (R1 item 5).** For either orientation write \(s'\) for signed height and \(\lambda=\min_i\mu_i\). Eligibility is \(s'\ge-1/2\) on the entire set. The [first extension](../q9strad/REVIEW_REQUEST.md) requires \(\lambda\ge-1/32\) when \(s'<1/4\), and \(\lambda\ge-s'/3\) when \(s'\ge1/4\). The [tapered extension](../q9strad/REVIEW_REQUEST2.md) permits any \(\lambda\) when \(s'\ge1/4\), and otherwise requires both \(\lambda\ge-1/32\) and \((1/4-s')^2+5\max(0,-\lambda)\le9/16\). Both orientations are eligible since \(h<b<1/2\). For \(s'=s\) use the gate \((M_S+U_S,-b)\); for \(s'=-s\) use \((M_A+U_A,b)\). Each has \(s'=-b<1/4\) and \(\lambda=\ell<-1/32\), violating both predicates.

**Obstruction and exact scope.** Even with arbitrary ninth placement, each layer unit pair forces at least one endpoint to use its unique base label if the allowed deficit is \(<25/938\). Its matching gate must therefore use reserve. The two layer signs force two opposite gates into reserve, impossible. At deficit \(25/938\), colour layers \((1,7,4,2)\) and gates \((0,6,8,8)\) (8 = reserve), in the displayed order; keep anchor colours. With no displacement restriction, layers \((0,6,4,2)\) and gates \((3,3,5,5)\) give **eight** parts. The obstruction concerns labels, not nine-colourability.

**Outer-prism-safe swaps also fail.** For a point with nearest label \(i\), let \(D(x)\) be its maximal distance to its closed same-sign nearest prism in \(W\) (or \(W_\eta\)). Swapping the max coordinate with candidate label \(j\) costs \(m-\mu_j\) and preserves the one-sided margin by symmetry. The strict budget \((1-D(x))/2\) gives subunit same-side distances: the swapped pair is bounded by \(\min(D(x),D(y))\), and the two moves total less than \(1-\min(D(x),D(y))\). But it leaves only the nearest label on this witness. Let \(\gamma\) be the next-label deficit. For each point take a zero-height test with \(\mu_y=\mathbf1/8+v(\mathbf1_T-|T|\mathbf1/8)\) in its nearest prism: for a layer with high set \(R\), take \(T=R^c\cup\{i\},v=509/1000\); for a gate take \(T=R,v=1/2\). These tests belong to \(W_\eta\) by the moment inequality. For layers \(d(x,y)^2=1/4+15v^2/16+v(3\rho/4-\beta)+h^2>9/10>(1-2\gamma)^2\); for gates \(d(x,y)^2=1/4+g+b^2+(3\alpha-d)/2>39/50>(1-2\gamma)^2\). Thus \((1-D(x))/2<\gamma\) even with the apex cutoff. Actual neighbours, not a universal same-side prism budget, are needed for this repair.

## 3. Actual-neighbour patch (refuted in [wave 4](REVIEW_REQUEST2.md))

For compact \(K\subset W_\eta\) containing \(V\), \(\operatorname{diam}K\le1\), choose the least nearest label at ties. Fix the belt above. **Proposed sufficient lemma:** there exists \(T\in(D_\eta+\epsilon,1)\) such that the following lists colour every finite induced subgraph of the active set. Edges are pairs at distance \(>T\). Active vertices are endpoints of an edge with equal initial labels (necessarily between opposite wings). Freeze the complement. An active vertex may use reserve, or any base label with no edge to a frozen vertex of that label. Check **all** edges between active vertices, including same-sign borrower–borrower edges. No restriction on reserve height span.

Proof of sufficiency: compactness of the product of finite lists gives a colouring of the active set. Frozen vertices have no monochromatic edge; the lists ensure cross-to-frozen safety. All classes have diameter \(\le T\), not merely no unit pair. For fixed \(T\) a failed list extension has a finite witness: keep an unsatisfiable finite active core, one witness partner per marked vertex, and a frozen blocking neighbour for each missing base label. Deletion creates no newly active points. Both exact witnesses pass this patch near \(T=1\); in the 28-point set only four gates need reserve. This is not a proof in general.

If the lemma holds, Theorem B handles the pole cases, so every compatible compact set containing the normalized \(V\) splits. These sets form a compact Hausdorff family inside \(W\), and optimal margin is 2-Lipschitz (`../jung8/R8.md`, Lemma T); its positive minimum gives the requested uniform margin. Adjoin \(V\) and take closures for bounded inputs lacking the anchors. An exact unit-graph colouring on finite sets alone would not justify this conclusion.

**Replay:** for each of `witness.py`, `prism_block.py`, run `bash .scratch/memcap.sh 290 20 uv run --no-project --with numpy python -O Borsuk/agents/q9res/<file>` with the common environment. Both are exact and reject their `--mutate` regressions.
