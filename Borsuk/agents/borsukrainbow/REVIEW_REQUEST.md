# Q12 — finite high-polar selector

**Status:** exact reductions/control proofs below; review requested. No whole-row eight-colouring or counterexample. [Independent radial audit](AUDIT.md).

## 1. Recover all low demands from actual top sources

Let \(H=B_R\cap H^*\) be a completed row-3 profile, with closed balls and \(H^*=\bigcap_{y\in H}B(y,1)\). Let \(h=4/9\), \(D=23/25\), \(\Gamma=\partial H\), \(S=\{y\in\Gamma:|y|\ge h\}\), \(L=\{y\in\Gamma:|y|\le h\}\), and \(U=\{y\in\Gamma:|y|\ge1-h\}\). Put \(Q=H\cap B_h\). The exact identities are
\[
 Q=B_h\cap\bigcap_{y\in U}B(y,1),\qquad L=\{x\in Q:\exists y\in U,\ |x-y|=1\}.
\]
For \(x\in B_h\), every \(y\) of norm at most \(1-h\) is automatically compatible. If \(|y|>1-h\), its radial endpoint has at least this norm and is at least as far from \(x\): \(r\mapsto |x-ru|^2\) is increasing for \(r>|x|\). This proves the first identity. A low endpoint has radius \(<R\), hence an actual unit witness in \(\Gamma\); its partner's norm is at least \(1-|x|\ge1-h\). Conversely a unit contact makes the ray extend no farther in \(H\), since at that distance the radial squared-distance function is strictly increasing. No support choices are frozen. On each unit support sphere \(|x-y|=1\), the comparisons to **every** other site \(p\) are affine in \(x\):
\[
 |x-p|^2=1+2x\cdot(y-p)+|p|^2-|y|^2.
\]
This handles tied supports by union over all \(y\in U\), not representative selection.

Given eight compact legal high cells, replace the low locus \(L\) by all of \(Q\) in the no-rainbow condition, **equivalently**. If \(x\in Q\) sees a rainbow at \(D\), then \(x\ne0\) since \(D>R\). For each witness \(p\), its distance is nondecreasing farther out on the ray of \(x\): for \(s\ge1\), \(|sx-p|^2-|x-p|^2=(s-1)((s+1)|x|^2-2x\cdot p)\ge0\), since \(|x-p|^2>|p|^2\). Thus the radial endpoint sees that same tuple. It cannot be high: its own high membership would conflict with the witness of that colour. It is therefore a low failure. The reverse implication is inclusion. Distinct witnesses are not required: a high site in multiple cells can witness multiple deletions.

## 2. BHP — Buffered High-Polar selector (smaller open implication)

For \(0<\epsilon<D/2\) let \(P\subset S\) be any finite centre-in-\(S\) \(\epsilon\)-net in real distance. Define
\[
 Q_P=B_h\cap\bigcap_{p\in P}B(p,1),\quad \tau=D-\epsilon,\quad
 \eta=\frac{h\epsilon}{1-R+\epsilon}.
\]
There is a strict whole-profile eight-cap \(<D\) **iff** some such \(P,\epsilon\) admits single tags \(c:P\to[8]\) obeying both tests:

1. **Graph:** no equal tags on \(|p-p'|\ge D-2\epsilon\).
2. **Hypergraph:** no eight-site all-distinct-tag set \(\{p_1,\ldots,p_8\}\) for which \(Q_P\cap\bigcap_j\{x:|x-p_j|\ge\tau\}\ne\varnothing\).

If a strict cover exists, **every** actual high net with sufficiently small \(\epsilon\) admits such tags. This is a high-sites-only finite problem, not a claim about arbitrary compatible sites extending as prescribed frontier sites. BHP on all actual profiles is the remaining selector; the radial compact atlas then supplies the common cap strictly below \(D\).

**Outer-polar error.** \(Q\subseteq Q_P\) and, for \(x\in Q_P\), its distance to \(Q\) is at most \(\eta\). For a site \(y\in H\) with \(|y|>1-h\), dominate its distance by its high radial endpoint, then use a net point to obtain \(|x-y|\le1+\epsilon\). All other \(y\) already satisfy the unit bound. Contract \(x\) by \(\lambda=(1-R)/(1-R+\epsilon)\): \(|\lambda x-y|\le\lambda(1+\epsilon)+(1-\lambda)R=1\). Hence \(\lambda x\in Q\) and \(|x-\lambda x|\le\eta\). No sequential convergence of tags or witness lists is used.

**Soundness.** Give each \(p\) the whole closed product factor \(S\cap B(p,\epsilon)\). Unions over a tag cover \(S\); same-tag products have distance at most the corresponding centre distance plus \(2\epsilon<D\). For every \(x\in Q_P\), test 2 means some \(j\) satisfies \(|x-p|<\tau\) for **all** tag-\(j\) centres (empty allowed). Set \(f(x)=\min_j\max(\{0\}\cup\{|x-p|:c(p)=j\})\). The maximum of \(f\) on the compact \(Q_P\) is \(<\tau\). Compact argmin pieces of \(Q\) can therefore be attached to that tag's whole product factors, with mixed distance at most \(\max_{Q_P}f+\epsilon<D\). Within \(Q\) the bound is \(2h<D\). The low frontier lies in \(Q\); the compact radial cone extension loses no more than the maximum with \(R<D\).

**Completeness.** Given a cover of \(H\) of cap \(T<D\), tag each centre by any containing cell. Test 1 holds if \(T+2\epsilon<D\). For \(x\in Q_P\), pick any label of \(\lambda x\in Q\); every centre tagged with that label has distance at most \(T+\eta\) from \(x\). Then test 2 holds if \(T+\eta+\epsilon<D\). In particular fictitious demands in \(Q_P\) cannot destroy a strict chart for small enough mesh.

**Literal hyperedge test.** In eight real variables \((x,s)\), form the bounded polytope
\[
 -h\le x_i\le h,\quad 0\le s\le h^2,\quad
 s-2x\cdot p+|p|^2\le1\ (p\in P),\quad
 s-2x\cdot p_j+|p_j|^2\ge\tau^2\ (j\in[8]).
\]
A tuple is a hyperedge iff this polytope is nonempty and the minimum and maximum of \(\Phi(x,s)=s-|x|^2\) straddle zero, weakly. Necessity is by lifting \(s=|x|^2\); sufficiency is continuity on a segment joining extrema. The minimum can be taken at a vertex by concavity, the maximum is a convex quadratic minimization of \(-\Phi\), not generally a vertex test. Nothing is gained by replacing the common \(x\) by independently chosen low points for each label. Sites with norm \(<1-h\) are redundant on the true paraboloid for the unit constraints; sites with norm \(<\tau-h\) cannot occur in hyperedges. The test is exact at both equalities, and does not invoke an outer angular cap in place of true distances.

If \(\epsilon\le1/2000\), the graph cutoff is at least \(919/1000\), so every hyperedge is graph-independent: its common \(x\in Q_P\) and all centres meet the radial audit's norm-only shadow bound \(d^2\le253/300\), even if \(x\notin H\). A seven-colouring of this finite graph suffices (leave one tag unused), but not universally: the sphere join in §4 needs at least eight at the bare cutoff by antipodality and Borsuk–Ulam; seven tags on a buffered high net are therefore impossible by the product test. Equivalently choose a reserved tag for **each** hyperedge, then solve the high graph with each site's list obtained by deleting the reserved tags of **all** incident hyperedges. Existence of those joint list choices, not just colourability on each shadow separately, is the open BHP implication.

## 3. Maximum separated low families: buffer yes, naked test no

A maximum-cardinality \(\delta\)-separated subset \(M\) of a compact low locus is a \(\delta\)-net: otherwise adjoin a site. A stronger covering-number bound or maximum rather than maximal packing does **not** remove the need for clearance. With high centre thickening \(\epsilon\), avoiding a rainbow at each member of \(M\) with cutoff \(D-\delta-\epsilon>0\) suffices, by the triangle inequality on low/high products. Conversely any strict cover supplies this test for small enough \(\delta,\epsilon\). This is distinct from using one low per connected component or freezing selected unit sources.

Exact finite subsystem, for arbitrarily small \(\delta>0\): choose a rational \(0<s\le\min(1/100,\delta/2)\). Use a contact plane normal to the construction, with the usual equilateral radius-\(1/\sqrt3\) contacts. In five transverse coordinates use diagonal metric \(1,\mu,1/12,1/12,\kappa\), where
\[
 a=11/25,\ b=14/25,\ k=-599/1650,\ \mu=1/3-k^2,\ t=1/100,\quad
 \kappa=2t-t^2-\mu s^2t^2>0.
\]
Write \(C=(1-\mu s^2)/(1+\mu s^2)\), \(V=2s/(1+\mu s^2)\). Low sites: \(x=(a,0,0,0,0)\), \(x'=(C-b,V,0,0,0)\). Their shared unit sources are \(y=(-b,0,0,0,0)\), \(y'=(-b+t,st,0,0,1)\). Indeed \(C^2+\mu V^2=1\), \(1-C=\mu sV\), and \(x'-x\) is orthogonal to \(y'-y\). Both source distances are exactly 1 at both lows. Their pair distance squared is \(2(1-C)<\delta^2\) and both norms are \(<h\).

Give seven different tags to \(v_i=(-1/2,0,(100-i^2)/(100+i^2),20i/(100+i^2),0)\), \(0\le i<7\); give the eighth to \(w=(k,1,0,0,0)\). The outer sites have norm \(R=1/\sqrt3\); sources can share a tag among the first seven and the three contacts receive distinct tags among those seven. All sites obey the real unit and radius bounds. For clarity, \(|v_i-v_j|^2\le1/3\), \(|v_i-w|^2=2/3+k<D^2\); source-to-high and source-to-source squared distances are \(<1/2\) (their axial differences are \(<1/4\), transverse contribution \(\le\mu+1/12+\kappa+\mu s^2 t^2<1/3\)). Each contact-to-transverse squared distance is \(\le2/3\). Low-to-outer squared distances at \(x\) are \(1813/1875\) to \(v_i\) and \(D^2\) to \(w\); at \(x'\) they increase by \(2(b-1/2)(1-C)\) for \(v_i\), keeping them \(<1\), and change by \(2\mu V((b+k)s-1)<0\) for \(w\). These inequalities also verify compatibility across both lows, sources and all tags.

Consequently the maximum \(\delta\)-packing \(\{x'\}\) of this *two-demand subsystem* passes the true-cutoff rainbow test while \(x\) fails. The same failure holds for a maximum packing of *unit witness pairs*: for \(0<\delta<1/10\), \(|y-y'|^2=2t>\delta^2\), while the two pairs with either fixed source are closer than \(\delta\). Thus \(\{(x',y),(x',y')\}\) is a maximum packing of the four declared live pairs in both the max and Euclidean product metrics. It tests both sources, but misses the simultaneous deletion at \(x\). Both low sites, both unit sources, and all outer sites are actual frontier sites of **every** relative completion. The permitted \(s\to0\) shows a new demand at the limit despite convergence of those sites. This refutes unbuffered replacement of an arbitrary actual low-demand subsystem by an arbitrary maximum separated subfamily; it does not say no specially chosen packing for a full completed profile can work. Nor is it an all-colour obstruction: all \(v_i,w,y,y'\) can share one tag and the contacts use three distinct tags (there is a spare tag for the lows). The examples do not freeze a frame in the universal problem.

There need not even be one representative that works for **all** tags on that fixed finite geometry. In a symmetric variant take lows \((C-b,\pm V,0,0,0)\), sites \(w_\pm=(k,\pm1,0,0,0)\), and the common sources \(y,(-b+t,0,0,0,1)\) with metric coefficient \(2Ct-t^2\) on the last coordinate. Compatibility follows from the same bounds and \(d(w_+,w_-)^2=4\mu<D^2\). The low–\(w\) squared distance is \(D^2+2(b+k)(1-C)\mp2\mu V\), smaller on the matched sign and larger on the opposite. Either \(w\) can alone carry tag eight, with the other in tag one; hence either sole representative can be made to miss the other low's rainbow. The low pair is less than \(4s\) apart. This is still a finite-subsystem barrier only, not an obstruction to an adaptive tagging.

## 4. Whole-row stress test: joined \(S^4\) requires six colours

Any strict eight-cap on all of row 3 implies a strict six-cap \(<D\) on a radius-\(1/2\) \(S^4\). Take mutually orthogonal \(e_0,e_6,W\) with \(\dim W=5\), \(R=1/\sqrt3\), and \(F=(R/2)e_0+(1/2)S(W)\). Include \(p_0=-Re_0\) and the two apices
\[
 A_\pm=R\left(-\frac7{12}e_0\pm\frac{\sqrt{95}}{12}e_6\right).
\]
All sites are outer and coexist: sphere distances \(\le1\), \(p_0\)-sphere distances exactly 1, apex–sphere squared distances \(31/36\), apex-pair \(95/108\), \(p_0\)–apex \(5/18\). Adjoin any antipodal pair on \(F\) to \(p_0\); it is a balanced equilateral contact triangle. The two apices are adjacent at \(D\) and each is adjacent to **all** of \(F\), forcing two distinct labels disjoint from every sphere label. This applies to all colour choices and survives completion. A failure of the six-cap on \(F\) would refute Q12 at its strict target, not Borsuk at diameter one.

This join is sharp in apex chromatic count for the fixed \(F\). Any site \(y=-b e_0+v e_6+u\) of norm \(\le R\) joined to all of \(F\) has \(Rb\ge\Delta+|u|\), where \(\Delta=D^2-2/3=337/1875\), by minimizing the distance over sphere directions. Hence \(b\ge\Delta/R>3/10\) and \(|u|\le1/3-\Delta=96/625<4/25\). Two such sites with the same sign of \(v\) have positive dot product, hence distance squared \(\le2/3<D^2\). They are 2-colourable. A third universal joined colour cannot be forced by an odd cycle in this apex domain. The six-colour spherical subtest itself remains open here. The regular-simplex Voronoi rule fails it: five normal-cone generators for a cell have pairwise normalized dot \(-1/5\). Sums over disjoint groups of two and three generators, normalized, have dot \(-1/\sqrt2\). On the radius-\(1/2\) sphere their distance squared is \((1+1/\sqrt2)/2>D^2\). This is a rule-only failure, not a lower bound for unrestricted spherical colourings.
