# Q12 — adaptive radial-shadow extension

**Scope:** a reduction of the whole row-3 cap, not the cap construction. In the reduced problem only colour the high radial frontier. Extend to the low frontier iff no **one** low point sees all eight high colours at the true cutoff. Both low–low pairs and each entire low point's forbidden neighbourhood have a smaller explicit diameter. No prescribed sources, orientations, frame, or exclusion of a tied label. See [AUDIT](AUDIT.md) for the input and predecessors.

## 1. Exact radius-preserving completion

Write \(A^{*}=\{x:\forall y\in A,\ |x-y|\le1\}\). For every admissible centred \(K\), there is a compact \(H\supset K\) such that
\[
 H=B(0,R)\cap H^{*},\qquad \operatorname{diam}H=1,\qquad B(0,1-R)\subset H .
\]
Indeed Zorn under inclusion, among subsets of \(B(0,R)\) containing \(K\) with all pair distances ≤1: the union of any nonempty chain is compatible. Maximality gives the equality (adjoin any point of its right side); intersection of closed balls gives compact convex \(H\). The inner ball fits by the triangle inequality. Old contacts survive, and their positive balance forces radius \(R\) and centre 0. As \(R>1/2\), no smaller representation with one or two contacts is possible. Thus \(H\) is itself admissible. Enlarging may add conflicts, so this is a universal-row equivalence, **not** equivalence of colourability of each \(K\) and its enlargement.

For each direction \(u\in S^6\) put \(b(u)=\max\{s\ge0:su\in H\}\). Here
\[
 b(u)=\min\!\left(R,\min_{y\in H}\{u\cdot y+\sqrt{1-|y|^2+(u\cdot y)^2}\}\right).
\]
Solve the quadratic on the ray; 0 is interior, and the minimum is attained. Each non-radius endpoint \(b(u)<R\) therefore has an **actual** witness \(y\in H\) at distance 1, itself on the frontier (otherwise move \(y\) away from \(b(u)u\)). This holds for \(u\) and \(-u\) separately, including all tied witnesses. The graph \(\Gamma=\{b(u)u\}\) is exactly \(\partial H\). For fixed \(y\) the root term is \(2R\)-Lipschitz in \(u\): the square root is the norm of \((\sqrt{1-|y|^2},u\cdot y)\). Minimum preserves this bound. Thus \(b\) is continuous and \(\Gamma\) compact.

If \(C_j\subset\Gamma\) are compact cells of cap \(T\), use the full radial cones \(\{s z:0\le s\le1,\ z\in C_j\}\). They cover \(H\). For \(z,w\in C_j\), \(sz-tw\) is a convex combination of \(0,z,-w,z-w\); the diameter bound is \(\max(R,T)\), with no loss when \(T\ge R\). Conversely a compact cover of \(H\) restricts to its frontier. This is exact and handles arbitrary cap \(D>R\), not just antipodal avoidance or a one-sided radial map that might discard colours. Closure of pieces preserves their diameter; any finite cover yields a partition by breaking membership ties.

## 2. Low-shadow extension with true high sources

Fix \(t\in[919/1000,23/25]\), \(h=4/9\), and put \(L=\Gamma\cap B(0,h)\), \(S=\Gamma\cap\{|x|\ge h\}\) (both sides retain equality).
For **any** eight compact high cells \(A_j\subset S\) covering \(S\) with internal diameters \(<t\), define
\[
 f_j(x)=\max\left(\{0\}\cup\{|x-y|:y\in A_j\}\right),\qquad f(x)=\min_j f_j(x).
\]
These are 1-Lipschitz. A low point loses label \(j\) iff \(f_j(x)\ge t\), including exact ties; this is equivalent to an actual witness in the selected \(A_j\). For an empty \(A_j\) take \(f_j=0\).

A compact extension preserving the high memberships exists with diameter \(<t\) iff \(f(x)<t\) for every \(x\in L\). Necessity is by the assigned low label. For sufficiency attach \(L_j=\{x\in L:f_j(x)=f(x)\}\) to \(A_j\); these are compact, and may overlap. Every low–low pair has length ≤\(2h=8/9<t\). Every new mixed pair satisfies the cap because \(\max_L f<t\) by compactness (or omit the low term if \(L=\emptyset\)). Thus the exact resulting cap is bounded above by
\[
 \max\left(R,\ \max_j\operatorname{diam}A_j,\ 8/9,\ \max_{L} f\right)<t
\]
after radial extension. If a geometrically proved open menu \(U_j\) is required on \(L\), intersect it with \(\{f_j<t\}\) and use a compact shrinking of this finite open cover instead. Whole-row labels have no such extra restriction. This removes low labels entirely from the search: choose **all** high memberships freely but forbid a rainbow of deletions at any one low point. A high site in multiple cells may witness several deletions. It is not valid to fix a high assignment and infer a whole-instance obstruction from one rainbow.

**Uniform low-neighbour geometry.** Let \(0<|x|=a\le h\), \(u=x/a\). For \(y\in H\) with \(|x-y|\ge t\), expansion gives
\[
 t^2\le a^2+|y|^2-2a\,u\cdot y,\quad
 u\cdot y< -7/20,\quad
 |y+(7/20)u|^2\le 253/1200.
\]
The second inequality follows from \(h^2+1/3+2h(7/20)<(919/1000)^2\); the third uses \(|y|^2\le1/3\). No neighbour exists when \(x=0\). Thus the entire tuple of eight deletion witnesses is **inside one actual cap** of squared diameter at most \(253/300<(919/1000)^2\); no independence assumption on the high domains is needed. The geometric cutoff is essentially sharp for this method: for fixed \(R,t\) near the row top and \(a=|x|>0\), the cap is \(u\cdot y\le-p\), \(p=(t^2-R^2-a^2)/(2a)\). For \(0\le p\le R\), its exact diameter is \(2\sqrt{R^2-p^2}\), attained at \(y_\pm=-pu\pm\sqrt{R^2-p^2}v\) for \(u\perp v\), \(|v|=1\). It reaches \(t\) at \(a=(\sqrt3/2)t-\sqrt{R^2-t^2/4}\). At \(t=23/25,R^2=1/3\), raising \(h\) to \(9/20\) actually permits a forbidden triangle; see controls. This limits the independent-neighbour method, not adaptive eight-colouring.

**Other rows.** The same derivation uses any \(h,g>0\) with \(2h<t,\ h^2+\bar r+2hg<t^2,\ 4(\bar r-g^2)<t^2\), where \(\bar r\) bounds squared radius; the neighbour cap is centred at \(-gu\) and has squared radius \(\bar r-g^2\). For the unit-diameter row-4 problem, \(\bar r=3/8,\ h=499/1000,\ g=37/100,\ t\ge999/1000\) work. Completion there preserves the lower bound \(R>1/2\) and the given four-contact representation; it may add three-contact representations below \(R^2=1/3\), so use the at-most-four family or handle those limits from row 3. This does not assume success of any clip-to-tube transfer.

## 3. Common gap across all completed profiles

Centred completed inputs \((R,H)\) in the closed row-3 band form a compact family in the product of real radius and Hausdorff distance on nonempty compacts in \(B(0,1/\sqrt3)\). That hyperspace is compact. In a limit take convergent subsequences of the three contact points and weights; membership, balance, radius and diameter are closed. A zero weight or coincidence would force a representation by at most two points and \(R\le1/2\), impossible. Three distinct sphere points are not collinear. For the fixed-point equality the easy inclusion follows by limits. Conversely let \(x\in B(0,R)\cap H^*\) and \(0<\lambda<1\). Then \(|\lambda x|<R\) and \(|\lambda x-y|\le\lambda +(1-\lambda)/\sqrt3<1\) for \(y\in H\). For large indices, the same weak inequalities hold for all points of \(H_i\) and radius \(R_i\) by the strict margins and Hausdorff convergence. Thus \(\lambda x\in H_i\), then \(\lambda x\in H\), and \(x\in H\) as \(\lambda\uparrow1\).

Quantitative chart transfer: a certificate of cap \(T<D\) on \(H\) works on every \(H'\) at Hausdorff distance ≤\(\delta\) by thickening each nonempty compact cell by closed \(\delta\)-distance and intersecting with \(H'\). Each new diameter is ≤\(T+2\delta\); choose any closest point of \(H\) to see coverage. Empty cells stay empty. Equivalently a radial chart moves all its assigned frontier directions by at most \(\|b_H-b_{H'}\|_\infty\), so the same error bound holds with this norm. The topologies agree: \(d_H(H,H')\le\|b_H-b_{H'}\|_\infty\); if \(d_H\le\delta\), convexity and the common inner ball of radius \(q=1-1/\sqrt3\) give \(H'\subset H+\delta B(0,1)\subset (1+\delta/q)H\) and conversely. Hence \(\|b_H-b_{H'}\|_\infty\le (1/\sqrt3)\delta/q\).

Consequently **pointwise** success of §2 at \(D=23/25\) for every completed profile already gives a **common** cap \(<D\): take each successful \(T\), chart radius \((D-T)/4\), a finite subcover, and the largest resulting \(T+2\delta<D\). For explicit charts this computes a gap. The finite buffered-net criterion can certify individual high-cell candidates, but neither it nor compactness constructs the high choices. Different input instances can use entirely different charts and colours. For bounded inputs, translate and scale the compact closure (same diameter); restrict the cover and break ties.

**One-chart replay rule.** Take a centre-in-S ε-net with arbitrary tags; the reviewed whole-ball test with centre distances +2ε<t certifies the high cells. For low x it suffices that some tag has every centre at distance <t−ε (the intersection of its centre balls of radius t−ε). Thus only the high net needs tags; low coverage is a union of these polar intersections tested on the actual low frontier. Given a successful strict cover, sufficiently small ε allows tags from its original high cells and satisfies both tests using the original common gap. This is a certification rule for a chart, not a proof that every chart has suitable tags.

**Exact missing selector:** on every completed frontier, choose eight compact \(A_j\) on \(S=\{|x|\ge4/9\}\) with all intra-label distances \(<23/25\) and no rainbow in any shadow capped about \(-(7/20)u\) of a low point (test the actual far relation, not mere membership in the outer cap). Equivalently, failure of the universal row cap entails a realizable completed instance where **every** legal high cover fails to exist or exhibits such a rainbow. The controls below only defeat restricted shortcuts. No counterexample to Q12 or proof of the remaining high selector.

## 4. Exact controls and replay

See `check.ts`: rational weighted Euclidean charts (unused axes zero), true endpoint pairs and both signs; rejects a strict-vs-weak boundary mutation, antipode-only deletion, frozen high assignment and wider \(h=9/20\) independence. The finite inputs obey full pairwise admissibility, not just contact-lens fit. The rainbow probes have a true unit witness at the low point and outer-sphere high witnesses: they survive on the frontier of every relative completion, because moving the low point further along its ray breaks the unit pair. The same finite sites admit a repaired assignment. These controls do not classify any completed profile. `Bridge.lean` and `REPLAY.md` separate the kernel-checked parts from the paper geometry and open selector.
