# Q9: one common pair + own-or-reserve is false, even on a convex polytope

**Fresh review requested.** In normalized K₈ coordinates, one compact residual set defeats the inherited independent-reserve subclass at **every** eligible \(T<1\), regardless of the pair \(P\). Finite sets also defeat it at any prescribed eligible \(T\). In contrast, **the same hull and every subset containing the anchors** admit the ordinary frozen patch with unrestricted active lists, uniformly at \(T^2=9999999/10^7\). No exterior swap is needed on this hull. Neither the unrestricted-active common-pair lemma nor general batches are refuted.

## Coordinates and geometry

Let \(V=\{(e_i,0):0\le i<8\}\), \(u=\mathbf1/8\), and \(d^2=\|\Delta\mu\|^2/2+(\Delta s)^2\). The neutral labels are \(N=4567\). Choose the two unordered partitions \((45,67)\) and \((46,57)\) of \(N\). Use the two low groups \(U=01,23\) on wing \(\sigma=+1\), and \(U=02,13\) on wing \(\sigma=-1\). For each group put one gate and four layers (one for each displayed block \(C\)), with \(R=U\cup C\):

\[
 L^\sigma_{U,C}=(u+(\mathbf1_R-\mathbf1_{R^c})/4,\ \sigma h),\qquad
 G^\sigma_U=(u+c(\mathbf1/4-\mathbf1_U),\ -\sigma b),
\]
\[
 c=12/37,\quad b=35/74,\quad h=\sqrt{3(1-c^2)/4-c/2}-b.
\]

The 28 sites \(B\) are these sixteen layers, four gates and eight anchors. Let \(K=\operatorname{conv}B\). The maxima of a layer are \(U\cup C\); the maxima of a gate are \(U^c\). Squaring rational comparisons gives \(1/5<h<49/200<1/4\) and \(47/100<b<1/2\).

- An anchor is at squared distance \(q+s^2+9/16-\mu_i\), \(q=\|\mu-u\|^2/2\). The maxima of this distance over anchors for layers and gates are \(15/16+h^2\) and \(11/16+c^2/2+3c/4\), respectively, both below \(999/1000\).
- Two layers have planar squared distance \((4-|R\cap R'|)/4\). The unit pairs on the same wing are precisely complementary supports. Across wings \(U\cap U'\ne\varnothing\), so the squared distance is at most \(3/4+4h^2<999/1000\).
- Two gates in the same wing have squared distance \(2c^2<999/1000\); across wings their low groups meet once, and their squared distance is \(c^2+4b^2=1\).
- Layer to gate at opposite heights: squared distance is \(1-c(2-|U'\cap R|)/2\), since \(1/4+3c^2/4+(h+b)^2+c/2=1\). Across wings of the *index* (same sign of heights), subtract \(4hb\). Thus the only layer–gate unit edges are the displayed matches \(L^\sigma_{U,C}G^\sigma_U\).

These exhaust the pairs. Nonunit squared distances are ≤999/1000; distinct sites are separated by at least 1/10 (different layer supports give planar separation ≥1/2, and for a gate–layer pair the height gap is at least \(b-h>1/10\); anchors to layers or gates have a larger height gap). Convexity gives \(\operatorname{diam}K=1\). Both orientations are eligible for the split predicates: all heights have magnitude <1/2. In either orientation the negative layer has height −h and minimum −1/8. Both split predicates require minimum ≥−1/32 below 1/4, so both fail. The whole hull lies in every \(W_\eta\) with \(0<\eta\le1/4\).

## Obstruction: strict labels, every pair, every threshold

For a prototype \(z\) and a tied maximum \(j\), the ray \(z_j(t)=(1-t)z+t v_j\) lies in \(K\) and has **unique** nearest label \(j\) at \(t>0\). It moves by ≤t. Fix \(T<1\) and choose \(0<t<\min((1-T)/3,1/100)\). Every unit prototype edge remains a \(d>T\) edge between all such ray samples.

Fix any common pair \(P\). One displayed partition \((C_0,C_1)\) has neither block equal to \(P\). In each wing, use block \(C_i\) with the \(i\)-th low group and select \(j_i\in C_i\setminus P\). Take the rays labelled \(j_i\) at both its layer and its matching gate. Each match activates its two endpoints and is initially monochromatic **outside** \(P\). To remove it with own-or-reserve lists, use reserve on at least one endpoint. The two layers in each wing are adjacent, so at least one of that wing's gates must use reserve. The chosen gates across wings are adjacent, contradiction. Extra edges and exterior changes cannot help this active-only contradiction. This refutes the independent \(R\) lemma before any paired-odd-cycle checks. The same 56-point sample (all neutral-max rays in \(B\), plus anchors) works for all \(P\) at the chosen \(T\), and its two lower-layer witnesses still have minimum <−1/32. The sample may depend on \(T\); the compact hull does not. No claim that one finite sample fails up to \(T=1\).

**No bounded exception budget.** At a fixed \(T\), take every ray with all \(t\) in the stated open interval, or with \(m\) distinct sufficiently small rational values of \(t\). These complete joins are independent of the chosen parameters; every point on the eight selected rays is active through its match. If each selected ray has even one point still labelled own or reserve, choosing one from each gives the same contradiction. Therefore some full ray must use non-own base labels: at least \(m\) departures outside the own-or-reserve policy on \(8+48m\) points, or uncountably many on the compact hull. The exterior may be recoloured arbitrarily in this lower bound. This controls active exceptions, not the count of exterior swaps.

## Repair: allow unpaired active labels to change

For any \(x,y\in K\), use convex coefficient vectors \(\alpha,\beta\) on \(B\). The identity

\[
 d(x,y)^2=\sum_{p,q}\alpha_p\beta_q d(p,q)^2-V(\alpha)-V(\beta),
 \qquad V(\alpha)=\tfrac12\sum_{p,q}\alpha_p\alpha_q d(p,q)^2
\]

implies \(V(\alpha)\ge (1-\max\alpha)/200\). Put \(\delta=10^{-7}\). For a far edge at \(T^2=1-\delta\), each endpoint is within \(200\delta\) of the site of its maximal coefficient (which exceeds \(1-200\delta\)); this follows from the variance bound and the diameter of \(B\). The site is unique by separation, independent of the representation. Its maximum-label set contains the endpoint's label: a coordinate difference changes by at most twice the Euclidean move, and the minimum gap to a nontied coordinate at a prototype is \(c\). The two sites must be unit-adjacent, since otherwise the double sum loses at least \((1-200\delta)^2/1000>\delta\).

For arbitrary \(X\subset K\) containing the anchors, compute the active patch in \(X\). Keep all exterior labels. Send each active layer endpoint to \(\min U\), send each active **positive-height** gate endpoint to reserve, and leave the other active gate labels unchanged. Every anchor edge joins different anchor sites, and complementary layers have disjoint palettes. A recoloured layer on a layer–gate edge uses \(U\), whereas its matched gate uses \(U^c\) or reserve; an exterior layer cannot clash with an unchanged label because such an edge would have activated it. Across gates at most one endpoint is reserved, and equal original labels force both endpoints active (hence the positive gate changes). This checks every far edge including those involving exterior points; isolated points need no site. At \(\eta=1/4\) the explicit inherited bound \(D_\eta^2=1-\eta/128\) plus \(\epsilon=10^{-7}\) makes this \(T\) eligible. The argument is direct for infinite subsets and compact closures.

## First fusion test and replay

The three lower two-sites 03,12,45 in the [14-point demand fixture](../q9swap/REVIEW_REQUEST2.md) project to an orthogonal-support equilateral triangle of squared edge 1/2, at height −1/2. Averaging squared distances to them gives \((s+1/2)^2+1/6+\|p-\bar p\|^2\le1\). In the aligned union, no added point can have height above \(\sqrt{5/6}-1/2<43/100\). This excludes fusing either the inherited two-wing gate core (\(b>43/100\)) or this one (\(b>47/100\)) by a permutation/reflection of the same anchors. It does not bar other demand-conflict geometries or copies containing only low sites.

`gate_hull.py` independently compares all site and ray distances in one quadratic field, tests all 28 eight-ray contradictions and every one-off-ray deletion, and checks the unrestricted frozen repair on the 56-point sample. The intact minimal fixed-pair subcores have no actual frozen-neighbour base deletions; their only restriction is the imposed own-or-reserve policy. `--mutate` changes one gate height by 1/1000 and must fail a contact check. Run from repo root with the common caps: `bash .scratch/memcap.sh 290 25 uv run --no-project --with numpy python -BO Borsuk/agents/q9swap2/gate_hull.py`.

**Open implication.** The surviving common-pair lemma must allow arbitrary *active* labels outside \(P\) subject to actual exterior deletions (or use a different batch). In the inherited exact palette test, seek one \(P\) and \(U\subset A\) such that \(G[F_P\cup U]\) is bipartite and the rest of \(A\) list-colours in the complementary palette. Hitting even all paired odd cycles cannot fix the own-or-reserve contradiction above. Full residual and dimension eight remain open.
