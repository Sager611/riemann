# Q9: the five-edge fork is excluded at the uniform gate-hull cutoff

**Fresh review requested.** At \(T^2=1-10^{-7}\) every compatible extension of the retained gate hull by **at most two points**, including mutually far additions on the same wing, admits a frozen repair. In fact the two low labels of any one far layer have all their opposite-wing borrowers in a ball of squared radius \(6/25\). This excludes the fork already at squared cutoffs ≥\(999/1000\), without either of its gate-edge lower bounds. The implication to arbitrary additions does not follow: a 36-site example below defeats both fixed-wing recipes even though its full frozen patch succeeds.

## 1. A common ball for the two low labels

Keep the [28 sites](REVIEW_REQUEST.md) with \(c=12/37\), \(b=35/74\), \(24/100<h<241/1000\). Reflect to a positive layer \(L=L^+_{U,C}\), \(R=U\cup C\). Consider any compatible point \(y=(\mu,-t)\), \(t\ge0\), with a maximum at some \(j\in U\) and \(d(y,L)^2>999/1000\). Use uncentred \(Q=\sum\mu_i^2/2+t^2\), \(M_R=\sum_{i\in R}\mu_i\), \(m=\max\mu\), \(\ell=\min\mu\). Anchor compatibility gives \(Q\le1/2+\ell\). Two elementary constraints are
\[
 M_R<2Q-1+t,\qquad 2Q-2t^2\le m(1-8\ell)+\ell.
\]
For the first, expand \(d(y,L)^2=Q+7/16+h^2-M_R/2+2ht\), using \(7/16+h^2+1/2<999/1000\) and \(4h<1\). For the second, sum \((m-\mu_i)(\mu_i-\ell)\ge0\).

Let \(p\) have height \(-7/20\), coordinates zero on \(R\) and \(1/4\) off it. Its squared distance to \(y\) is \(Q-1/400+M_R/4-7t/10 < 3Q/2-101/400-9t/20\). If \(d(y,p)^2\ge6/25\), then \(Q\ge a+3t/10\), \(\ell\ge-r+3t/10\), where \(a=197/600\), \(r=103/600\).

**Height cut.** One positive gate has its low pair \(U'\) containing \(j\) (the two positive gates partition the four low labels). Its compatibility upper bound gives
\[
 1\ge Q+k+c\!\sum_{i\in U'}\mu_i+2bt\ge Q+k+c(m+\ell)+2bt,
 \qquad k=3/16+c^2/2-c/4.
\]
If \(t\ge2/5\), then \(Q\ge269/600\), \(m+\ell\ge1/8-31/600=11/150\); the resulting right side exceeds 1. For \(7/20\le t<2/5\), \(Q\ge13/30\), \(\ell\ge-1/15\). The moment bound gives \(2Q-2t^2\le (23/15)m\) (for \(\ell\ge0\) the upper bound is at most \(m\)). Thus \(m\ge41/115\), \(m+\ell\ge20/69\), again making the gate bound exceed 1. Therefore \(t<7/20\).

**Moment contradiction.** Since \(M_R\ge m+3\ell\), the layer and anchor bounds imply \(m<t-\ell\). The moment bound now gives \(2Q\le t+2t^2-8t\ell+8\ell^2\). If \(\ell\ge0\), \(t>2\ell\) makes the last two terms nonpositive. If \(\ell<0\), use \(-\ell\le r-3t/10\). In either case subtracting \(2a+3t/5\) on the right yields the necessary inequality
\[
 0\le 8r^2-2a+(2/5+16r/5)t+(8/25)t^2.
\]
This is increasing on \([0,7/20]\) and strictly negative at \(7/20\). Both gate inequalities and the endpoint check are rational and replayed by `fork_check.py`. Hence every such \(y\) has \(d(y,p)^2<6/25\), and two such points have squared distance <\(24/25\).

## 2. Consequences and exact scope

An active old layer endpoint in any retained-hull extension has a dominant prototype \(L\) by [RR4 §1](REVIEW_REQUEST4.md#1-an-old-far-edge-has-a-far-representative-at-the-same-cutoff). An added point using its initial label in \(U\) and far to that endpoint must be opposite-wing by the half-prism bound, and far to \(L\) at the **same** cutoff. Thus the entire set of additions that can delete either low label at one layer is independent, even if both labels are actually deleted. In particular the common layer's two additions in the five-edge fork cannot be far from each other. RR4 §3 now gives the frozen repair for **all** extensions with at most two added points. This holds also with an infinite old subset of the hull; the cap is direct, not a finite-to-compact limiting claim. Other, lower cutoffs are not needed for the uniform assertion.

**What does not transfer.** Independence for the deletion set of *one layer* does not imply a single independent reserve for arbitrary additions. The exact counterexample to the broader fixed-wing recipe below has far active pairs in both wings, although no addition can delete either low label of any old layer. It is not a batch obstruction or even a failure of unrestricted active relabelling with frozen exterior. A missing condition for the RR4 approach is a global choice of reserve and low-label releases across multiple layers, or a new palette rule for additions; the five-edge fork alone is no longer a candidate obstruction.

## 3. Scope test: genuine outside additions, no batch obstruction

Put \(\rho=10^{-9}\). On each wing use two complementary old layers: \((U,C)=(01,45),(23,67)\) on the positive wing and \((02,45),(13,67)\) on the negative. For each such \(L^\sigma_{U,C}\) let \(j=\min C\), and add
\[
 y=(1-\rho)L^\sigma_{U,C}+\rho v_j-\sigma\rho e_s ,
\]
where \(e_s\) is the unit height vector. Keep the 28 prototypes and the four strict rays \((1-\rho)G^\sigma_U+\rho v_j\) at the matching gates as old points. The addition has label \(j\) and is **outside** \(K\): on its support \(R\) only \(L\) attains \(\mu(R)=3/2\), all other sites give ≤1, and the new sum is \(3/2-\rho/2\). Any hull representation could lose at most \(\rho(h+b)\) in oriented height, but this loses \(\rho(h+1)\).

`fork_check.py` compares every distance in the exact field of R1, verifies compatibility and distinctness, and checks that far edges are precisely the unit edges of the parents. In its 36-site graph there are 98 far edges. Each added point is active via its equal-label gate ray; on each wing the additions are far from one another. The actual frozen deletions at the four additions, in displayed order, are \(\{2\},\{0\},\{1\},\{0\}\). Reserving all active additions of either wing fails. Even with optional reserve on that wing, its two additions cannot keep their own labels if the opposite gates are kept nearest. Deleting any one addition and recomputing activity makes the corresponding fixed-wing rule work. Giving the new active layers their low-group minima instead repairs with the exterior frozen, in either orientation. Hence the empty batch certifies existence for every common pair and all permitted batch regimes; an unrestricted eight-colouring assigns all gates and gate rays distinct wing colours 4 and 5, all layers (including the additions) their low-group minima, and pins the anchors.

This scope distinction persists with the **full compact hull** retained: compatibility of each addition with the sites implies compatibility with \(K\); the four activity witnesses and the far pairs remain. The arbitrary-active repair also extends. More generally for compatible \(X\) within \(10^{-8}\) of \(K\), approximate each far endpoint by a hull point. A far edge then maps to hull points with squared distance >\(1-1.4\cdot10^{-7}\) (both endpoints move by at most \(10^{-8}\)). The R1 variance argument localizes each within \(200(1.4\cdot10^{-7})\) of a unique site and maps the edge to a unit edge. Including the approximation error, max-label membership still follows from the site gap \(c\). The R1 layer-loan/gate-reserve proof using **actual activity** now applies to \(X\); no same-label restriction on the approximation. For eligibility when retaining \(B\) use RR4's \(W_{1/5}\) argument.

**Replay:** common environment, `bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -BO Borsuk/agents/q9swap2/fork_check.py`. `--mutate` drops one same-label gate ray and must reject the missing activation. The general unrestricted-active batch problem remains open.
