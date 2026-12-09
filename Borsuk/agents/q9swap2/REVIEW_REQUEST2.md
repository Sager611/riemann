# Q9: the P3 certificate survives additions beyond the pool height cap

**Fresh review requested; exact replay.** Let \(Z\) be the 4,050 pole-free prototypes of the reviewed [P3 certificate](../q9swap/REVIEW_REQUEST2.md), with its same-label \(r=10^{-8}\) neighbourhood. Keep \(T^2=9999999/10^7\). If a diameter-one \(X\supseteq V\) has a decomposition into old neighbourhood points and a **nonempty** set of band additions \(748/1000\le \sigma s\le749/1000\), \(\sigma\in\{-1,1\}\), it admits the frozen patch with no exterior swaps. With no additions use the inherited \(\{1,5\}\) batch; a frozen-only claim is not made for that case (R1x item 9). If the additions instead lie in the \(r\)-tube of the corresponding axial segment, the *original* \(\{1,5\}\) table is unchanged: the new points have no far neighbours. Both claims hold directly for infinite sets. This does not address arbitrary additions or the entire pole region.

## Exact bounds for a band point

Write \(u=\mathbf1/8\), \(a_\sigma=(u,3\sigma/4)\). For a band point \(y=(u+v,s)\in W\), set \(\delta=3/4-\sigma s\in[1/1000,2/1000]\), \(g=3\delta/2-\delta^2\), \(\ell=-\min v_i\ge0\), \(q=\|v\|^2/2\). Anchor compatibility gives \(q+\ell\le g\). The nonnegative vector \(v+\ell\mathbf1\) sums to \(8\ell\). For \(z=(\mu,t)\in Z\) put \(D=d(a_\sigma,z)^2\) and let \(j\) be the initial label of \(y\). If \(\ell>0\), the weighted mean \(A=(v+\ell\mathbf1)\cdot\mu/(8\ell)\) lies between the minimum and maximum averages \(m_j,M_j\) over subsets containing \(j\): normalize the level-set decomposition of the weights, each nonempty level set containing their maximum index \(j\). For \(\ell=0\) the weighted term vanishes. Expanding the distance gives

\[
 d(y,z)^2 = D+2\sigma t\delta-g+q+\ell-8\ell A,
\]

hence the bounds

\[
 D+\delta(2\sigma t-12M_j)\ \,\le\, d(y,z)^2\ \,\le\, D+\delta(2\sigma t-12\min(0,m_j)).
\]

For the lower bound use \(q\ge0\), \(M_j\ge1/8\), \(\ell\le g\le3\delta/2\); for the upper use \(q+\ell\le g\) and \(\ell\le g\). The coarse lower bound also works with \(M_j\) replaced by \(\max\mu\). Extremize the affine bounds over the two endpoints of the \(\delta\) interval. For an actual old point \(x\) within \(r\) of \(z\), allow \(5r\) squared-distance error: both \(y,z\) are in \(W\) and thus at distance at most 2, so the change is at most \(4r+r^2<5r\).

## Certificate and rule

Fix an actual band addition \(y\in X\) and its orientation \(\sigma\). **Admit** a prototype if its coarse lower bound minus \(5r\) is ≤1. For every old point \(x\in X\), that bound at its representative \(z\) is ≤\(d(x,y)^2\le1\), so \(z\) is admitted. For admitted \(z\) of initial label \(i\), **mark** it if either:

1. \(\sigma t<0\), and the refined interval for \(j=i\), enlarged by \(5r\), can meet \((T^2,1]\) (danger); or
2. \(3\sigma t/2>\mu_i\) (strict pole cell of the completed simplex).

`pole_check.py` computes these sets in \(\mathbb Q(\sqrt6,\sqrt{21})\), using exact distance numerators and the inherited reviewed unit graph. Subset averages need only sort the other seven coordinates and test the smallest/largest prefixes with \(i\). Each orientation has 2,788 admitted prototypes, 162 danger and 521 strict-cell markers, disjoint (683 marked total). All anchors are admitted, none marked. On the admitted unit graph no two marked prototypes are adjacent, and every same-initial-label unit edge has a marked endpoint. Verification uses no SAT result or search log.

Keep every cap point's initial label; send marked old points to reserve **only if active**, and keep all other initial labels. Edges between old points map to unit edges by the inherited separation bounds. The checks exclude reserve–reserve and unchanged monochromatic edges, since the latter would activate the marked endpoint. A cap–old far edge with equal initial labels cannot have \(\sigma t\ge0\) at the representative: the actual opposite height would be at most \(r\), and projecting that endpoint to height zero preserves its nearest label and puts it in its common closed half-prism, giving distance ≤\(D_\eta+r<T\). Otherwise the old prototype is a danger marker and the edge activates it. Cap points cannot use both orientations (height gap >1); within a band they are at distance ≤\(2\sqrt{28}(3/1000)+1/1000<T\) since \(\sum v_i^2/2\le28g^2\) by the simplex of weights. All heights have magnitude ≤749/1000, so \(\eta=1/1000\) and the inherited \(D_\eta^2=1-\eta/128\), \(\epsilon=10^{-7}\), make \(T\) eligible. No finite-to-compact inference is required.

**Axial preservation.** For axial heights in the band, squared distance to each old prototype is increasing in the unsigned height (the prototype has \(\sigma t\le748/1000\)). The checker compares the two exact endpoints and verifies the whole interval is either ≤\(T^2-9r\) or strictly above \(1+9r\) for each prototype. Both endpoints can move by \(r\): the squared change is ≤\(8r+4r^2<9r\), because the prototype and axial comparators are in \(W\). Thus a compatible tube point never adds a far edge. All tube additions of one sign have diameter ≤\(1/1000+2r\); opposite signs cannot coexist. Use \(\eta=9/10000\) for eligibility with the extra height slack. Isolated additions preserve the inherited batch and can take any initial label.

**Replay:** from repo root under the common environment, `bash .scratch/memcap.sh 290 40 uv run --no-project --with numpy python -BO Borsuk/agents/q9swap2/pole_check.py`. Geometry between old prototypes uses the separately replayable `../q9swap/pool_verify.py`. `--mutate` removes one necessary danger marker and fails the cap-coverage check.
