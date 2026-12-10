# ℝ⁶ row 4: three additions cannot block the six-site chain

Fresh review requested. Fix the four regular contacts, \(R^2=3/8\), \(s=5/32\), and the circle-free six-site chain \(B=(x_0,\ldots,x_5)\) from [RR2](REVIEW_REQUEST2.md). **Every admissible extension by at most three sites has a closed full-list cover in some frame, with one subunit margin over this family.** The new case is a unit triangle of extras whose every edge has a common nearest maximizer, not necessarily the same maximizer on all three edges. The other cases use the reviewed one-hub result of RR2. All frames in the new certificate respect the original contacts and guard. This is not a result for four additions or the whole endpoint.

## 1. Geometry and exact finite certificate

For each extra \(y_i\), use its actual unit-neighbour mask \(M_i\subseteq\{0,\ldots,5\}\) on \(B\). The low-height bound makes all extras strictly high. The defect bound \(F\ge1/6\) on each edge gives \(b_i\cdot b_j\le-1/12\); as \(|b_i|,|b_j|\le R\), their directions have cosine at most \(-2/9\). We use no common label for the triangle. Two mask restrictions follow because a unit tetrahedron in the radius-\(R\) ball must have all four vertices on its boundary (mean squared norm \(3/8+|\mathrm{centroid}|^2\)), whereas every chain site is strictly inside:

- \(M_0\cap M_1\cap M_2=\varnothing\).
- No \(M_i\cap M_j\) contains two consecutive indices.

`triangle_data.py` checks the chain geometry and its strict contact labels \((0,0,1,1,2,2)\). It recomputes all 21 live masks (including zero) and the RR2 outward caps \(\bar b_J\cdot (b_i/|b_i|)\le K_J\) for nonempty subsets \(J\subseteq M_i\), with 59,814 radial nodes. It supplies rational enclosures for these mean vectors, chain projections and caps, and the original seed frames. No placement is inferred from these necessary conditions.

`triangle_cover.cpp` covers all six **closed** cube faces \(\|u\|_\infty=10\) by tiles of side 2, where \(u=10b_i/\|b_i\|_\infty\). A graph vertex is a tile and a live mask; reject it only if some subset cap is strictly violated on the whole tile. For a cap, lower-bound \(\bar b_J\cdot u\) by minimum corner products and upper-bound \(K_J|u|\) by the appropriate endpoint of the squared norm interval (lower endpoint when \(K_J<0\)); compare with signs before squaring. A geometrically possible pair passes the consecutive-index restriction and \(d<0,\ 81d^2\ge4l_1l_2\), where \(d\) is a lower dot bound and \(l_i\) lower squared norms. Two directions in the same tile have positive dot (fixed coordinate contributes 100, other coordinates never change sign in a tile); thus an actual triangle maps to three distinct vertices. These cuts retain all boundaries.

**Dedicated filter.** Rotate the sign-triple sites by the exact quaternion numerator \((a^2-|v|^2)H_j+2(v\cdot H_j)v+2a(v\times H_j)\), with common positive denominator \(a^2+|v|^2\). Generate 2,048 frames with strict dedicated winners at every chain site and all chain edges split. All score comparisons use lower bounds on linear differences over the full tile or chain enclosure, strictly positive to assert a unique winner. If a frame gives a tile pair two different dedicated winners and neither conflicts with its masked old neighbours, that pair can dedicate, and the third extra can contact on **all** its branches (no chain site contacts in that frame). Omit such an edge from the graph. Integer proposals are deterministic; their distribution is irrelevant.

**Mixed filter.** Every graph triangle with empty three-way mask intersection is checked against 1,536 further frames with strict chain winners, now allowing recycling and contact choices. Precompute, for each frame, all legal chain dedication sets \(D\subseteq\{0,\ldots,5\}\): no recycled site belongs to \(D\); each of \(01,23,45\) has an endpoint in \(D\); and consecutive members of \(D\) have different winners. These conditions are exact for the strict chain lists. For each choice of contacting extra \(i\), the other two, \(j,k\), need distinct strictly winning dedicated sites \(f_j,f_k\) on their whole tiles. Let \(W_f\) denote old indices with winner \(f\). Use the frame if a legal \(D\) satisfies
\[
 M_i\subseteq D,\qquad D\cap\big[(M_j\cap W_{f_j})\cup(M_k\cap W_{f_k})\big]=\varnothing.
\]
The first condition excludes **all** old contact collisions with the contacting extra, even if it ties all four contacts. The second excludes dedicated collisions. Both dedicated extras use their respective dedicated label at every axial tie; the contacting extra uses each branch's own contact, with no transverse strictness required. Original contacts have no unit edge to a high point sharing their nearest label by the low-height estimate. Thus the certified assignments are on the full actual lists, not a preferred representative of the ties.

The check visits 4,682 tile/mask vertices, 233,192 residual pair edges and 99,280 compatible graph triangles; the mixed filter covers every one without bisection. Pair edges are stored toward smaller indices, so each candidate triangle is tested at its largest two indices against their common earlier neighbours. Integer direction coordinates are at most 10 in magnitude, cap/direction dot products at most \(3\cdot10^7\), quaternion inputs at most 128, radial cap arithmetic inherited from RR2. The signed products and shifts in the mesh check fit 64 bits (the squared cap products are below \(10^{15}\)); no comparison depends on floating-point arithmetic. Omitting mixed recolourings makes the checker reject an unresolved tile triple; this is **not** an obstruction placement.

## 2. General active-core clearance and positive enlargement

Let \(\mathcal K\) be a compact family in the Hausdorff metric of admissible templates with the same contacts. Assume each template has a closed branch cover in some frame with every colour diameter \(<1\). For \(\epsilon,\alpha>0\), let \(P_{\epsilon,\alpha}(X)\) consist of endpoints of pairs at distance \(\ge1-\epsilon\) with some common contact score within \(\alpha\) of the maximum at **both** endpoints. There exist \(\eta,\zeta>0\) and \(T<1\) such that
\[
 P_{\epsilon,\alpha}(X)\subset N_\eta(K)\quad\text{for some }K\in\mathcal K
\]
implies a closed cover of every \(\zeta\)-enlarged branch of \(X\), at diameter \(\le T\). Here \(N_\eta\) is the closed ambient distance tube. Enlarge every score comparison by additive \(\zeta\) slack, and both height cutoffs outward by \(\zeta\), keeping the list attached to each branch. In particular \(K\) need not be contained in \(X\).

Indeed if the exact same-nearest unit endpoints \(P(X)\) lie in a template, restrict its branch cover to \(P(X)\). Thicken the resulting compact parts slightly inside their own branches, keeping every whole colour below diameter 1. On the closed complement of the resulting open neighbourhood of the core trace in each branch, use its contact label. A unit conflict touching such a complement would be a same-nearest unit pair and put its endpoint back in the core, impossible. This also gives a cover when the core is empty (contact everywhere).

For uniformity, otherwise choose \(X_m,K_m\) with \(\eta=\zeta=1/m\), failing at \(T=1-1/m\), and take Hausdorff limits \(X,K\). Every exact active pair of \(X\) is approximated by pairs of \(X_m\) satisfying both relaxed comparisons and the relaxed distance test, so \(P(X)\subset K\). Apply the preceding construction to \(X\) in a fixed frame. By closedness of branch inequalities, as \(m\to\infty\) each enlarged branch of \(X_m\) is contained in an arbitrarily small tube of the corresponding exact branch of \(X\) (empty exact branches eventually have empty enlarged domains). Otherwise a convergent sequence of violating branch points gives an exact branch point outside the tube. Thicken each compact part into this tube within its branch to transfer the cover; the whole-colour diameters increase by at most twice the tube radius. This gives a *fixed* bound \(<1\), a contradiction. For a single exact core containment, the same tube argument directly gives positive enlargement and a margin for that input, without uniformity over unrelaxed residuals.

Apply the lemma with \(\mathcal K\) all admissible templates consisting of the contacts, \(B\), and at most three extras. This family is compact (parameterize the extras by a closed subset of the radius-\(R\) ball cubed, allowing repetitions). Take \(X=K\) for the asserted uniform margin on the finite subclass. The result also covers arbitrary compact residuals with relaxed active endpoints in a sufficiently small tube of such a template. No conclusion for unrestricted active cores is claimed.

## Replay

```sh
set -o pipefail
f=Borsuk/agents/n6cov6
clang++ -std=c++20 -O2 -DNDEBUG -Wall -Wextra -Wconversion -Wshadow -Werror -pedantic "$f/triangle_cover.cpp" -o "$f/.triangle-cover"
python -B -O "$f/triangle_data.py" | "$f/.triangle-cover"
python -B -O "$f/triangle_data.py" | "$f/.triangle-cover" --mutate # must reject
python -B -O "$f/triangle_fixture.py" # actual rational triangle, failed fixed frame and repaired full lists
rm "$f/.triangle-cover"
```

The [exact fixture](MINIMAL_FAILURES.md#circle-free-triangle-fixed-frame-failure-only) demonstrates realizability of a triangle, not a universal blocker. The first unclosed finite size retaining \(B\) is now four additions. The general task remains to find an adaptive cover of an unrestricted compact active core or an exact obstruction to this selector.
