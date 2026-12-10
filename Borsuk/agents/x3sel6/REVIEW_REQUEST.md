# Open3: a directed shift works with arbitrary third support

**Fresh review requested.** Let \(T=999/1000\), \(r_c=226000/679999\), and use the [reviewed closed-owner, frozen-exterior setup and inclusive loan-free cutoff](../x3sel/REVIEW_REQUEST2.md). Suppose two patch owners each have transverse support in three closed arcs of radius \(w\ge0\) about equilateral centres. Write \(d\in[0,60^\circ]\) for the distance of their phases modulo \(120^\circ\). There are pure adaptive fans passing the signed-gap test in either case:

| Squared radius | Sufficient phase gap and padding |
|---|---|
| \([329/1000,r_c]\) | \(d+4w\le54.5^\circ\) |
| \([3313/10000,r_c]\) | \(d+4w\le60^\circ\) (every phase for two exact templates) |

The third owner has arbitrary support and all three have arbitrary multiplicity. Also, across the entire loan-free band, if two owners each fit all their bearings in one half-open 120° sector, the third is unrestricted: put both first owners entirely in contact and give the third any pure fan.

## 1. Two geometric bounds

Use the notation and endpoint saturation of [the reviewed W-angle bounds](../x3sel4/REVIEW_REQUEST.md#1-notation-and-endpoint-saturation): \(L=1/4, R=\sqrt r,C=\sqrt{r-L^2}, s_x=\|x\|^2,a_x=\|u_x\|,b_x=\|b_x^{\rm vec}\|, \psi_x=\arcsin((1-r-s_x)/(2Ra_x)),\psi_*=\arcsin((1-2r)/(2RC))\). Let \(M=\arccos(1-1/(2r))\) and \(G=360^\circ-2M\). All contact gaps are in \([G,M]\). On this radius band all far angular differences exceed 75° by that review.

**Larger contact gap ⇒ angle floor.** If \(g\ge(360^\circ-M)/2=:g_*\), every far bearing angle exceeds \(\beta=84.5^\circ\) on the first band and \(\beta=88^\circ\) on the second. For a putative far pair through \(\beta\), endpoint saturation gives \(\cos\phi\le(2C^2\cos(g_*-2\psi_*)-T^2+2r)/(2L^2)\). Here \(0<g_*-2\psi_*<180^\circ\) by the reviewed \(0<G-2\psi_*\), \(g_*\ge G\), and \(g_*<180^\circ\). `shift_check.py` separates the upper bound from \(\cos\beta\) on 256 closed outward-enclosed slabs per band. It uses \(c_0=1/(2r)-1\), \(\cos g_*=-\sqrt{(1-c_0)/2}\), \(\sin g_*=\sqrt{(1+c_0)/2}\), with the inherited rational Taylor enclosure for \(\cos\beta\).

**90°/90°/150° cut.** For \(x_1,x_2\) in one owner and \(y_1,y_2\) in another, if both matched edges are far through 90°, a crossed pair cannot have bearing angle ≥150°. Name the long cross \(x_1y_2\). In the unwrapped W chart of the saturation lemma, \(e_{ij}=180^\circ-(v_j-t_i)\) has \(e_{ij}\ge g-\psi_{x_i}-\psi_{y_j}\), including for the crossed pairs (the endpoints are all moderate witnesses). A far match satisfies \(|e_{ij}|\le\delta_{ij}\), the arccosine of its W cosine lower bound. The reviewed monotonicity increases \(\delta_{11}+\psi_{y_1}\) and \(\delta_{22}+\psi_{x_2}\) when saturating the inner endpoints at \(s=r,b=L\). For each outer endpoint \((s,b)\) write

\[
D=\arccos\frac{T^2-s-r}{2\sqrt{s-b^2}C}.
\]

Dropping the nonnegative transverse cosine loss gives the relaxed \(D\). Each matched edge needs \(D+\psi_{\rm outer}+\psi_*\ge G\). Since \(e_{12}=e_{11}+e_{22}-e_{21}\), any survivors also need

\[
G-\psi_{x_1}-\psi_{y_2}\le e_{12}\le D_1+D_2-(G-2\psi_*) .
\]

For outer data \((s,b),(t,f)\), the long cross simultaneously needs \(\cos e_{12}\le (1-s-t+2bf\cos150^\circ)/(2\sqrt{s-b^2}\sqrt{t-f^2})\). `shift_check.py` separates these conditions on 11,265 closed dyadic boxes in \((r,b,r-s,f,r-t)\). All outer endpoints have \(a>.31,\sin\psi<23/25\) by the reviewed 90° endpoint envelope, hence \(b<.49\), slack <7/40. Swapping the outer scalar pairs preserves all the inequalities. Bounds use lower \(G\) and upper \(\psi_*\) at each slab's left end. The individual cap check compares \(\cos(D+\psi)\) using upper angles in [0°,180°]. For each sign of \(e_{12}\), its upper magnitude, if nonnegative, is <180°; the cosine comparison excludes that sign, and a negative bound already excludes it. The optional corner upper bound is the reviewed nonnegative-long-cosine cap; both children of every split cover the whole parent. Acceptance uses outward integer arithmetic and no sampled geometry. Neither a third far edge nor a lower bound on the short cross is assumed.

**92°/92°/148° cut on the second band.** The same proof works with a changed inner saturation. Write \(h=7/200>\sin2^\circ\), \(\epsilon=1-T^2\). For an outer endpoint \(x\), replace the match cosine bound by

\[
q^*=\frac{T^2-s_x-s_y-2h b_xR}{2a_xa_y},\qquad p_y=\frac{1-r-s_y}{2Ra_y}.
\]

For either endpoint, \(a>.29\) follows from \(d^2\le2r+2aC+2hr\), using \(C<.521\) at \(r\le1/3\). Thus \(b<1/2\), slack <.187. The surrogate \(q^*\le\cos e\) is positive; moreover

\[
2a_xa_y(q^*-p_y)=(1-r-s_y)(1-a_x/R)+(r-s_x)-\epsilon-2h b_xR>7/1000.
\]

Use \(a_x/R<.902\), \(1-r-s_y\ge1/3\), \(\epsilon<.002\), \(b_xR\le1/3\). Since \(2a_xa_y\le2/3\), every actual endpoint of such an edge has \(p<.99\), including after exchanging x and y. As \(.99<\cos3^\circ\) and unwrapped angles to the other contact are in \([0,3M/2]\subset[0,183^\circ]\), the cap still implies \(e_{ij}\ge g-\psi_{x_i}-\psi_{y_j}\) for all four pairs. The same derivative comparison as in the reviewed saturation applies to \(\arccos q^*+\arcsin p_y\): in \(s_y\) the derivative of \(\arccos q^*\) dominates that of \(-\arcsin p_y\) by \(a_x<R\), \(q^*>p_y\); in \(b_y\) the numerator of \(q^*\) is constant, so the magnitude comparison reduces to \(q^*/\sqrt{1-(q^*)^2}>p_y/\sqrt{1-p_y^2}\). The positive difference persists along the scalar changes, and \(q^*\) decreases. Thus use the same \(D\) with numerator lowered by \(2h bR\) and the same signed-deficit tests with \(\cos148^\circ\). All boxes separate (109,821); the bounds and arithmetic are otherwise as above.

## 2. Select the fans

Let \((\beta,\theta)=(84.5^\circ,90^\circ)\) or \((88^\circ,92^\circ)\) on the two bands, respectively, so \(d+4w\le\beta+\theta-120^\circ\). Call the unrestricted owner C. Of the two template owners, let B have the larger contact gap to C, which is ≥\(g_*\) since the two gaps to C sum to at least \(360^\circ-M\). Call the other A. Give A and B fans centred at their own template centres. Index the centres as \(120j\) and \(120j+d\), working in the transverse orientation toward B; all estimates concern closed slot bounds, so either half-open convention obeys them. Corresponding A–B slots are safe since \(d+2w\le60^\circ<75^\circ\).

Give C slot centres \(120j+t\), \(t=\max(0,d+60^\circ+w-\beta)\). Corresponding B–C differences are ≤\(60^\circ+|d-t|+w\le\beta\), so none are far. If \(t=0\), A–C differences are ≤\(60^\circ+w\le75^\circ\). If \(t>0\), every matched A–C far edge has positive directed difference \(\phi\in(75^\circ,\theta-2w]\): the negative side is bounded by \(60^\circ+w\), the positive by \(120^\circ+d-\beta+2w\).

If two slots conflict, order their indices consecutively, \(j,j+1\). From the earlier A anchor to the later C witness the directed angle is \(120^\circ+\phi_{j+1}+e\), \(|e|\le2w\). It is in \([240^\circ-\theta,120^\circ+\theta]\) since \(w\le15^\circ\); the minor angle is ≥\(240^\circ-\theta\). The appropriate cut excludes the two far matches. Give the sole conflicting slot contact in every owner (any slot if none), and the other two matched slots the reserves. All colours survive the frozen exterior; the loan-free cutoff precludes intra-owner clashes. The exact gap equivalence yields a passing order (gap >120°, or no forbidden bearings).

## 3. Controls, compactness, remaining gate

For nonempty support, every unlabelled partition is sampled at a ray event (each half-open event has the pre-crossing assignment). Empty support has no ray events; include its unique partition \((\varnothing,\varnothing,\varnothing)\) explicitly. The exact fixture check compares each legal disjoint cross-slot pair/order independently to third-sector assignments tested against actual lists and all far edges; simultaneous reserve exchange accounts for reversing the pair. Passing counts, ordered by third owner 0, 1, 2: original fork `28/36, 20/20, 20/20`; irregular extension `28/36, 32/32, 40/40`. The [exact 96°/96°/144° counterexample](MINIMAL_FAILURES.md) refutes a tempting unconditional extension of the cut, not the selector.

Fix the contacts, template phases, owners and exterior ties globally; adjoin contacts to every finite sample. The hypotheses restrict, and compactness gives class diameters ≤\(T<1\) without requiring a limiting fan.

**Open.** For arbitrary first supports there is no guarantee of the matched slot scaffold with one safe owner and at most one remaining conflict slot. Even for two exact templates, phases \(54.5^\circ<d\le60^\circ\) between \(329/1000\) and \(3313/10000\) remain outside these guarantees. A concrete next gate there: link the repeated-match bound for A–C to **both** contact gaps, using \(g_{AC}+g_{BC}\ge360^\circ-M\) and the actual B–C angle floor \(\beta\) in the shift. The required cut at width \(w\) has matches ≤\(120^\circ+d-\beta+2w\), long cross ≥\(120^\circ-d+\beta-4w\); the unconditional 96° shortcut is false. Unrestricted lower-band inputs and upper loans are also open.

**Replay.** From repo root, set `PYTHONPATH=Borsuk/agents/x3sel4:Borsuk/agents/x3sel5`; run `python -B -O Borsuk/agents/x3sel6/adaptive_check.py`, likewise `cut_control.py`, `shift_check.py`. `--mutate` weakens the first and last checks; `shift_check.py --mutate-wide` weakens only the second-band cut.

**Fix after review R1.** Retaining only the three supporting contacts of `cut_control.py` gives empty support for every owner. The explicit empty partition matches `fans()`; no checker, counts or selector proof changed. R1 found no gaps in §§1–2.
