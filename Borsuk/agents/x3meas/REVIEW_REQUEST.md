# Open3: exact ladder volumes and joint phase-measure compression

**For review.** At \(T=999/1000\), the geometric ladders have good measure tending to \(57599580001/259200000000\approx0.222220602\), not zero. For arbitrary finite admissible inputs, pure joint phase measure admits a bounded-size, geometry-preserving approximation. This is exact in scope on the loan-free band and gives a sufficient test on the upper band by avoiding all loan activation. Deterministic loan success itself is not hereditary, even with both halves free (exact fixture below). No unrestricted positive measure is claimed.

Use the [reviewed setup](../x3sel4/OPEN3_TABLE.md): fixed closed owners, frozen exterior, three supporting contacts, patch depth \(>1/4\), all distances \(\le1\), far if distance \(\ge T\). Write \(L=120^\circ\), \(S=\mathbb R/(3L\mathbb Z)\), and \(r_c=226000/679999\). A **pure** fan has all sectors internally independent and uses the owner's colour on its contact sector. Parametrize it by contact start \(s_i\in S\) and a sign \(\epsilon_i\) deciding which reserve follows contact. Uniform circle starts and independent fair signs give the original distribution: each original order chooses one of three contact slots and one sign, and quotienting by simultaneous reserve exchange does not change any success probability. Sectors are half-open throughout.

## 1. Exact ladder volumes

Use the reviewed [ladder geometry and far graph](../x3sel9/REVIEW_REQUEST.md#2-one-geometric-tile-needs-arbitrarily-many-points). Put \(m=2n+1\), ticks of size \(\tau\), and \(W=L/\tau=480000(n+1)\). Here use the original labelled slot starts modulo \(L\), not the contact-start chart. The A cut residues are \(1,3,\dots,2n+1\), with open bins indexed by the number \(a=0,\dots,n+1\) passed. The B residues are \(0,2,\dots,2n\), with \(b=0,\dots,n\) denoting \(b+1\) passed. Boundary events have measure zero. A widths are \(1,2,\dots,2,U\), B widths \(2,\dots,2,V\), where \(U=W-2n-1,\ V=W-2n\). Owner C is empty. The count of successful orders out of 36 per rectangle is

| B bin | \(a=0\) | \(a=1\) | \(2\le a\le n\) | \(a=n+1\) |
|---|---:|---:|---:|---:|
| \(b=0\) | 4 | 4 | 2 | 4 |
| \(1\le b<n\) | 0 | 2 | 2 | 0 |
| \(b=n\) | 8 | 2 | 2 | 8 |

To derive the table, number the three slots from 0. Odd rung \(2j+1\) has A slot 2 if \(j<a\), 0 otherwise, and B slot 0 if \(j\le b\), 1 otherwise. Even rung \(2j\) has A slot 0 if \(j\le a\), 1 otherwise, and B slot 2 if \(j\le b\), 0 otherwise. Let \(i=2\) if \(a=0\), 1 otherwise. The low guard forbids \((i,0)\), the high guard forbids \((2\text{ if }a=n+1\text{ else }0,\ 1\text{ if }b=n\text{ else }2)\), and the additional edges forbid \((i,2)\) if \(b\ge1\) and \((i,0)\) if \(b<n\). Count two ordered allowed cells in distinct rows and columns (the placements of reserves 3 and 4). In the bulk rectangle \(a=n+1,b=n\), the allowed cells, before the common cyclic slot shift, are the diagonal plus (A1,B2); six orders use two diagonal matches and two use the extra match. Thus the long contradictory tile path has no effect on these other orders.

The four contributions (low/low, low/high, high/low, high/high) give
\[
 \mu_m=\frac{8n^2+16+(4n+8)V+8U+8UV}{36W^2}.
\]

| \(m\) | Exact \(\mu_m\) |
|---:|---:|
| 3 | 307199200001/1382400000000 |
| 17 | 18662283360241/83980800000000 |
| 65 | 250903841764033/1129075200000000 |

With \(d=1/240000\), the limit is \((4-7d+4d^2)/18\); the high/high rectangle alone gives \(\mu_m\ge (2/9)(1-d)^2\) for every odd \(m\ge3\). `ladder_measure.py` checks the slot incidence formula independently from exact tick-cell memberships, including direct labelled enumeration at \(m=3\). No sampled phases.

## 2. Fibre compression for cross reserves

Fix any atomless phase distributions \(\nu_i\) on \(S\), with the phases independent. For each sign vector and owner pair \(ij\), let \(B_{ij}\subseteq S^2\) mean that two vertices of those owners form a far pair assigned the same reserve. Each edge contributes two products of half-open arcs of length \(L\) (one for each common reserve), since a bearing \(\theta\) is in slot \([s+kL,s+(k+1)L)\) exactly on \((\theta-(k+1)L,\theta-kL]\). Simultaneous exchange of reserves for the two owners leaves \(B_{ij}\) unchanged, so there are only two relevant relative signs.

**Claim.** For any positive integer \(q\), retain at most \(30q\) cross edges in total so that for every sign vector the pure cross-good probability increases by at most \(12/q\) on dropping other cross edges.

For pair \(ij\) use \(q\) cuts along axis \(i\) that split \(\nu_i\) into bins of mass \(1/q\); atomlessness gives continuous cumulative mass, and all cuts have zero mass. At a cut and one relative sign, the slice in axis \(j\) is a union of cyclic arcs \((a-L,a]\). At most five of these arcs give the exact same slice: in an irredundant representation with at least six distinct endpoints, some two consecutive endpoint gaps sum to \(\le L\) (their sums over all endpoints total \(6L\)). The middle arc is contained in the union of its two neighbours, also at equality because right endpoints are included. Keep one edge per retained arc. This takes at most \(2\cdot5q\) edges for each of the three pairs.

For fixed \(s_j\), the original and retained bad sets in axis \(i\) are nested unions of length-\(L\) arcs and agree at the cuts. A proper such union has at most two components: each contains an arc of length \(L\), and three separated components would require positive gaps in addition to their total length \(\ge3L\). (Touching half-open arcs merge.) The difference has at most four arc components, including when one union is empty or full; each component avoids the cuts and fits in a single bin. Its conditional mass is at most \(4/q\). Integrate over \(s_j\); the union of the three lost pair channels has probability at most \(12/q\), uniformly in the signs. Keeping all endpoints and taking the induced cross graph only decreases the error. This approximates measure, not exact failure: a thin surviving phase box in a subinput may disappear in the full input.

## 3. Preserve safe phase windows on the upper band

Use the [reviewed single-owner rotation bound](../xcross/REVIEW_REQUEST3.md#1-whole-row-single-owner-fan). All same-owner far edges have minor bearing angle \(>118.9^\circ\). Only those of angle \(<L\) can clash in a sector. For each owner, orient these short edges counterclockwise along the minor arc and write \(t\) for the start bearing. Split edges into the reviewed three types (one W length \(<.098\); otherwise the two directions of W angular order). In each type, start bearings form at most three clusters, each in a closed arc of width \(\le12.1^\circ\), different clusters separated by \(\ge109^\circ\). For its shortest containing arc \([l,u]\) exclude \([l-1.1^\circ,u]\) modulo \(L\): every clash would require a start in \((t+\phi-L,t]\) modulo \(L\), for edge angle \(\phi\). A singleton arc has width zero. Lift the complement \(P_i\) to \(S\); it has relative measure at least \(1-9(13.2/120)=1/100\). On \(r\le r_c\) there are no short edges and \(P_i=S\). These complements are conservative, not asserted to be the entire safe set.

In each nonempty cluster retain the endpoints of a short edge at each extreme start bearing. There are at most \(3\cdot3\cdot3\cdot2\cdot2=108\) patch vertices needed. The type of a retained edge is unchanged. Induced deletion can neither merge two old clusters nor split a retained cluster: inside it distances of start bearings are \(\le12.1^\circ\); across clusters they are \(\ge109^\circ\). The same extremes and unique short arcs remain. Thus all three \(P_i\) are preserved **exactly**. At most three supporting contacts and two endpoints of an original diameter pair may also be retained, preserving the radius and diameter. The pure selector uses only own and reserve colours, which survive the original exterior by the reviewed setup; changes to other actual-list entries under deletion do not matter.

Define \(g(X)\) to be the pure good probability **conditional on** \(s_i\in P_i\) for all i. Apply §2 with normalized Lebesgue on these complements, adding the retained envelope vertices. The resulting admissible subinput \(Y\) satisfies
\[
 |Y|\le60q+113,\quad P_i(Y)=P_i(X),\qquad g(X)\le g(Y)\le g(X)+12/q.
\]
On the loan-free band the size bound is \(60q+5\), and \(g\) is exactly the requested good measure there. Thus a uniform positive bound there is equivalent to finding some \(q\) and \(\xi>0\) such that each admissible input of size \(\le60q+5\) has \(g\ge12/q+\xi\). Necessity: given a uniform positive bound, choose \(q\) large enough. Sufficiency: use the subinput inequality. Over the full row the analogous finite test with \(60q+113\) is **sufficient** for true loan-allowed good measure at least \(10^{-6}\xi\): on the safe product the good pure fans use no loans, and that product has measure at least \(10^{-6}\). Necessity above \(r_c\) is not claimed.

## 4. Limits of deletion and the missing lemma

The exact [four/five-patch control](MINIMAL_FAILURES.md#adding-one-point-can-rescue-fixed-loan-fans) proves that success with free halves can be lost by induced deletion on a positive-volume set of fixed labelled phases. Thus the nested-event step in §2 cannot simply be applied to the full upper-loan rule. Also, the lower bounds on \(|P_i|/(3L)\) alone cannot certify cross-good probability for arbitrary windows of that size [control](MINIMAL_FAILURES.md#local-window-sizes-alone-do-not-control-cross-compatibility).

**Missing:** for one fixed \(q>12\), prove a uniform \(g>12/q\) on the corresponding bounded-size geometric class (with the *actual* envelopes), or control loan successes outside the pure windows jointly. Mere nonemptiness on that class, counts of passing orders, or a first-moment sum over chords do not give this gap. No computational size expansion is proposed. [Two-bearing subcase and threshold-slack alternative](REVIEW_REQUEST2.md).

If either uniform test delivers a proper finite colouring at \(T\) on the full remaining band, adjoin the supporting contacts to each finite sample with global fixed owners and frozen exterior, and apply colouring compactness; class diameters are \(\le T<1\). This transfers colourings, not a limiting fan. The barriers concern finite inputs already compact, not Borsuk partitions in general.
