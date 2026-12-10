# Open3: complete the three-per-owner selector

**Fresh review requested.** The two remaining soft–hard gates of [RR4 §5](REVIEW_REQUEST4.md) close. Together with the reviewed cases, this gives a pure selector at \(T=999/1000\) for every admissible three-contact input with at most three patch vertices per owner, on the closed squared-radius row \([1521/5000,1/3]\). Owners and frozen exterior labels, including ties, are fixed before selection; sectors are half-open. No unrestricted multiplicity or upper-loan claim.

## 1. Exact gate controls before exclusions

Use `soft_gates.py` and the three contacts, exact orthogonal coordinates and constants \(R,L_0,X,Y,q\) of RR4 §1. Take hard owner A in patch index order as

\[
 (X,Y;L_0,0),\quad (X,Y;0,L_0),\quad (377/1000,Y;-L_0,-L_0).
\]

Each B point has W coordinate \((0,-1/100)\); its three transverse rays are the 120° rotations of \((L_0,0)\) in the distinct-leaf control and of \((127/1000,-4(127/1000)/3)\) in the co-bearing control. Take pole \(x=(-X,Y;L_0,q)\). Leaf W coordinates are \((-1/100,0),(-2/100,0)\). Distinct leaf rays: \((-L_0,-q\pm1/1000)\); co-bearing rays: \((-1/10,-29/100)\) and its \(21/20\) multiple. The latter bearing is in \((270^\circ,285^\circ)\), has unique nearest \(B_0\), and its angle to \(B_2\) is less than 90°.

Each placement has 12 distinct points, \(r=4761/15625\), strict owners and 66 exact distance checks (including all crosses). The complete far patch graph is `06 16 26`; the only exterior deletions are colour 2 at indices 0 and 1, and colour 0 at index 6. Thus \(x\) is genuinely risky to its unique nearest A ray and \(H(\{x\})=\varnothing\), while \(H(\{y_1,y_2\})=A\times B\). Every fan reserving \(x\) fails; contacting it and sharing the leaves works, e.g. `(0,3,4,1,3,4,2,3,3)`. For each of the six ordered first pairs, distinct leaves give 13,824 successes out of 41,472 angular-event/order/half menus (144 distinct successful label tuples); co-bearing leaves give 9,216 out of 27,648 (72 tuples). Events are vertex bearings minus multiples of 60°, deduplicated by oriented bearing. The co-bearing control has 6, 6 and 12 distinct starts per owner. Weak left/strict right determinant tests handle boundary ties. These controls reach the empty-pole premise separately, not simultaneous failure of the alternatives.

## 2. Finite geometric cuts: a turn of positive size

Keep RR1's \(R=\sqrt r,\ L=1/4,\ C=\sqrt{r-L^2},\ \psi_*\) and signed deficits. In this section a near far edge exists somewhere, so \(r<161/500\) by reviewed RR4 §2. Let \(y\) have a far edge of transverse angle \(\le\beta\le90^\circ\) to a vertex of owner B. We test a far edge \(yz\) of angle \(\le\gamma\) to a vertex of the other owner A, where \(z\) itself has some cross-owner far edge of angle \(\le\alpha\le90^\circ\). The three incidences may reuse vertices wherever their owner/angle conditions allow.

Unwrap from the contact of \(y\) towards B. For the first edge the B endpoint's W bearing is at most \(90+\psi_B\), where \(\psi_B\) refers to that endpoint, and a far edge requires W difference at least \(180-\delta\). Hence \(y\) turns away from B, towards A, by at least

\[
 t_0=90^\circ-\psi_* - \delta^*_\beta,
 \qquad \cos\delta^*_\beta=\frac{T^2-2r+2L^2\cos\beta}{2C^2}.
\]

Indeed saturate the B endpoint in \(\psi_B+\delta\) by RR1 §1, then saturate \(y\) in \(\delta\) (its cosine decreases with norm and increases with depth). An out-of-range cosine \(>1\) excludes the premise. The checker uses this cut only where a positive lower bound on \(t_0\) is verified.

Now unwrap from the contact of \(y\) towards A. Write \(b=|b_z|,\ s=|z|^2,\ a=|u_z|,\ k=(1-r-s)/(2R)\). Because \(z\) has a moderate far edge, \(a>.31\), \(p_z=k/a<.92\), and the W cap to the contact of \(y\) does not wrap (RR1 §1). The W bearing of \(z\) is at most \(90^\circ+\arcsin p_z\); it is no smaller than that of \(y\) by the common owner bisector. Therefore

\[
 -u_y\cdot u_z\le |u_y|\,(k\cos t_0-\sqrt{a^2-k^2}\sin t_0).
\]

Use \(K=\max(0,k\cos t_0-a\sqrt{1-p_z^2}\sin t_0)\), \(J=\max(0,-b\cos\gamma)\). If \(b_y\) is \(y\)'s depth, distance squared is bounded by \(r+s+2(K\sqrt{r-b_y^2}+Jb_y)\). On \([L,R]\) the bracket is at most \(CK+LJ\) when \(JC\le KL\) (derivative nonpositive at \(L\) and decreasing thereafter); otherwise it is at most \(R\sqrt{K^2+J^2}\). This remains sound with separate upper bounds on \(K,J\) substituted before maximizing.

`swing_check.py` verifies the 14 triples used below in \((r,b,r-s)\) with outward dyadic intervals. Retain \(a\in[.31,C]\), \(b\in[L,.483]\), \(r-s\in[0,.171]\), \(p_z\le.92\); discard impossible boxes using \(T^2\le r+s+2Ca-2Lb\cos\alpha\). Use an upper \(\psi_*\) and upper \(\delta^*_\beta\) to lower-bound \(t_0\) before the W estimate. The trigonometric comparisons use sine/cosine addition; each remaining closed box has strict upper bound \(<T^2\), or is subdivided. Budget exhaustion is rejection, not a successful cut.

## 3. Distinct leaves: exhaust the three legal soft rows

Exchange A/B if needed so the risky pair is A–C. By the reviewed one-risky-pair lemma, no far edge of angle \(\le60^\circ\) exists in A–B or B–C. In particular all three aligned A–B pairs \(N_i\) are safe, so any \(H(S)\) edge has a disjoint \(N_i\) for an empty reserve. Normalize A bearings to \(120i\), B to \(d+120i\), with \(d\in[-60,60]\), and choose the cyclic A index so the pole bearing \(x\in[-60,60]\). The distinct leaves, unwrapped, have \(x+120\le y<z\le x+240\), \(z-y<120\), by unique pole and their joint contact sector. Boundary equality at 120° is allowed. Indices are `0,1,2; 3,4,5; 6,7,8`.

The three C rows \((3,2,2),(2,3,3),(2,3,4)\) are legal within C. The first is the pole fan; swapping its contact and occupied reserve gives the second. For the third, put a boundary strictly between \(y,z\), with the two adjacent reserve sectors avoiding \(x\). Give each hard owner all six permutations (a global reserve swap need not be tried separately). Failure of all 108 rows is exactly failure of the pole, shared-leaf and disjoint split tests in RR4 §5. Only cross-owner equal-colour edges need be checked: the C leaves sharing a label are independent and the hard triples use distinct labels. This argument does **not** assume that the near conflict hits the pole; it may hit either leaf.

**Exact comparison encoding.** Each angle atom resolves into comparisons between the five variables \(0,d,x,y,z\) of the form \(t_i-t_j\le k\) with integral \(k\), using the translates by \(-360,0,360\) of the unwrapped short or long angle window. The guard puts the full ray differences in \([-360,360]\); signed differences of the five variables are also representable. A realizable truth pattern is preserved on a \(1/5^\circ\) lattice: rewrite false comparisons as strict reversed inequalities, scale by 5, then decrease strict bounds by 1. Every simple cycle has at most five arcs; its former weight was positive integral, or zero with no strict arc. No negative cycle results, so integer shortest-path potentials realize the pattern after shifting the anchor to zero. This discretizes comparison truth values, not point locations. The absolute guards compare the signed variables directly as well as via negation, so the signed minimum cannot enter by wrap. W direction bits use the cyclic order of the three contacts (reflect W if needed). At zero deflection either choice is allowed by the reviewed direction bounds.

**Necessary clauses.** Require a near far A–C edge and no other risky pair, triangle-freeness, and at least one equal-colour far edge in each row. Apply RR4 §2's 97° directional and 122° facing exclusions, the reviewed wide aligned-pair exclusion (both within-owner separations \(\ge120^\circ\)), and the reviewed long-crossed caps \((60,90,150)\), \((75,75,165)\) (two upper matched angles, one lower crossed angle). Add 27 common-radius gap cuts, checking each as in RR4 §4 with 180 meaning no edge premise for that owner pair. Add the 14 verified triples of §2. Finally, add signed-deficit caps \((63,78,162)\) when some A–B far angle is \(\le68^\circ\), and \((76,76,164)\) unconditionally on this near-radius band, for A–C; the former has \(g_{AC}>109^\circ\) from \(g_{AB}<119^\circ\) and \(g_{BC}<132^\circ\). Each cap uses the full diameter test for the crossed pair and the two moderate-edge endpoint bounds, as in RR4 §3. Auxiliary incidence bits are forced when their far-angle premise holds; on a putative geometric failure assign them exactly the premise truth value. No learned clause depends on sampled geometry.

The resulting 44,305-variable, 136,561-clause formula has an independently verified clausal UNSAT proof. Thus if \(H(\{x\})\) is empty, at least one of the two leaf alternatives works. This is a uniform exclusion of selector failure, not an inference from finitely many exact controls.

## 4. Co-bearing competitor: use both blockers in the gap budget

Use the remaining case of RR4 §5: \(B_0=-d\) is nearest to the common bearing \(y\in(270,285)\), \(yB_2\) has angle \(\le97^\circ\), and the far blockers to \(A_0,B_2\) occur on different members of \(Y\). Let \(u\in(36,60]\) be the risky pole angle to \(A_0\), and \(v=360-y\in(75,90)\). If both candidates fail, RR4 requires far \(xA_0,xA_1,A_2B_0\) and the two group blockers. In detail, \(Y\) is safe to \(A_2,B_0\), and all \(N_i\) are safe. The failed \(Y\) therefore requires \(A_2B_0\) far and blockers for \(N_0,N_2\) at \(A_0,B_2\). From \(300-d\le y\le u+240\), \(x\) is within 60° of \(B_1=120-d\), hence safe to it. Failure of \(x\) requires \(xA_1\) far to block \(N_1\). The A–B blocker has angle \(w=120-d\in[60,105]\) because \(y\ge300-d\); the B–C blocker has angle \(240-v-w\le97\). The affected A–C moderate matches are \(xA_1\) and the member hitting \(A_0\), with angles \(120-u,v\). Their crossed pair from that member to \(A_1\) has angle \(240-v\). The other group member is used only in the B–C gap estimate.

`soft_chords.py` covers 256 common-radius slabs in \([1521/5000,161/500]\), and closed half-degree cells \([w_-,w_+]\) in \([60,105]\). For \(v\ge v_-\) put angle ceilings \(w_+\) and \(\min(97,240-v_- -w_-)\) on the two blockers. For ceilings \(\le90\) use the smaller of the absolute contact cap and the saturated gap bound of RR1 §1; for larger ceilings use the absolute cap alone. A saturated cosine \(>1\) excludes the slab. For \(v\ge86\), the two upper gaps and the upper A–C gap from the near edge sum to \(<360\), impossible. Otherwise the two upper gaps plus the indicated lower A–C floor sum to \(<360\); hence \(g_{AC}\) is strictly above that floor. The three-angle sums are in \((180,540)\), so a strict negative sine suffices. No individual bound is taken at a different radius.

| Closed \(v\) range | Strict floor for \(g_{AC}\) | Near angle \(u\) must exceed | Signed-deficit boxes |
|---|---:|---:|---:|
| 75–77 | 108° | 45° | 1425 |
| 77–79 | 109° | 48° | 1143 |
| 79–81 | 110° | 51° | 1011 |
| 81–83 | 111° | 53° | 1005 |
| 83–85 | 112° | 55° | 1203 |
| 85–86 | 113° | 57° | 963 |

The near-edge gap cap rules out each indicated upper limit on \(u\) given that floor. With these strict lower bounds, pass the worst angles \((120-u_{\min},v_{\max},240-v_{\max})\) to the RR4 signed-deficit verifier. It excludes the two matched edges with the long cross pair on every remaining box. This proves \(H(Y)\ne\varnothing\) when \(H(\{x\})\) is empty, without requiring one group vertex to supply both blockers or assigning co-bearing points to different sectors.

## 5. Scope and replay

The new gates plus the reviewed lower two-hard branches exhaust the cases: no soft reserve needed; safe nearest matches; one hard–hard nearest conflict; or soft–hard risk with wide candidates (including a co-bearing group) or a unique pole with distinct leaves. If two singleton candidates are both near-safe but the noncandidate is risky, use the reviewed safe-nearest switch on those two candidates. Zero, one and three hard and the upper sparse band were already covered. This yields a finite proper five-colouring at the same T using pure sectors and any **fixed** closed owner choices. For compact sets with the same sparsity, keep the supporting contacts and all original patch vertices in each finite sample and freeze exterior ties globally. Colouring compactness gives class diameters \(\le999/1000<1\); no limiting fan is needed. Arbitrary multiplicity and unrestricted upper loans remain open.

From the repository root: `python -O Borsuk/agents/x3sel4/soft_gates.py` with and without `--co-bearing`, then `python -O Borsuk/agents/x3sel4/soft_chords.py` and `python -O Borsuk/agents/x3sel4/soft_angles.py`. The latter can emit the exact clausal instance with `--cnf FILE` for independent proof checking. Each `--mutate` must reject: demanding a successful pole-reserve control, raising the first co-bearing gap floor, or omitting both menus with the pole in contact, respectively.
