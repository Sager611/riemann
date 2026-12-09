# Open3: unsigned interpolation fails; signed gaps complete two singleton reserves

**For fresh review.** A lower-band family with 3–6 bearings in one owner and three in each other owner defeats `forbidden-span sum <240°` for **every** first pair and last owner. It still has an adaptive pure fan. Replacement: if the last owner is a thick transverse fibre and each first owner can put at most one vertex in reserves, then arbitrary bearing density works on the full row. Both reserve orders and choice of sharing a reserve matter. No unrestricted selector claimed.

Use the setup of [RR1](REVIEW_REQUEST.md) and x3sel [gap and sparse lemmas](../x3sel/REVIEW_REQUEST2.md), [upper polar bound](../x3sel/REVIEW_REQUEST3.md), with the recorded verdicts. All angles in degrees unless converted to radians. Set \(L=120^\circ\), \(T=999/1000\), \(r_c=226000/679999\), \(\Delta=9r-3T^2\); far means distance \(\ge T\). Fix closed owners and exterior ties. On \(r\le r_c\) there are no same-owner clashes inside any half-open 120° sector and \(\Delta<0\). On \(r\ge r_c\) every patch far edge has bearing angle >83°. On the full row same-owner far angles exceed 118.9°.

## 1. Exact lower obstruction to the unsigned bound, not the selector

In each plane use an equilateral **unit basis pair** (squared norm \(a^2-ab+b^2\), orthogonal planes). Let \(R=5657/10000\), \(a=5069/10000\), \(b=251/1000\), \(c=268/1000\), \(d=467/1000\). Put \(E_j\) at bearings \(120j\), using coefficient rows \((1,0),(0,1),(-1,-1)\). Write \(S(t)\) for the exact rotation with cosine \((1-3t^2)/(1+3t^2)\) and sine \(2\sqrt3t/(1+3t^2)\) represented in the basis as `stars.spin`.

- Contacts: \((RE_j,0)\), \(j=0,1,2\).
- Middle-owner skeleton: \((aE_0,bE_j)\), \(j=0,1,2\). To make its size \(m=4,5,6\), append \((aE_0,bS(10^{-5})E_j)\), \(0\le j<m-3\), with the same phase \(j\).
- Each outer owner has three vertices \((-cS(t)E_0,dE_j)\), \(j=0,1,2\), with \(t=10^{-3}\) for one and \(-10^{-3}\) for the other.

Divide by the exact full diameter, as in `intermediate.py:lower` / `skew.certify`. Rational squared-distance checks give strict distinct owners, all patch depths, contact radii and mean-zero minimal ball, raw cap 1, normalized diameter 1, and \(r\in[1521/5000,r_c]\). At \(m=3\), \(r=32001745004947/99877837614063\); exact for \(m>3\) in replay. Only the contacts are frozen, and **no actual colour is deleted**. Far edges are precisely middle–outer joins of **different** phases; the outer–outer and intra-owner graphs are empty. Every owner has three exactly equilateral skeleton bearings, hence one in each half-open sector, whichever axis or labelling. For **any** last owner choose a neighbouring first owner (outer if last is middle, otherwise middle). For each reserve that first owner must place a skeleton vertex in it; its last-owner far neighbours include the other two skeleton bearings at separation 120°. Both forbidden spans are therefore \(\ge120^\circ\) for **every** reserve-compatible first pair, regardless of its order or halves. For \(m=6\) and the middle last, both spans are strictly larger: both far phases have their positive-offset twins and their union needs span >120°. These are exact thin fibres, but the middle angular covering radius is >55°: some skeleton gap between phase clusters has length at least \(120^\circ-2\arctan(\sqrt3/10^5)>110^\circ\).

**Actual switch.** Label by matching phases across owners, leaving one common phase in the distinct owner colours and using the same reserve on each of the two other phases. Choose axes away from the clusters (one axis with boundaries 60°, 180°, 300° works). Thus all three owners' reserved spots agree phasewise; under the correct reserve order the two shifted forbidden-ray sets use the same two phase clusters, leaving a gap >120°. The nine-patch skeleton is deletion-minimal for failure of the strict-span test allowing *any* last owner (one-patch deletions, recomputed diameter and lists, checked). The 4–6 variants need not be minimal.

**Upper control.** `intermediate.py:upper` keeps the rotated twins within two clusters in a third owner at \(r=(5771/10000)^2>r_c\), retains real sub-120° same-owner clashes, appends an exact unit witness in the exterior, and checks pure and loan-using repairs at each multiplicity. All actual lists are full. The script verifies the thick fibre and a pure repair with both first anchors reserved. It compares path reachability with exhaustive signs at every reserve-compatible triangle, checks both gap orders against direct wedges, and compares the lower gap test with the full angular mask census. Counts refer to distinct masks, not angles. This is not a second fixed-pair barrier.

## 2. Theorem: arbitrary angular density with two singleton reserves

Let the third owner satisfy the thick-fibre hypothesis: for each patch \(x=(u,b_x)\), \(\|x-\hat x\|\le\tau\le10^{-4}\), where \(\hat x=(u_*,B b_x/|b_x|)\) for fixed \(u_*\) and \(B\). **No bearing coverage assumption.** Let each of the first two owners admit a pure fan putting at most one vertex (in total) into its two reserve sectors. Then the three owners admit a pure adaptive completion. In particular the first owners may each have at most two patch vertices by the reviewed sparse construction; the third owner may have any number. We hold the first contact sectors fixed at such choices, but may swap their reserve labels. If both first owners use a reserve, call their anchors \(y,z\). If they share a reserve we prove that they are nonfar; otherwise their distinct reserve labels are already compatible.

### A. Per-anchor diameter witnesses

Write \(S\) for the third owner's bearing set. Ignore the empty owner; its completion is trivial. For each anchor \(y\), let \(e\) be the antipode of its bearing, \(h=\operatorname{dist}_{\rm angle}(e,S)\), and \(\alpha\) the angular distance of a far neighbour's bearing from \(e\). Subtract ideal squared distances to that neighbour and to an actual nearest-direction witness in \(S\). As in RR1,

\[
0\le\cos h-\cos\alpha\le\frac{1-T^2+2(1+T)\tau}{2B|b_y|}<\frac{12}{625}=0.0192
\tag{1}
\]

using \(B>1/4-\tau\), \(|b_y|>1/4\). For \(0\le h\le\alpha\le180^\circ\), \(\cos h-\cos\alpha\ge 1-\cos(\alpha-h)\) by the sine product, so \(\alpha-h<12^\circ\). In any case an anchor's forbidden set lies in two arcs of length at most 12° (the two monotone branches); hence its shortest span is at most 192° since one complementary gap is at least \((360-24)/2\). If \(e\in S\) its span is at most 24°. If all its far bearings are on one side of \(e\), its span is at most 12°. Empty sets are allowed. A bearing exactly opposite \(e\) can count on either side; the remaining two-sided case needs far bearings strictly on both sides.

In the two-sided case with \(e\notin S\), its empty gap \(G=(p,q)\) in \(S\) has length \(g\). Its ends have angular distances \(h\) and \(h'\) from \(e\), both \(\le180^\circ\). Both sides have far vertices, so \(h'\le h+12^\circ\). Thus \(h\in[(g-12^\circ)/2,g/2]\). Every far bearing lies in the two external arcs \([p-f,p]\), \([q,q+f]\) with a witness on each side, first with \(f=12^\circ\). These may be clipped to the actual complement of \(G\). If \(80^\circ\le g\le260^\circ\), use \(f=2^\circ\): \(34^\circ\le h\le130^\circ\), and \(\cos h-\cos(h+2^\circ)\ge (2\pi/180)\sin34^\circ>12/625\). In particular its span is at most \(\min(g+2f,360^\circ-g)\).

### B. A small interval of bad own rotations, even above the loan cutoff

Use \(\lambda=0^\circ\) on \(r\le r_c\), since every third axis is pure locally, and \(\lambda=3^\circ\) otherwise. Above cutoff a cross-reserve **legal interval of starts longer than 3°** suffices: locally bad starts modulo 120° lie in an interval of length at most 2.5°. To prove this, if some own far pair can share a sector then \(B>(T-2\tau)/\sqrt3\). The diameter cap now gives all pairwise bearing angles <\(M=120.3^\circ\), since \(2B\sin(\phi/2)\le1+2\tau\) and \(\sin60.15^\circ>(\sqrt3/2)(1+2\tau)/(T-2\tau)\).

If \(S\) lies in a closed semicircle, unwrap its occupied arc from \(p\); its length is \(\le M\). Any far edge with angular length <120° starts CCW within 1.4° of \(p\) (its length exceeds 118.9°). Such an edge blocks rotations only within the 1.1° preceding its start, modulo 120°. This gives one interval of length 2.5°.

Otherwise, the planar convex hull of the unit bearings contains 0 in its interior, so some triangle of bearings contains 0 (triangulate the hull); 0 cannot lie on an edge as there are no antipodal pairs. Write its unwrapped cyclic bearings as \(jL+d_j\), periodic offsets \(d_{j+3}=d_j\), \(j=0,1,2\). Its gaps are \([L-2\kappa,L+\kappa]\), \(\kappa=0.3^\circ\), so the offset spread is \(\le2\kappa\). A bearing between vertices \(j,j+1\) must be within \(M\) of vertex \(j+2\), so it lies at most at \(jL+d_{j+2}+\kappa\), or at least at \((j+1)L+d_{j+2}-\kappa\). Reducing modulo \(L\), all bearings lie within the cyclic interval \([d_{\min}-\kappa,d_{\max}+\kappa]\) of length \(\le4\kappa\). Add the 1.1° preceding bad edge starts: total \(\le2.3^\circ\). This bounds violations in **any** own sector, including reserve sectors.

### C. Signed gaps or one shared reserve

Let \(A,B'\) be the two anchors' actual forbidden bearing sets in the third owner, with shortest spans \(\sigma_A,\sigma_{B'}\). Only in this section call the second bearing set \(B'\) to distinguish it from the fibre radius \(B\).

**Easy case** \(\sigma_A+\sigma_{B'}<240^\circ-2\lambda\). Use distinct reserves. Enlarge each tentative reserve width to \(L+\lambda\), still using start offsets \(L,2L\). The proof of the reviewed span lemma now uses legal-start intervals of lengths \(2L-\sigma_A-\lambda\) and \(2L-\sigma_{B'}-\lambda\); both positive here (each span \(\le192^\circ\)). Their sum exceeds \(2L\), so the first overlaps one of the two shifts of the second by a nonempty interval, using the same longest complementary gap \(2L-v\) for a shifted interval of length \(v\). Revert to width \(L\): the start window has length strictly greater than \(\lambda\). An absent anchor or empty set is immediate by the largest gap (at least 168° for the other). This also handles if either anchor has its normal in \(S\) or only one side: sum \(\le216^\circ\).

**Remaining case** \(\sigma_A+\sigma_{B'}\ge240^\circ-2\lambda\); both gaps are well-defined. For different gaps, order their lengths \(a\ge c\), and write cyclic empty gaps as \((0,a)\) and \((a+b,360^\circ-d)\), with \(b+d=360^\circ-a-c\) and \(b,d\ge0\). Choose direction so \(d=\max(b,d)\); reversing direction is equivalent to exchanging the available shifts \(\pm L\) and preserves open-gap lengths. Write \(f_a,f_c\) for their endpoint errors from A. Shifting the second forbidden set by \(-L\) puts both sets in the union of

\[
[-f_a,a+f_a],\qquad [a+b-L-f_c,\ 240^\circ-d+f_c].
\]

This union is contained in an arc of length \(<240^\circ-\lambda\) if

\[
a+2f_a,c+2f_c<240^\circ-\lambda,
\qquad d>\lambda+f_a+f_c .\tag{2}
\]

These are three of the four endpoint differences; the fourth is \(L-b+f_a+f_c\le144^\circ\). Thus there is a shifted gap \(>L+\lambda\), supplying the needed cross-reserve interval. This step uses the **relative** orientations, not the false unsigned sum.

With initial errors 12°, the span hypothesis implies \(a+c\ge192^\circ-2\lambda\), \(c\ge a-144^\circ-2\lambda\), so \(93^\circ\le a\le255^\circ\) and \(f_a=2^\circ\). If \(c<80^\circ\), then \(\sigma_{B'}<104^\circ\) for the smaller-gap set, giving \(a<224^\circ+2\lambda\le230^\circ\) from the other span \(\le360^\circ-a\). Hence \(b+d>50^\circ\) and (2) holds. Otherwise both errors are 2°. There are three leftover situations:

| Situation after (2) | Where the two clusters are | Total widths \(H\) | Minimum angular separation | Upper bound on \(\Delta\) |
|---|---|---:|---:|---:|
| Same gap | 2° external arc at each end | 4° | 110° | \(3-3T^2\) |
| Distinct gaps, lower, \(\lambda=0\) | Two remaining closed arcs | 12° | 110° | 0 |
| Distinct gaps, upper, \(\lambda=3^\circ\) | Two remaining closed arcs | 14° | 150° | \(3-3T^2\) |

Justification of the rows:
- Same gap: the span hypothesis first gives \(93^\circ\le g\le243^\circ\) with errors 12°, then \(g\ge113^\circ\) using 2°. Separation of the external arcs is at least \(\min(g,360^\circ-g-4^\circ)\ge113^\circ\).
- Distinct lower: if \(a\ge236^\circ\), the spans imply \(c\ge a-124^\circ\ge112^\circ\); then \(b+d\le12^\circ\). Otherwise failure of (2) gives \(b+d\le8^\circ\), hence \(c>116^\circ\).
- Distinct upper: each gap is <194° by the >83° bound, since it has far bearings on both sides of the antipode within 97°. Failure of (2) thus gives \(b+d\le14^\circ\), hence \(c>152^\circ\).

Both anchors hit both clusters, from the two-sided property in A. In distinct-gap cases no endpoint arc can jump the other empty gap (length >110° versus error 2°); in the same-gap case the displayed endpoint arcs contain all forbidden bearings.

**Why the two anchors are nonfar in every leftover row.** If \(y,z\) were far, let \(x_1,x_2\) be far neighbours of \(y\), one per cluster, and take a far neighbour \(x'_i\) of \(z\) in each same cluster. In any cluster of angular width \(h_i\), the ideal squares to \(z\) differ by at most \(2B|b_z|h_i\) (now radians); changing both to actual points costs at most \(2\tau(2+\tau)\) by the diameter bound. Thus \(|z-x_i|^2\ge T^2-2B|b_z|h_i-2\tau(2+\tau)\). The variance identity gives \(\|x_i+y+z\|^2\le\Delta+2B|b_z|h_i+2\tau(2+\tau)\). If a right-hand side is negative this is already impossible; otherwise subtract and use concavity of square root:

\[
|x_1-x_2|^2\le4\bigl(\Delta+2\tau(2+\tau)+B|b_z|H\bigr),\qquad H\ge h_1+h_2\text{ in radians}.
\]

This contradicts the cluster separation: \(|x_1-x_2|\ge 2B\sin(\mathrm{sep}/2)-2\tau\). Use \(8/5\) or \(19/10\) as a lower bound on the sine factor at 110° or 150°, respectively, \(|b_z|<7/12\), \(B>1/4-10^{-4}\); the squared lower bound exceeds the squared upper bound in each table row, checked by rational inequalities at the minimum \(B\) and positive derivative thereafter. Send both anchors to **one** reserve. Their forbidden union lies in the two narrow clusters, so its largest gap is at least \((360^\circ-H)/2\ge173^\circ\), giving ample slack to choose a pure third axis. This completes the theorem.

**Compact bridge.** Fibre thickness and the first pair's sparsity restrict to each finite subset; if pure first patterns are given globally, restrict those too. Adjoin contacts, fix exterior and owner ties, and use colouring compactness at the same \(T\) (diameters \(\le T<1\)). No angular net or inherited lower density required. The finite barrier in §1 is already compact.

## 3. Lower exact-equilateral owners near the cutoff

**Theorem.** The pure three-per-owner selector also works on \([829/2500,r_c]\) for any number of hard owners, and on \([329/1000,r_c]\) if at most one owner is hard. This extends the reviewed upper three-per-owner theorem; hard on the lower band means exactly equilateral bearings. Both intervals are at the same \(T\), not a radius-dependent margin.

**Polar transport.** Use precisely the reviewed orthogonal-pair U2 input of x3sel/R3 §2 at \(r_0=1/3\). Improve contact drift there using squared radial and angular terms, not their sum. For the following parameters the far bearing angle is strictly greater than \(\beta\) throughout \([r_*,r_0]\):

| \(r_*\) | \(\beta\) | Gap error \(\delta\) (radians) | Contact drift \(D\) | W contraction \(\rho\) |
|---:|---:|---:|---:|---:|
| 329/1000 | 60° | 1/40 | 3/200 | 97/100 |
| 829/2500 | 80° | 1/100 | 3/500 | 1979/2000 |

Indeed \(M(r)=\arccos(1-1/(2r))<2\pi/3+\delta\) by \(-1/2+\delta^2/4-(43/50)(\delta-\delta^3/6)<1-1/(2r_*)\). As in x3sel/R3, after a common rotation of a reference equilateral triple, angle offsets of individual contacts are \(\le\delta\) in magnitude: the gap errors sum to zero, lie in \([-2\delta,\delta]\), and bound the pairwise offset spread by \(2\delta\). Thus, with \(p_i^*\) on the reference sphere,

\[
|p_i-p_i^*|^2\le \left(\frac{r_0-r_*}{57/50}\right)^2+r_0\delta^2<D^2
\]

by the cosine identity and \(\sqrt{r_*}>57/100\). Replace \(u\) by \(\rho u\) in each endpoint. The transported caps hold since \((1-\rho)/3-(r_0-r_*)-\rho^2D^2/(1-\rho^2)>0\): expand the cap distance, apply the original cap with coefficient \(\rho\), and complete the square as in x3sel/R3. Norm and depth stay eligible. For \(\phi\le\beta\), the original squared difference minus the reference orthogonal expression is at most \((1-\rho^2)-\cos(\beta)/8<0\) using \(\|u-v\|^2\le1\) and \(2|b_x||b_y|>1/8\). U2 then excludes far pairs in this range. Both parameter rows are checked by exact rationals (`bounds.py`).

**Selection.** For \(r\ge829/2500\), if two or three owners are hard, put each of their exact triples into matched slots via phases modulo 120°. With the possible soft singleton reserve, there are at most three phases; cutting the largest phase gap fits them in an arc \(\le80^\circ\), so matched rays are nonfar (no upper-band 2.2° error here). Label their two selected slots as the reserves. With one hard owner and two soft reserves, each has a ray within 60°. If distinct available mates cannot be chosen, both have only the same eligible ray within 80°; each then lies within 40° of it by considering the next ray. The two soft reserves are therefore nonfar and can use that same reserve. At \(r\ge329/1000\) with only one hard owner, every soft anchor misses a hard ray by the >60° bound; choose its mate by the triangle-free matching argument below. In all cases use the reviewed minimum-span safe pair for the soft owners of size three; if none is hard, the existing lower sparse argument applies. The compact bridge uses hereditary counts and the same \(T\).

## 4. Precise remaining issues

The lower exact-equilateral case with **one hard triple and two owners of size at most two** reduces exactly to excluding this five-patch gadget: a pair in one owner with angular separation \(\ge120^\circ\), each far from every member of another owner's exact-equilateral bearing triple. Necessity for a failure: if every soft owner that needs a reserve has a nonuniversal candidate, choose it. Its allowed hard mates are the nonfar triple vertices. If both chosen anchors are nonfar, use one shared reserve for a common mate, or distinct labels for disjoint mate sets. If the anchors are far, lower-band triangle-freeness forbids any common far hard neighbour, so the nonempty mate sets cannot both be the same singleton; pick distinct mates. Conversely two universal candidates at separation at least 120° cannot both go to contact, and the hard triple occupies both reserves for every axis, forbidding either reserve for either candidate. Below \(329/1000\) this gadget is not excluded here. It would defeat the full selector, not just the span shortcut. Two or three hard owners below \(829/2500\), multiple simultaneous anchors per reserve, and non-fibre upper loans remain open. The signed argument relies on each of only two anchors picking a single actual support gap; a union of gaps from one reserve is not controlled by §2.

**Next precise multi-anchor step.** With two hard first triples matched by nearest phase, there is at most one two-sided support gap of length \(\ge80^\circ\) per reserve: two distinct such gaps have midpoints at least 80° apart, each anchor direction is within 6° of its gap midpoint after taking the antipode, and matched hard bearings are at most 62.2° apart. What is missing is a joint signed-window bound for the *other* anchor shadows and a free contact-phase choice, including when both remaining support clusters are nearly collapsed (the same-reserve switch is no longer permitted for two hard owners).

## Exact replay

From repo root with the single-thread/offline environment in `../COMMON.md` and `PYTHONPATH=Borsuk/agents/x3sel:Borsuk/agents/x3list`, run `bash .scratch/memcap.sh 290 50 uv run --no-project --with numpy python -B -O Borsuk/agents/x3sel2/SCRIPT.py` for `intermediate`, then `bounds`. `intermediate --mutate` deletes one hard vertex (must fail specifically at the all-role span obstruction), and `bounds --mutate` widens the lower two-cluster width (must fail at the variance separation). Exact replays and strict Ruff passed; no Lean or unrestricted row closure.
