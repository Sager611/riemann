# Open3: lower aligned-chord exclusion; two first fans with multiple anchors

Fresh review requested. At \(T=999/1000\), two wide points in one owner cannot both be universal to another owner's equilateral bearing triple anywhere below \(r=329/1000\). On \([329/1000,1/3]\), two aligned pure first fans and a thick third fibre admit a pure completion even with arbitrarily many first-fan anchors. These are selector results under stated hypotheses, not unrestricted PLE or a settlement.

Use the reviewed setup from `../x3sel/REVIEW_REQUEST.md` and `../x3sel2/REVIEW_REQUEST{,2}.md`. Write \(x=(u_x,b_x)\) in the contact plane \(W\) and its orthogonal plane. The ball has squared radius \(r\), diameter cap 1; contacts on its boundary surround the centre; patch \(|b_x|>1/4\), with any fixed closed nearest-contact owner. Far means distance \(\ge T\), and \(\epsilon=1-T^2\). The own contact colour and reserves 3,4 are actual colours, even with frozen exterior neighbours. All sectors are CCW half-open. Angles are in degrees except specified otherwise.

## 1. Lower band: two aligned far pairs are impossible

**Statement.** On \([1521/5000,329/1000]\), let \(x_1,x_2\) have one common owner and \(y_1,y_2\) another. Suppose the two x-bearings are separated by at least 120°, the two y-bearings by exactly 120°, and the matched x–y bearing angles are each at most 60°. Then \(x_1y_1,x_2y_2\) cannot both be far. No lower-distance assumption on either off-diagonal.

**Lengths and contact caps.** Put \(R=\sqrt r,\ h=1/16,\ C=\sqrt{r-h},\ K=(T^2+h)/2,\ S=\sqrt{T^2-h}\). At either endpoint of such a matched far pair, write \(a=|u|, b=|b_x|, s=a^2+b^2\). The other endpoint satisfies \(|u'|\le C, |b'|>1/4, s'\le r\). Thus \(T^2\le s+r+2a C-b/4\). It follows that \(389/1000<a<517/1000\): for the lower bound use \(b/4\ge h, s\le r\), and evaluate \((T^2-2r+h)/(2C)\) at the upper radius; for the upper use \(a\le C\). Also \(b<39/100\): otherwise \(2aC\ge T^2-2r+(39/100)/4\) but \(a^2\le r-(39/100)^2\), an incompatible pair of bounds at the upper radius, hence at all lower radii.

Every contact angle to \(u\) is at most \(A=\arccos(-157/200)\). In fact each contact cap gives \(q\cdot u\ge -(1-r-s)/(2R)\) for its unit bearing \(q\), and

\[
\frac{1-r-s}{2Ra}\ \le\ \min\left(\frac{C}{R}-\frac{h-\epsilon}{2Ra},\frac{1-r-h-a^2}{2Ra}\right).
\]

The first expression increases in \(a\), the second decreases; their minimum is bounded by their value at the intersection \(a_*=S-C>0\). Uniformly \(C/R<9001/10000\), \(Ra_*<21/80\). For the latter, \((Ra_*)'=[S-(2r-h)/C]/(2R)<0\) since \(2C>S\) even at the bottom radius; bound the bottom \(R<.5516,S<.9673,C>.4916\) by squares. Substitution gives upper bound \(<157/200\).

**Narrow W directions.** The W angle of either matched far pair is at least \(\alpha=\arccos(-\kappa)\), \(\kappa=(K-r)/(r-h)\): the dot product is at most \(-(K-r)\) since \(s+s'\le2r\) and the transverse term in squared distance costs at least \(h\). Here \(0<\kappa<1\). Let \(M=\arccos(1-1/(2r))\); all contact gaps are in \([360-2M,M]\) by the diameter cap and the centre condition. Orient the two owners' contact bearings at \(0,g\) with \(g\le M\); the third gaps in cyclic order are \(k_1,k_2\) after \(g\). An eligible x has W bearing \(t\in[g-A,A-k_2]\), and y has W bearing \(v\in[g+k_1-A,A]\). Indeed the owner arcs are between contact bisectors, so either unwrapped separation from an adjacent contact is at most \(3M/2<360-A\) (\(M<135,A<150\)); the angle bound to that contact forces separation at most \(A\). Now \(v-t\ge360-2A>0\), so a near far pair needs \(v-t\ge\alpha\). Hence \(t\le A-\alpha\), \(v\ge g-A+\alpha\); each owner has a W bearing interval of length at most \(2A-g-\alpha\le2A+2M-\alpha-360\).

The cosine of \(F=2M-\alpha\in(0,180)\) is \((1-2c^2)\kappa-2c\sqrt{(1-c^2)(1-\kappa^2)}\), with \(c=1/(2r)-1\in[.519,.644]\). It exceeds \(-1/4\). To check, square the equivalent positive comparison and use the resulting increasing polynomial in positive \(\kappa\): \(\kappa^2+(1-2c^2)\kappa/2+1/16-4c^2(1-c^2)>0\). Substitute the smaller \(\kappa_0=(12+212c)/(25(7-c))\) (use \(K>53/100\)). Clearing positive denominators gives the ascending coefficients \((49729,367058,-1316271,-28800,2004800,-560000,40000)\); its degree-six Bernstein coefficients on \([.519,.55]\) and \([.55,.644]\) have minima greater than 5022 and 4757 respectively (`chords.py`). Here the Bernstein coefficients of power coefficients \(q_j\) after affine transport to \([0,1]\) are \(\sum_{j\le i}q_j\binom{i}{j}/\binom{6}{j}\), so positivity proves the comparison on both closed intervals. With \(a_0=157/200\), the cosine of \(2A+\arccos(-1/4)-360\) equals \(-(2a_0^2-1)/4+(a_0/2)\sqrt{15(1-a_0^2)}>22/25\), by a rational square comparison. The angle is in \((0,60)\) since \(135<A<150\) and \(90<\arccos(-1/4)<120\). The squared W chord in either owner is therefore bounded by

\[
 (128/1000)^2+2(329/1000-h)(1-22/25)=10043/125000.
\]

**Four-point test.** Rotate/reflect the transverse plane to give \(y_1,y_2\) bearings 0°,120°; the x-bearings are \(p,120°+q\), with \(-60°\le p\le q\le60°\) by the wide separation. Write \(B_i=|b_{x_i}|,C_i=|b_{y_i}|\); all lengths are in \([l,U]=[1/4,39/100]\). The dot product \((b_{x_1}-b_{x_2})\cdot(b_{y_1}-b_{y_2})\) is

\[
 B_1[(C_1+C_2/2)\cos p-(\sqrt3/2)C_2\sin p]+
 B_2[(C_2+C_1/2)\cos q+(\sqrt3/2)C_1\sin q].
\]

Its minimum for fixed lengths is at one of \((-60,-60),(-60,60),(60,60)\): fix \(q\) and minimize the first sinusoid at an endpoint \(p=-60\) or \(p=q\); then each one-variable sinusoid has positive cosine coefficient and hence no interior minimum on \([-60,60]\). The mixed corner gives \(\ge3l^2\). At \((60,60)\) the value is \(((B_1+2B_2)C_1+(B_2-B_1)C_2)/2\), whose lower bound is \((2l^2+2lU-U^2)/2=1679/20000\): minimize in \(C_i\) (choose \(C_1=l\); for negative coefficient choose \(C_2=U\), otherwise \(C_2=l\)); the other corner interchanges indices. Meanwhile \((x_1-x_2)\cdot(y_1-y_2)\le\epsilon\) by subtracting the two squared matched distances from the two off-diagonal squared distances and dividing by two. Cauchy–Schwarz and the W chord bound instead give \(\ge1679/20000-10043/125000>\epsilon\). This proves the exclusion.

**Selector corollaries.** A wide same-owner pair has distinct nearest hard-triple bearing mates available: sharing one unique nearest ray would put both inside one *open* 120° nearest-ray sector; at either tied endpoint a second ray is available. By the theorem at least one of the two matched pairs is nonfar. This excludes the five-patch universal-neighbour gadget of `../x3sel2/REVIEW_REQUEST2.md` §4. With one hard triple and other owners of size ≤2, either keep a soft owner entirely in contact or choose a single reserve candidate with a nonempty hard mate set. Where two such anchors are picked, use distinct nonfar hard mates if possible. Otherwise both mate sets are the same singleton; the anchors are nonfar by lower-band triangle-freeness (either other hard ray would complete their far triangle), and both share that reserve. The same argument works with soft size-three owners whenever an owner needs a reserve and has at least two sole-reserve candidates: these candidates have separation at least 120°, since the other two pairs fit contact and three pairwise angles <120° fit one 120° sector. With two hard triples and no other reserve needed, match their nearest phases (difference ≤60°); at most one of the three matched pairs is far, so use that slot for contact. Upper and adjoining covered subcases from the earlier reviews are unchanged.

## 2. Lower orthogonal transport to >66°

On \([329/1000,1/3]\) use exactly the orthogonal-pair U2 input of `../x3sel/REVIEW_REQUEST3.md` §2. The same transport works with \(\delta=23/1000\) radians, contact drift \(D=7/500\), W contraction \(\rho=39/40\). Indeed

- \(-1/2+\delta^2/4-(433/500)(\delta-\delta^3/6)<1-1/(2(329/1000))\), so \(M<120°+\delta\); offset spread at most \(2\delta\) and squaring the radial/angular terms gives drift² \(\le[(1/3-329/1000)/(57/50)]^2+\delta^2/3<D^2\).
- Completing the square in the contact cap leaves margin \((1-\rho)/3-(1/3-329/1000)-\rho^2 D^2/(1-\rho^2)>0\). Norm/depth are eligible for U2.
- At original bearing angle ≤66°, the difference between original squared distance and the reference orthogonal expression is at most \((1-\rho^2)\|u-u'\|^2-2|b||b'|\cos66°<0\); use \(\|u-u'\|\le1\), \(2|b||b'|>1/8\), \(\cos66°/8>1-\rho^2\).

These rational comparisons are replayed by `windows.py`. Thus all patch far pairs have bearing angle >66° on this interval; retain the stronger reviewed >83° above the loan cutoff \(r_c=226000/679999\).

## 3. Signed multi-anchor windows with free contact phase

**Statement.** Let \(329/1000\le r\le1/3\). In each of two owners suppose a pure unlabelled 120° fan is given (three independent cells). Its cells can be indexed \(j=0,1,2\) so that both fans' slot-\(j\) bearings lie within \(a=31.1°\) of \(m_j=m_0+120°j\). No bound on slot multiplicities. The third owner is a thick fibre as in `../x3sel2/REVIEW_REQUEST2.md` §2: all its patch points are within \(\tau\le10^{-4}\) of \((u_*,B b_x/|b_x|)\) with one fixed \((u_*, B)\). Then all three owners have a pure completion, preserving the two first **unlabelled** fans. Two exact or upper-band approximately equilateral hard triples provide such slots: match their ideal phases within 60° and take the midpoint, absorbing ≤1.1° per real bearing. No density requirement on the third support.

Put \((\beta,q)=(66°,26°)\) if \(r\le r_c\) and \((83°,12°)\) otherwise. The first fans are cross-safe on every slot since \(2a=62.2°<\beta\). Give the third sectors centres \(m_j+t\), \(|t|\le q\), tentatively matching the two first fan slots. A *potential conflict* is an actual far pair between a first anchor and a third point in its matching slot for some such \(t\). We need to choose a shift and one slot to be contact in **all** fans; the contact colours themselves are distinct.

**One conflict excludes an entire other boundary window.** Let \(S\) be the third-bearing support, \(e\) the anchor's antipode, \(h_0=\operatorname{dist}_{\rm ang}(e,S)\), \(\alpha_0\) the distance from \(e\) to the conflicting bearing. Compare ideal fibre distances to that far point and an actual nearest-direction witness. Equal ideal W and transverse lengths cancel, and the distance difference gives

\[
 0\le\cos h_0-\cos\alpha_0\le\frac{(1+\tau)^2-(T-\tau)^2}{2B|b_y|}<12/625.
\]

Here \(|b_y|>1/4, B>1/4-\tau\); an empty third owner is trivial. In the matched slot an anchor and third bearing differ by at most \(60+a+q\), so \(\alpha_0\ge180-60-a-q\). This forces \(h_0>60°\) in both rows: \(\cos h_0\le\sin(60+a+q-90)+12/625<1/2\) (use \(\sin x\le x\) in radians and \(\pi<22/7\)).

If the conflicting bearing is earlier than the anchor relative to \(m_j\), call this a lower conflict at the unshifted lower boundary \(d=m_j-60°\). Its bearing is in \([d-q,d+v)\), \(v=60+a-\beta<q\): it is no earlier than its shifted boundary and more than \(\beta\) earlier than the anchor. The antipode is in \(d+[\beta-q-180,a-120]\). Every bearing in \(d-120+[-q,q]\) is within 60° of this interval's **every** point (worst endpoint difference 57.1° on the lower row, 43.1° on the upper). Therefore that entire previous boundary window has no point of \(S\). Upper conflicts are the reflected case and exclude the *next* boundary window. Every potential conflict lies within \(q\) of its own unshifted boundary; the three windows are disjoint. The no-support conclusions apply to **all** shifts, not just to the shift witnessing the conflict.

**Choose the contact slot.** No conflict: choose any. With conflicts at two boundaries \(d,d+120\), they must all be lower at \(d\) and upper at \(d+120\), since either opposite sign would exclude the other's support. Thus they belong to the **same** slot; choose it as contact. Three boundaries with conflicts are impossible. If conflicts are at only one boundary \(d\), choose \(t\in(v,q)\). The lower conflicts cannot remain in the slot starting at \(d+t\); any upper conflict is in the preceding slot, which we make contact. The available interval for \(t\) has length at least \(q-v\), equal to 0.9° and 3.9° on the two rows. At/below cutoff all third own sectors are independent. Above it the reviewed thick-fibre Lemma B of `../x3sel2/REVIEW_REQUEST2.md` confines locally bad starts modulo 120° to an interval of length ≤2.5°. Therefore the upper window has a pure choice too. The other two slots now take the two reserves, with no local or cross clash. Only own contacts and reserves are used, so no exterior change, domain or pin test is needed. Half-open ties do not affect the strict window choices.

## Scope, bridge and replay

For the smaller lower sparse cases all stated hypotheses on finite restrictions can be retained by adjoining one chosen contact triple and, where needed, the entire small patch owners. For §3 preserve the first fans, global owner/exterior ties, and fibre parameters on every finite restriction with contacts adjoined. At the same \(T\), colouring compactness then gives diameters \(\le T<1\) in settings satisfying these hypotheses; no limiting fan or assumed positive contact-weight lower bound. A finite local implication alone does not settle the unrestricted row.

Below .329 two/three hard owners with competing reserves and forced size-three soft poles need more than pairwise near matchings and triangle-freeness: see the seven-edge abstract control in `MINIMAL_FAILURES.md`, not a compatible geometric obstruction. On the upper band without fibre thickness we still need to select a reserve-legal triangle and clear the actual loan tests; §3 specifically relies on the comparison to the *same* fibre for the preceding/next window exclusion and on the pure-axis slack. No result for general non-fibre loans or arbitrary first-fan placements.

With COMMON's single-thread/offline environment, replay `bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -B -O Borsuk/agents/x3sel3/SCRIPT.py` for `chords`, then `windows`. `--mutate` increases the W chord cap or shortens the upper shift window (respectively), and must fail. No external computation or Lean claim.
