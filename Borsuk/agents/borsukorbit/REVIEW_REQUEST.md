# Open3: joint returns using actual witness slack

**For review.** One uniform strict cutoff for a class strictly beyond compatible orbit completion. Two reserves can both be repaired at one phase, with no reserve-order pinning or added orbit sites. General Open3 remains open.

## 1. Row and activation

Write \(X\subset W\oplus\Pi\), \(\dim W=\dim\Pi=2\), for the normalized diameter-one datum. Contacts \(p_i\in W\) have squared radius \(r\in[1521/5000,1/3]\), positive weights with weighted sum zero, and mutual distance at most one. All sites lie in the radius-\(\sqrt r\) ball and are mutually compatible. Mark \(i\) is any compact patch trace \(K_i\) in the closed maximizing owner cell for \(u\cdot p_i\), with transverse length \(B\ge 1/4\); the marks cover the patch. The theorem works with all eligible copies; duplicated sites are not joined by edges. Freeze exterior \(B\le 1/4\) to eligible own colours.

Set \(L=2\pi/3\) and \(I_i(t)=\{x\in K_i:\exists w\in K_i,\ |x-w|\ge t\}\). Unit edges within a mark have minor bearing angle \(\phi\ge M=\arccos(-c)\ge L\), where \(c=1/(2r)-1\). This follows from the [unit deficit](../borsuklong/REVIEW_REQUEST.md#3-exact-geometric-filter-and-falsifier): horizontal angles in one owner cone are \(\le M\), and all terms except the transverse term are nonnegative.

For \(x\in I_i(1)\) define its **actual slack**
\[
\lambda_i(x)=\min_{\substack{w\in K_i\\|x-w|=1}}\big(\phi(x,w)-L\big)\in[0,\pi-L].
\]
The witness set is nonempty and compact; passing a minimizing witness to the limit shows that \(\lambda_i\) is lower semicontinuous. A same-mark unit edge \(xw\) has \(\phi(x,w)\ge L+\max(\lambda_i(x),\lambda_i(w))\). This is a bound on every real same-mark witness, not just a chosen activation witness.

**Geometry-only lower bound.** If \(a=|u_x|>0\) and \(\rho\) is the angle to the nearer boundary of its owner cone, put \(k=\cos(M-\rho)+c\ge0\). Any same-owner witness at horizontal length \(d\) has horizontal dot defect at least \(adk\) (zero for \(d=0\)). The unit deficit gives
\[
\sin L\,\lambda_i(x)\ \ge\ c-\tfrac12+\frac{a^2\min(c,k)}{2r}.
\]
Indeed \(\sin L\,(\phi-L)\ge\cos L-\cos\phi\), the latter is at least \(c-1/2+(c(a-d)^2+2adk)/(2BB')\), \(BB'\le r\), and the numerator is at least \(a^2\min(c,k)\). For \(a=0\) retain the bound without the last term. Thus all off-rim endpoints have positive slack, and below \(r=1/3\) all active endpoints do. Actual slack can be strictly larger, including on the rim.

## 2. One common phase, both reserves

Choose an own slot \(C=[s,s+L]\) and adjacent reserve slots \(R_+=[s+L,s+2L]\), \(R_-=[s+2L,s+3L]\) (closed arcs on the same bearing circle). For each mark choose continuous nondecreasing functions \(f_i^\pm:[0,\pi-L]\to[0,\pi-L]\) with \(f_i^-(t)+f_i^+(t)\le t\), e.g. \(((1-\alpha_i)t,\alpha_i t)\). The relatively open **return gate** on \(I_i(1)\) is
\[
G_i=\{x:\ \theta_x\in(s-f_i^-(\lambda_i(x)),\ s+L+f_i^+(\lambda_i(x)))\pmod{3L}\}.
\]

**Exact test.** Avoid phases with same-mark unit pairs in closed slots. For every cross-mark unit pair in either reserve slot, require at least one endpoint in its gate. Then all active traces admit one joint closed five-cover, using only eligible own and the two reserves. No constraint on the number or incidence of returns.

*Proof.* Mark \(i\)'s original own trace is \(I_i(1)\cap C\). Any points it gains in \(G_i\) have safe own interactions. In fact lift their two bearings \(x,y\) to the interval about \(C\), with \(x\) earlier. If at least one point is outside \(C\), the lifted separation is strictly less than
\[
L+f_i^-(\lambda_i(x))+f_i^+(\lambda_i(y))
 \le L+\max(\lambda_i(x),\lambda_i(y)).
\]
The last inequality uses monotonicity on both functions, by evaluating both at the larger slack. The minor separation is at most the lifted one, contradicting a unit edge. If both points were in \(C\), the phase already excludes that unit pair.

To keep traces closed, enlarge no gate past safety. The cross-mark unit pairs in each closed reserve slot form a compact set; each is hit at some endpoint by a relatively open gate. Cover this set by finitely many pair-neighbourhoods, each with one endpoint in an ambient open ball whose closure meets \(I_i(1)\) only inside the gate. Let \(V_i\) be the union of the finitely many chosen balls for mark \(i\). Add \(I_i(1)\cap\overline{V_i}\) to own; keep \(I_i(1)\cap R_\pm\setminus V_i\) in the corresponding reserve. Every slot remains covered including ties. Same-mark pairs in each reserve are safe by the phase; cross-mark unit edges were hit; own interactions were checked even between opposite-side returns. Both reserves are evaluated on their entire marked unions, not separately extended.

**Phase criterion by charged starts.** For an oriented pair \(x\to y\) in marks \(i,j\), lift its minor arc to \([\theta_x,\theta_x+\phi]\), \(\phi\le L\), and write \(d=L-\phi\). A possible reserve start is \(b=\theta_x-a\), \(0\le a\le d\). Its bad starts after/before the own slot are exactly those with respectively
\[
\begin{array}{ll}
 B_+:& a\ge f_i^+(\lambda_x),\quad a+\phi\ge f_j^+(\lambda_y),\\
 B_-:& L-a\ge f_i^-(\lambda_x),\quad d-a\ge f_j^-(\lambda_y).
\end{array}
\]
Use the unions over all actual cross-mark unit pairs in these formulas. In the after-slot the gate reaches from its leading boundary, and in the before-slot it reaches back from the trailing boundary. The other shoulder is disjoint in either case since each reach is \(\le\pi-L<L\). No chord of bearing gap \(>L\) can lie in a closed slot. Thus the forbidden own starts are \((B_+-L)\cup(B_--2L)\). In particular \(|B_+|^*+|B_-|^*<3L\) suffices after excluding null phases. No fixed list is claimed necessary for unrestricted repair.

**Orientation-load corollary.** At each actual short pair put demand \(d=L-\phi\) on the leading \((+)\) and trailing \((-)\) endpoint in its mark. Ignore null seams, as below. Inflate each demand to \(h>d\), with \(h\le\lambda\) at that endpoint. It suffices that any two opposing demands of one mark satisfy \(h_+ +h_-\le\max(\lambda_+,\lambda_-)\). Indeed define \(f_i^+(t)=\sup(\{0\}\cup\{h_+-(\lambda_+-t)_+\})\) and \(f_i^-(t)=t-f_i^+(t)\). Both are continuous nondecreasing: the first is 1-Lipschitz with value zero at zero. At every trailing demand, the opposing inequality gives \(f_i^+(\lambda_-)\le\lambda_- -h_-\). Both outward reaches therefore exceed \(d\); every bad incidence is repaired, in any non-null phase. In particular when each mark only has one orientation, individual slack \(>d\) suffices at any multiplicity. This condition is not automatic: a complementary mixed pair can have an outward endpoint with slack zero.

**Guarded reserve switches.** Alternatively choose \(V_i\) as above, with closures inside the own gates, but leave some reserve conflicts. Write \(E_\pm\) for the two closed reserve unions after these returns. In each \(E_\sigma\), suppose each remaining unit pair meets a copy of one chosen mark \(j_\sigma\) with no unit neighbour in \(E_{-\sigma}\). Switch such endpoints to the other reserve. Compactness of the pair set gives finitely many relatively open switching neighbourhoods in that mark, with closures still avoiding unit edges to \(E_{-\sigma}\). Each incoming switch trace is one mark in one phase slot, hence internally safe. In each final reserve, the unswitched trace now has no unit edge, the incoming trace is safe, and they are jointly safe by the opposite-reserve guard. Use open removal and closed addition as before, so the same witness/limit test applies. This is sufficient, not a restriction on free reassignments.

## 3. Unit seams with two real anchors

Same-mark unit edges in a closed slot, and rim–rim unit edges in it, are null in phase by the [reviewed rim filter](../borsuklong/REVIEW_REQUEST.md#4-joint-adaptive-capacity-theorem-including-the-limit-bridge); see the independent check in [AUDIT.md](AUDIT.md). Additional equality seams can be discarded without an orbit hypothesis.

Call an ordered unit pair \(xy\) with \(\phi=L\) **bracketed** if the actual patch union contains a site with the same \((u,B)\) as \(x\) at the other bearing \(\theta_y\mp L\) from \(y\). The anchor need not be active or share a mark. All such pairs have a null set of closed-sector starts modulo \(L\).

*Proof.* Put \(P_i=(u_i,B_i)\) for the anchor profiles and \(Q_i=(v_i,D_i)\) for the other ends. Write \(F(P,Q)=\|u-v\|^2+B^2+D^2+BD\), so \(F(P_i,Q_i)=1\). Compare two pairs whose lifted \(y\) bearings differ by \(\psi\le\pi/6\). For each crossed comparison choose the real anchor with separation \(L+\psi\) from the other target. Because \(B_i,D_j\ge1/4\) and \(\sin(L+t)\ge1/2\) for \(0\le t\le\pi/6\), compatibility gives \(F(P_i,Q_j)\le 1-\psi/16\) for both crosses. Write \(S_i=B_i+D_i,\ Z_i=B_i-D_i,\ w_i=u_i-v_i,\ X=\|w_1-w_2\|\); \(\Delta\) denotes differences. Subtracting the crossed sum,
\[
\psi/8\le-2\Delta u\cdot\Delta v+\Delta B\Delta D
 \le X^2/2+\big((\Delta S)^2-(\Delta Z)^2\big)/4.
\]
The two equalities are \(\|w_i\|^2+3S_i^2/4+Z_i^2/4=1\). Since \(S_i\ge1/2,\ |Z_i|\le S_i,\ \|w_i\|\le1\), their difference gives \(|\Delta S|\le(8/3)X+|\Delta Z|/3\). Hence \(\psi\le33X^2\).

On each closed bearing chart of length \(\pi/6\), the \(y\) angle is a quadratic-Hölder function of \(w\) on a compact planar domain (compactness includes both real anchors). Such a function has null image: planar non-density points admit ball covers of arbitrarily small total squared radii. At a density point \(p\), for any \(\epsilon>0\) and small enough \(h\), every point of \(B(p,5h)\) is within \(\epsilon h\) of the domain, else a missing ball contradicts density in \(B(p,6h)\). Chain \(O(1/\epsilon)\) such approximants along each segment from \(p\), so the image within \(5h\) has diameter \(O(\epsilon h^2)\). Use a disjoint-ball \(5h\) cover of the density points, bounded total \(h^2\), and let \(\epsilon\downarrow0\). Each bracketed edge starts a closed sector only at \(\theta_y\bmod L\). This uses no synthetic crossed pair.

## 4. Uniformity, strict extension, and remaining implication

**Uniform theorem.** Let the Hausdorff closure of a family of compatible compact marked data in §1 satisfy the exact test or the guarded-switch test of §2 at every limiting datum (the phase condition or charged-start bound may ignore §3 null phases). Then there is a single \(T\in[.999,1)\) for the family's joint five-covers, including exterior and inactive sites. No finite profile count.

Suppose failure at \(T_n\uparrow1\). Extract contacts and compact marks in a fixed \(W\oplus\Pi\), treating empties as isolated. At the limit choose the good phase and open neighbourhoods of §2. Run those same closed-sector/ball rules on \(I_i(T_n)\). A failure in an active trace gives two endpoints **and both same-mark activation witnesses**; extract them in their closed marks. The endpoints lie in \(I_i(1)\) at the limit, incidence persists (closed slots, \(\overline V_i\), and complements of \(V_i\)), and the limiting unit pair contradicts §2. Inactive sites can always take their own colours, since they have no \(\ge T_n\) pair in their marks. Any pair sharing own with frozen exterior is below .999 by the [audited exterior wall](AUDIT.md); no reserve or foreign-colour test against exterior is inferred. This gives a uniform finite margin, and also directly covers compact input; for bounded input apply to the closure and restrict. Below this working radius band one can use the separately reviewed [low-radius result](../../rounds/R111.md), not the wall outside its hypotheses.

**Strict extension.** Zero gates suffice on the class where all closed slots are jointly safe, including the exact limits of the orbit-compatible class. §5 gives an actual full-row datum with three non-completable short active pairs, one in each slot at one phase. No reserve assignment keeping that fan can pass there. Two individual own returns in the *same* phase satisfy all constraints. It is not an all-phase obstruction to the old capacity criterion.

**Still open.** For an arbitrary compact limiting datum, find a phase, own returns and safe joint reserve switches that hit every actual trapped unit pair, or find a more general closed assignment. A cover of all phases by the residual bad starts would obstruct only this gate rule, not free assignments or Open3. No uniform cutoff for unrestricted Open3 or claim about its truth.

## 5. Exact controls

Scale here by \(\sqrt3\) to sphere radius one and unit-edge squared distance \(3\). Contacts have W angles \(0,L,2L\). Use three torus depths \(A=1/2,1/3,1/6\), transverse radius \(B=\sqrt{1-A^2}\), and \(z=2\arctan(1/2000)\). In each block, the horizontal angles of \(x,x',y,y'\) are \((\pi+z,5\pi/3-z,\pi/3-z,5\pi/3+z)\) with strict marks \((2,2,0,0)\). Define \(S(w)=\arccos((-1/2-A^2\cos w)/B^2)\), \(U=S(L-2z), V=S(L+2z), \delta=L-V\). The transverse angles are
\[
kL+\delta/2+(0,-U,V,V-U)\quad (k=0,1,2).
\]
The three prescribed edges in each block are \(xx',xy,yy'\): direct dots are \(-1/2\); both end witnesses have slack \(U-L>\delta\). The middle edge has gap \(V<L\), and rotating \(y\) by \(L\) makes gap \(2L-V>V\), hence an incompatible distance. No proof step needs that rotated point in the datum.

Use own slot \(k=2\). Return \(x\) from slot 0 to owner 2 and \(y\) from slot 1 to owner 0. They are \(\delta/2\) from the adjacent own boundary. Even the symmetric \(f_i^\pm(t)=t/2\) permits both. All leading demands are in mark 2 and trailing in mark 0, so the orientation-load criterion also repairs this datum at any good phase. The witness of each return remains in a reserve; remaining same-colour distances are strictly below one. For all 15 sites, the rational interval [checker](check.py) checks every off-edge dot \(>-1/2\) (including every inter-block pair), actual owner eligibility, strict slot memberships, actual witnesses, and final global colouring at cutoff .999 in both controls. Contacts force the minimal ball and diameter. For \(z=0\), one such \(xx'\) pair lies together on opposite boundaries of the closed own slot and its endpoints are owner ties; the exact unit edge cannot be ignored by picking half-open defaults. For the hinge control, only in block 0 replace the first two horizontal offsets \(+z,-z\) by \(+w,-w\), \(w=2\arctan(1/20000)\); use exact first-witness gap \(S(L-2w)\) and middle gap \(S(L+w+z)\). Both witnesses now lie strictly inside their own slot, so either direct own return for that conflict is pinned. Switch \(x\) to reserve 4 instead, while still returning block 1's \(y\) to own. The checker verifies all pair inequalities and rejects forced fan, missing witness, equal depths and the pinned own return (hinge). The exact dot equalities use the displayed algebra, not interval overlap. [Lean](Returns.lean) checks the split, scalar clearance and simultaneous trace algebra, not the geometry or full compact theorem.
