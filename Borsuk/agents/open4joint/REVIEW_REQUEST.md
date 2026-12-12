# Open4: one moving side-3 pair cannot return on E

**Claim for review (exact, full closed band; fixed scaffold).** Let squared radius \(r\in[L,R]=[69/200,173/500]\), \(T=9999/10000\), and \(s=T^2\). Start with fixture E below. Adjoin at most two distinct points \(v,w\) of continued c26 side 3 inside its circumball, with \(z\le1/2\) and every distance at most 1. Neither point's position is fixed. The far graph (squared distance **strictly** greater than \(s\)) has an independent cover of its same-side edges. In particular, if \(Dv\) is far, the preserved path \(\neg D\leadsto D\) cannot acquire a return \(D\leadsto\neg D\). The same certificate works with points on the ball boundary in the prescribed frame; no claim about new contact selections in that extension.

## Data and retained control

Write \(S(t)=(2t,1-|t|^2)/(1+|t|^2)\) and \(H_n(x)=x-2(n\cdot x)n/|n|^2\). Divide each integer row here by 10000 before use. Set \(q_i=(S(t_i),0)\) for \(t_i=(-11485,-6687),(16198,-6926),(-839,9547),(652,550)\), and \(h_i=\rho q_i\), \(\rho=\sqrt r\). Take

- \(A=(-3936,2193,-2388,-2850)\), \(P=(-634,1011,2693,-5045)\);
- \(u=S(8148,-4694,4216)\), \(n=e_1-u\), \(m=(0,2343,3139,-3030)\);
- \(B=A+u\), \(C=A+H_n(e_1/2+H_m((0,1,1,1)/2))\), \(D=A+S(2281,-3299,2040)\).

[Fixture E, §E](../xmid4/REVIEW_REQUEST2.md) verifies the nine-point data: unit pairs \(AB,AC,AD,BC\), all other pairs below \(T\), four strict-interior payload points plus \(P\), four affinely independent contacts, weights \(>21/100\), facet distances \(>7/50\). The distinct defect order is \(13,03,12,02,01,23\); the canonical permutation is unique. Heights of E are \(\le1/2\), and \(P_z<-1/2\) forces the sign. These tests and attained unit diameter persist for the stated inputs. The weighted mean of squared distances from any centre \(c\) to \(h_i\) is \(r+|c|^2\), proving the smallest enclosing ball is unchanged. With interior additions the contacts themselves are unchanged.

For row \((c_{j1},c_{j2},c_{j3},\beta_j,a_j)\) from the exact [c26 sites](../t4dep/aws/band0365/c26.in), set \(\ell_j(x)=-\rho\sum_{k=1}^3c_{jk}(q_k-q_0)\cdot x+\beta_j z+a_j\). Compare only \(j=1,2,3,4\), least index wins ties. The strict labels of \((A,B,C,D,P,h_0,h_1,h_2,h_3)\) are \((1,4,4,1,4,1,2,3,4)\). The checker compares endpoint scores at \(\rho\in\{587/1000,589/1000\}\), bracketing the entire radius band. Score differences for the fixed payload are affine in \(\rho\), and those at \(h_i\) affine in \(\rho^2\).

Negative control: [the fixed tip](../xmid4/REVIEW_REQUEST3.md#h-one-bridge-continuation-1335-brief) \(v_0=(-377073,5470956,27343,-924575)/10^7\) has only the new far edge \(Dv_0\); \(\{C,D\}\) repairs it. Its independent \(39/50\) squared bound on same-side mates is replayed unchanged, not applied to moving \(v,w\).

## Geometry

Write \(\ell_3-\ell_j=g_j\cdot x+b_j\) for \(j=1,2\). Every side-3 point has \(g_j\cdot x\ge-b_j\), even at ties. All endpoint norm comparisons below use convexity of the squared norm of a vector affine in \(\rho\).

1. **No XOR to the contact on side 3.** \(e_2=h_2-(g_1+g_2)/2\) has \(|e_2|<1/10\) at both scale endpoints. Thus \(|x-h_2|^2\le2R+b_1+b_2+2(59/100)/10<s\) for any new side-3 point \(x\).
2. **Two bad sets.** Let \(U\) be the added points far from \(D\), and \(W\) those far from both \(B,C\). A far pair in \(U\) would make a far triangle with \(D\), impossible: its distance-square sum is \(3(|D|^2+|v|^2+|w|^2)-|D+v+w|^2\le3(27/100+2R)<3s\). A far pair in \(W\) is impossible by the common-far-neighbour bound (§G). Explicitly, put \(m=(B+C)/2\), \(k=s/2-R\), \(a=k^2/(R-s/4)\). Then \(k>0\), \(|m|^2\le R-s/4\), and \(m\cdot w<-k\) for \(w\in W\). Thus if \(W\) is nonempty, \(m\ne0\); all its points and \(A\) lie in the ball centred at \(-km/|m|^2\) of squared radius \(\le R-a\). In particular \(|w|^2>a\) and \(|w-A|^2\le4(R-a)<2/5<s\).
3. **No far edge from \(U\) to \(W\).** For \(w\in W\), \(B\cdot w,C\cdot w<-k\), and \(-h_3\cdot w\le(1-r-|w|^2)/2<(1-L-a)/2\) by compatibility with contact \(h_3\). Use \((\lambda,\mu,\nu,\tau)=(5/8,29/25,7/16,57/100)\). The endpoint certificate verifies \(|e|<1/200\) for \(e=D-\lambda B-\mu C+\nu g_1+\tau h_3\). Since \(|w-A|^2<2/5\), \(e\cdot w<(59/100+16/25)/200\). Consequently
   \[
   D\cdot w<-(\lambda+\mu)k+\nu b_1+\tau(1-L-a)/2+(59/100+16/25)/200<-3/20.
   \]
   In contrast, if \(v\in U\) is also far from \(w\), \(-v\cdot(D+w)>\delta=s-(27/100+3R)/2>0\). If \(D\cdot w\le-7/50\), Cauchy gives \(\delta^2<R(27/100+R-7/25)\), contrary to the checked inequality in the other direction. This requires \(D\cdot w>-7/50\), contradicting \(<-3/20\).

## Paths and repair

A positive literal means cap membership. Every far edge \(xy\) gives \(x\to\neg y\) and \(y\to\neg x\). A same-side edge also gives \(\neg x\to y\) and \(\neg y\to x\). The forced-in path is \(\neg D\xrightarrow{AD} A\xrightarrow{AB}\neg B\xrightarrow{BC} C\xrightarrow{AC}\neg A\xrightarrow{AD} D\); \(AD\) on side 1 and \(BC\) on side 4 are XORs, \(AB,AC\) cross sides.

When \(Dv\) is far, §H says that restoring it to a satisfiable deleted system can only contradict if both endpoints were forced in. By (1), if \(vw\) is not far, \(v\) can stay out. If \(vw\) is far (side-3 XOR), excluding \(v\) requires selecting \(w\), separately from the original choices \(D\) and either \(B\) or \(C\). The only conflicts with this selection are:

- \(wD\) far: \(D\xrightarrow{Dv}\neg v\xrightarrow{vw} w\xrightarrow{wD}\neg D\) (cross, XOR, cross). Excluded by (2) for \(U\).
- \(wB,wC\) both far: \(D\xrightarrow{Dv}\neg v\xrightarrow{vw}w\xrightarrow{wB}\neg B\xrightarrow{BC}C\xrightarrow{wC}\neg w\xrightarrow{vw}v\xrightarrow{Dv}\neg D\) (only \(vw,BC\) XOR). Excluded by (3).

Indeed \(U\cup W\) is independent by (2–3). For any far \(vw\), select an endpoint outside \(U\cup W\), together with \(D\) and a nonfar choice from \(B,C\). Otherwise select \(\{C,D\}\). There are no other same-side far edges; all selected pairs are nonfar. This is a minimum cardinality cap (one vertex per disjoint same-side edge). The full formula is satisfiable, so deletion alone cannot force both ends of a bridge and no contradictory cycle exists on this input family.

**Replay:** `python -B -O Borsuk/agents/open4joint/check_joint.py` from the repository root. Rational endpoint and scalar comparisons; deleting the \(h_3\) term fails the intended residual check. Near-threshold equality is nonfar. No optimizer output is proof evidence.

**Scope:** Uniform diameter \(\le T\) for the five fixed-side-plus-cap classes on these finite sets (hence compact instances). No transfer to general compact sets: no bound on further same-side points, other labels, or moving the forcing scaffold. A changed retry must move the scaffold or change the return shape; for the shared-guard shape on a moved scaffold, first test the necessary common-far inequality in §3 against the new contact/score bound. No Open4 or selector-wide closure.
