# ℝ⁶ row 4: the circle blocks anchor fusion, but not every actual loan

Paper proof and exact fixture; fresh review requested. Squared radius \(R^2=3/8\), cutoff \(s=5/32\), [closed branches](../n6row4/REVIEW_REQUEST3.md#1-correct-compact-target). Admissible inputs contain the four contacts, lie in \(\overline B(0,R)\), and have diameter 1. The unrestricted endpoint is not claimed.

## 1. Fixture and the circle inequality

In each of the orthogonal 3-spaces use \(H=(+++,+--,-+-,--+)\) (entries ±1), contacts \(p_i=(H_i/(2\sqrt2),0)\), \(n=H_0/\sqrt3\), \(\alpha=3/100\), \(\beta=201/1000\), \(k=1/7\), \(g=13/100\). The inherited circle is \(C=c+\tfrac12 S(U)\) with

\[
c=(w_0,a n)=(\alpha H_0,\beta H_0),\qquad U=\{(ku,u):u\perp n\},\qquad a=\sqrt3\beta,\quad t_0=|c|^2=.123903.
\]

The three lenders are \((gH_0-v/k,zH_0+v)\), \(z=\beta-\sqrt{519}/50\), for the permutations \(v\) of \((9,9,-18)/500\). Circle points have squared norm \(t_0+1/4=.373903\); their transverse radius in the circle plane is \(\sqrt{49/200}\). Each lender has offset from \(c\) orthogonal to \(U\) of squared length \(3/4\), so is unit to every circle point. Lenders have mutual squared distances \(\le 4(1+k^{-2})|v|^2=.3888\) and squared norms \(<.343\) since \(-.255<z<-.254\). For contact distances use \(|x-p_j|^2=|x|^2+3/8-H_j\cdot w/\sqrt2\): the respective lower bounds for \(H_j\cdot w\) are \(-\alpha-\sqrt{1/75}>-.15\) on the circle and \(-.382\) on the lenders (axial entries are permutations of \((.004,.004,.382)\)). Thus all contact distances are strictly below 1. Both families are high. These estimates also verify the inherited geometry directly.

For any \(y=(w,b)\) with all circle distances \(\le1\), maximize the squared distance over the full radius-\(1/2\) circle. With \(u=P_{n^\perp}b\), \(w_\perp=P_{n^\perp}w\), \(q=n\cdot b\), \(\sigma=\sqrt{49/50}\), \(\delta=R^2-|y|^2\), and \(L=3/4-R^2-t_0\), this gives

\[
 |y-c|^2+|P_U(y-c)|\le3/4,\qquad
 \sigma |u+k w_\perp|\le L+\delta+2a q+2w_0\cdot w.\tag{1}
\]

## 2. No full anchored loan fusion, even after arbitrary ambient motion

**Claim.** No set of diameter 1 in \(\overline B(0,R)\) containing \(C\) can also have a point within \(1/200\) of each of the eight vertices of *any* rigid placement of two orthogonal centred unit tetrahedra. Thus the proposed full 14-point loan, F4, F5 or F6 fusions already fail on their anchors, not on lists. In particular tilting both blocks or slightly desaturating the anchors does not suffice.

**Moment proof.** Let the ideal placed vertices be \(d+x_i\), with \(\sum_i x_i=0\) and \(\sum_i x_i x_i^{\mathsf T}=I_6/2\). The last identity follows because each centred tetrahedron contributes half its 3-plane's orthogonal projector. If the eight matches are within \(\eta=1/200\), averaging \(|d+x_i|^2\le(R+\eta)^2\) yields \(|d|^2\le 2R\eta+\eta^2<(2/25)^2\). Consequently \(.27^2<t:=|c-d|^2<.44^2\), since \(.35<|c|<.36\). Each ideal vertex has all circle distances at most \(1+\eta\), so, by maximizing as in (1),

\[
 |P_U(x_i+d-c)|\le f-t+2(c-d)\cdot x_i,\qquad f=(1+\eta)^2-1/4-R^2.
\]

The right side is nonnegative. Square and sum. The left side is \(1+8|P_U(d-c)|^2\ge1\); the right side is \(8(f-t)^2+2t\), decreasing on \([.27^2,.44^2]\) and \(<1\) already at \(.27^2\). Contradiction. More generally for any centred probability measure on compatible saturated points, with second moment matrix \(M\), (1) gives \(\operatorname{tr}[(P_U-4cc^{\mathsf T})M]\le L^2\). No compatibility between individual anchor proxies beyond their common admissibility is used.

**Single-vertex strengthening with all three lenders.** A compatible purely transverse point \(b=q n+u\) must have \(|b|<61/100\). If \(|b|\ge .61\) and \(q\le0\), the circle inequality requires \(2(a|q|+\sqrt{49/200}|u|)\le 3/4-|b|^2-t_0\), impossible since \(\min(a,\sqrt{49/200})>1/3\). If \(0<q\le .34\), (1) requires \(\sqrt{(49/50)(.61^2-.34^2)}\le3/4-.61^2-t_0+2a(.34)\); the inequality is strictly reversed even replacing \(a\) on the right by .349. Thus \(q>.34\). The averaged squared distance to the lenders is \(|b|^2+|h(v)|^2+2(-\sqrt3 z)q\), since their tangential shifts sum to zero and their norms agree. With \(-\sqrt3 z>.439\) and \(|h(v)|^2>.341448\), this exceeds 1. So even one purely transverse saturated lender cannot be added, no matter its direction.

## 3. Uniform direct-edge clearance in every opposite-axis roll

**Claim.** For every admissible extension containing \(C\) (lenders unnecessary), every opposite-axis frame, i.e. recycler \(-n\) and arbitrary roll, excludes same-contact recycled pairs at squared distance \(\ge99/100\), including ties.

In a recycled cone, \(q\le-|u|/(2\sqrt2)\). Indeed the three dedicated sites have longitudinal coordinate \(1/3\) and planar norms \(2\sqrt2/3\), with azimuths 120° apart. The largest planar dot is at least half the planar norm times \(|u|\); compare its score with \(-q\). Thus (1), the reverse triangle inequality and orthogonality \(w_0\parallel n\) in the axial coordinates give

\[
 (\sigma+a/\sqrt2)|u|\le L+\delta+2w_0\cdot w+\sigma |k| |w_\perp| \le L+\delta+\sqrt{4|w_0|^2+\sigma^2k^2}\,R.
\]

Using \(\sigma+a/\sqrt2>1.235\), the resulting bound is \(|u|<.291+.81\delta\). Also \(|u|^2\le (8/9)(R^2-\delta)\) since \(q^2\ge |u|^2/8\). For two recycled points let \(D=\delta+\epsilon\). Their axial coordinates have a common nearest contact so the reviewed [pair identity](../n6row4/REVIEW_REQUEST.md#1-two-exact-pair-inequalities) bounds the squared distance by \(1-(1+4D-2D^2)/6-2 b\cdot b'\). By \(q,q'\le0\), \(-2 b\cdot b'\le(7/4)|u||u'|\). The preceding bounds and AM–GM give the two upper bounds

\[
 -2 b\cdot b'\le (7/4)(.291+.81D/2)^2,\qquad -2 b\cdot b'\le 7/12-(7/9)D.
\]

For \(D\in[0,8/25]\), the difference of the lower defect term and the first upper bound is concave; at both endpoints it exceeds \(1/100\). For \(D\in[8/25,3/4]\) the difference with the second bound is increasing, and it exceeds \(1/100\) at \(8/25\). This proves the claim. Other pairs involving a shared low contact are already safe by the reviewed low-height bound (a different squared cap \(997/1000\)). All these bounds extend directly to compact inputs and to closures. They control forced/recycled endpoints only, not implied contact choices.

## 4. Exact compact extension: both endpoints of a dedicated edge need an actual check

**Claim.** There is a compact extension in which, in the specific opposite-axis frame with sites proportional to \(-H_j\), a dedicated unit edge has same-nearest unit neighbours at **both** endpoints, one strictly recycled. Thus neither “dedicated edges miss the recycled borrowers” nor “dedicate every branch incident to a same-contact unit edge, then use contacts on the rest” suffices for that frame. The four-point extension itself has a closed cover there.

Use the coordinates and lists in [MINIMAL_FAILURES.md](MINIMAL_FAILURES.md). `check.py` does rational stereographic normalization (unit lengths by identity), verifies all branch inequalities and all pair lengths including every circle point via (1). It checks every addition–lender pair with outward bounds on \(z\), plus contacts using \(1/\sqrt2<5/7\). All cross distances from additions to the inherited module are strictly less than 1. The three new unit edges form the path \(a'\! - x - y - b'\). Recycled \(b'\) forces \(y\) to dedicate; \(x\) must contact 1; \(a'\) must dedicate in the third cone. This is the unique list assignment on those four points; in particular the two forced steps after the initial deletion matter. The remaining circle goes to its branch dedicated colours: it is strictly outside the recycled cone, and planar antipodes cannot share a closed 120° dedicated sector. All original lenders are strictly recycled (compare their site scores, using \(-4z>|H_j||v|\)) and use their contact branches. Their mutual distances are already subunit and the contact–lender and contact–circle distances strict. These compact branch parts together with the four repaired sites give a closed cover. The exact failed subrules survive at every threshold \(T<1\); a repair is asserted with an input-dependent margin, not at every such \(T\).

**Replay.** From repo root: `export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`; `bash .scratch/memcap.sh 290 12 uv run --no-project --with numpy python -O Borsuk/agents/n6cov5/check.py` (PASS). Append `--mutate`, shortening \(xa'\) only at its incident endpoint, and require `missing unit edge 0-2` (exit 1).

**Still missing.** Even when \(C\) is present, no roll-selection lemma excludes mutually reachable opposite literals after **positive enlargement** on all compatible residue branches. The direct threshold and passive-circle removal do not exclude alternating paths between residue points. No all-frame blocker is certified, nor is the full unrestricted implication proved. No reduction of general inputs to the circle subclass is asserted.
