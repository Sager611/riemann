# ℝ⁶ row 4: original loans clear one wave; no single longitudinal cut

Fresh review requested. Same inherited compact module and notation as [RR1 §1](REVIEW_REQUEST.md#1-fixture-and-the-circle-inequality), including its full radius-1/2 circle, its three lenses and the four contacts. Use an opposite-axis frame (recycler \(-n\)); write \(q=n\cdot b\), \(u=P_{n^\perp}b\), \(\rho=|u|\). RR1 §3 gives a common squared cap \(<99/100\) for same-contact pairs both recycled in **any** such roll. Everything here concerns the flexible guard, not a seven-colouring obstruction.

## 1. A uniform cap for original-lender borrowers

**Claim.** In every opposite-axis roll, two compatible points in a common dedicated cone with a shared nearest contact and both \(q\ge 7/50\) have squared distance \(<199/200\). Any point of a compatible set sharing a nearest contact with one of the original lenses and at squared distance \(\ge199/200\) from it has \(q>7/50\). Thus there is no unit dedicated edge between two borrowers from the three original lenses, even if the two lendings use different lenses. These lenses have the same strict nearest contact 0, so their actual borrowers share label 0. This clears the original-lender three-site test and the original-lender four-site fork with a common margin, not forks from arbitrary recycled points.

**Bounds.** Put \(D=\delta+\epsilon\) for a pair's radius defects, \(F(D)=(1+4D-2D^2)/6\), and \(c_*=7/50\). The [same-contact estimate](../n6row4/REVIEW_REQUEST.md#1-two-exact-pair-inequalities) gives squared distance \(\le1-F(D)-2b\cdot b'\). The longitudinal coordinate of an original lens is \(-h\) with \(0<h<.442\); its \(\rho<.045\), and its defect \(>.032\). For \(q\le c_*\) the squared contact-pair distance to such a lens is at most

\[
 1-F(.032)+2(.442c_*+.045\cdot .613)<199/200.
\]

Here \(R<.613\) and \(F\) is increasing on \([0,3/4]\). This proves the borrower claim.

For any point with \(q\ge c_*\), (1) of RR1 and the same orthogonal Cauchy bound used there give

\[
 \sigma\rho \le L+\delta+2a q+\sqrt{4|w_0|^2+\sigma^2 k^2}\,|w|,
 \qquad \rho<.365+.707q+1.012\delta.\tag{1}
\]

If \(\rho\ge .36\), then \(|w|^2\le R^2-.36^2-c_*^2<.476^2\), so replace .365 by .339. These rational upper bounds use \(\sigma>.989,\ a<.349,\ \sqrt{4|w_0|^2+\sigma^2 k^2}<.176\). Inside a common dedicated cone, the planar angle bound 120° gives \(-2b\cdot b'\le\rho\rho'-2qq'\); this includes vanishing planar projections and closed sector ties. Bound this last expression as follows:

| Case | Upper bound for \(\rho\rho'-2qq'\) |
|---|---|
| \(D\ge c_*\) | \(R^2-D/2-3c_*^2\), using \(\rho\rho'\le(\rho^2+\rho'^2)/2\) and the norm limits. |
| \(D\le c_*\), one \(\rho\le.36\) | \(.36(.365+1.012D)+(.36\cdot.707-2c_*)c_*\), using (1) for the other point and its coefficient of \(q'\) negative. |
| \(D\le c_*\), both \(\rho\ge.36\), some \(q\ge.33\) | \(.517(.339+1.012D)+(.517\cdot.707-.66)c_*\), since that point has \(\rho<.517\). |
| \(D\le c_*\), both \(\rho\ge.36\), both \(c_*\le q\le.33\) | \(M+1.012(.339+.707\cdot.33)D+(1.012D)^2/4\), with \(M=\max_{p,q\in\{c_*,.33\}}(.339+.707p)(.339+.707q)-2pq\). Bilinear base takes its maximum at a corner; the defect cross term uses \(4\delta\epsilon\le D^2\). |

Each upper bound is below \(F(D)-1/200\): in the first line use monotonicity and test \(D=c_*\); in the last three use concavity of the difference and test \(D=0,c_*\). `cuts_check.py` checks these rational comparisons. The caps hold on closed branches for arbitrary compact compatible inputs and their positive enlargements sufficiently small for the strict gap: a pair in an enlargement of a unit edge is at distance at least \(1-2\eta\). There is no covering conclusion for the whole residue.

## 2. A single admissible four-site addition defeats every scalar cut in one roll

**Claim.** In the opposite-axis alignment with sites \(-H_j\), the rule “among eligible high dedicated branches use contact for \(q\le t\) and otherwise dedicate” fails for all real \(t\), even chosen per input, at every \(T<1\). Low and recycled branches remain forced as usual. This does not bar the full list rule even in the same roll.

Append the four rational sites from [MINIMAL_FAILURES.md](MINIMAL_FAILURES.md#two-pairs-defeat-one-longitudinal-cut). They are all high with strict labels, with \(q<.10\) at the same-contact unit pair and \(q>.17\) at the same-dedicated unit pair. For \(t\ge .17\) the first pair both contact; for \(t<.17\) the second pair both dedicate. No tie affects the failed pair. The pairs coexist: all other new-to-new distances are subunit, and all cross distances to each contact, the **full circle** via the support inequality, and all three original lenses are strictly below 1 by the rational replay. A closed full-list repair dedicates the first pair in distinct cones and contacts the second pair with distinct labels. The original module keeps its cover by the reviewed opposite-axis rule; compactness and the strict cross distances give an input-dependent margin. The alignment is fixed in this barrier; it is not an obstruction to all rolls or all axes.

**Replay:** `python -O Borsuk/agents/n6cov5/cuts_check.py` (requires numpy). Append `--mutate` to shorten the contact unit edge; require `missing prescribed edge 0-1` (exit 1).

## 3. Exact exclusion of every same-contact borrower triangle

**Claim.** With the full module present, in **every** opposite-axis roll, there is no unit triangle \(x,y,h\) in which the two borrowers \(x,y\) share a closed dedicated cone, \(h\) is recycled, and **one** contact is a nearest maximizer of all three. This includes an arbitrary added lender with that contact branch. It persists at a uniform subunit threshold and under sufficiently small positive branch enlargements. The contact hypothesis matters: a recycled point tied at two distinct maxima contributes two branch copies; this claim does not exclude a triangle whose borrowers use different contact labels.

**Axial lower bound.** Write \(d_i=R^2-|x_i|^2\), \(D=\sum_i d_i\le1/8\), using the unit triangle's mean squared norm \(1/3+|m|^2\) about 0 (\(m\) its centroid). In the [shifted contact identity](../n6row4/REVIEW_REQUEST.md#1-two-exact-pair-inequalities), each normalized \(A_i=(\lambda_i+d_i\mathbf1)/(1+4d_i)\) is a mixture of uniforms on subsets containing the common maximizer. The sum of the three pairwise products is separately affine; testing the \(8^3\) triples of such uniforms gives minimum \(2/3\) (`cuts_check.py`). Each individual dot is at least \(1/6\). Expanding the shifted identity on a unit triangle therefore gives

\[
 -2\sum_{i<j} b_i\cdot b_j
  = \sum_{i<j}\big[(1+4d_i)(1+4d_j)A_i\cdot A_j-4d_i d_j\big]
  \ge B(D):=2/3+4D/3-4D^2/9.\tag{2}
\]

Use \(\sum_{i<j}d_i d_j\le D^2/3\) in the last step.

**Longitudinal and planar upper bounds.** Use \(p,q\) for the two borrower longitudinal coordinates, and \(-s\le0\) for the lender's. If \(r,u,v\) are the three transverse planar norms, the 120° bound implies the borrowers' planar sum has norm at least \(\ell=\sqrt{r^2+u^2-ru}\). The left side of (2) is bounded above by

\[
 P(p,q,s)+G(r,u,v),\quad P=2s(p+q)-2pq,\quad G=r^2+u^2+v^2-(\ell-v)_+^2.\tag{3}
\]

For a point with longitudinal coordinate \(t\), defect \(d\) and planar radius \(r'\), (1) of RR1 implies the scalar constraints

\[
 r'^2+t^2+d\le R^2,\qquad \sigma r'\le L+d+2at+\kappa\sqrt{R^2-d-t^2-r'^2},\quad \kappa=\sqrt{.0308}.
\tag{4}
\]

A dedicated branch also satisfies \(t\ge-r'/\sqrt2\), by comparison with the recycled site, so \(t\ge-\sqrt{1/8}>-.354\). For the recycler \(v\le2\sqrt2 s\) by RR1. The borrower upper cut \(t<.57\) follows from the original three lenders. A unit triangle vertex has \(|x|\ge (\sqrt3-1/\sqrt2)/2\), because \(|2x-y-z|=\sqrt3\), \(|y+z|\le1/\sqrt2\). Thus \(|x|^2>.262\); for \(t\ge.57\) also \(|w|<.224\). The average squared distance to the original lenders is at least \(.262+.341448+.878(.57)-.451(.224)>1\) (the negative axial cross term bounded by \(2\sqrt3 g|w|<.451|w|\)). This uses actual compatibility with all three lenses.

**Eliminate borrower defects.** For a borrower, reducing its planar norm to \((r'-d/\sigma)_+\) makes (4) hold at defect zero with the same \(t\). If the result is positive, subtract \(d\) from the left inequality and use the increased radicand. If it is zero, use \(L+2at>0\) for \(t\ge-.354\). The function \(G\) is nondecreasing and coordinatewise \(2R\)-Lipschitz on \([0,R]^3\): for \(\ell\le v\) it is the sum of three squares; for \(\ell\ge v\) it is \(ru+2v\ell\), with \(r\)-derivative \((1-v/\ell)u+2(v/\ell)r\), symmetric \(u\)-derivative, and \(v\)-derivative \(2\ell\le2\max(r,u)\). Continuity gives the bound at the seams. Dropping the two borrower defects in (3) thus costs at most \((2R/\sigma)(D-d_h)<1.24(D-d_h)\) if their total defect is positive, zero otherwise. Since \(B(D)-B(d_h)\ge(11/9)(D-d_h)\), the net loss is at most \((1.24-11/9)/8=1/450\).

**Exact box check.** `triangle_bound.c` covers \((p,q,s,d_h)\in[-.354,.57]^2\times[0,.613]\times[0,1/8]\), using symmetry \(p\le q\). On each box it computes integer outward upper radii \(r_0,u_0\) from (4) at borrower defect zero, and \(v\) with lender defect in its current interval, intersected with the recycler width. A negative-q borrower needs at least \(\sigma(\sqrt2(-q)-r_0)_+\) of defect; the analogous condition for the other borrower gives the joint rejection if these lower bounds exceed \(1/8-\min d_h\). The check then upper bounds \(P\) at corners (multiaffine) and \(G\) at upper radii. `width` uses bisection with the upper norm radicand, \(\sigma\) rounded down, \(\kappa\) up, and both endpoints for the sign of \(2at\). Every root is corrected to an integer floor before use (add 1 for an upper bound). If an outward radius exceeds \(R\) by rounding, monotonicity of \(G\) still holds on all nonnegative radii; the Lipschitz step only uses actual radii. A box is decided only if infeasible or its upper (3) is strictly below \(B(\min d_h)-1/450\). Bounds use integer scale \(10^6\), squared scale \(10^{12}\); even the joint-defect product is below \(1.1\cdot10^{18}<2^{63}-1\). Splits cover both closed half boxes, and a stop without a bound rejects. Replay certifies 27,619 nodes; the mutation (increase required gap to 1/30) rejects an unresolved unit box. This contradicts (2) in all stated branches. Compactness of the closed triple/roll space upgrades the excluded unit triangle to a common subunit threshold for these triples, and enlargements of exact unit edges have distances at least \(1-2\eta\). No bound on paths of other shapes is implied.

**Replay:** from repo root, `f=Borsuk/agents/n6cov5; clang -std=c11 -O2 -DNDEBUG -Wall -Wextra -Wconversion -Werror -pedantic -o "$f/.triangle-bound" "$f/triangle_bound.c" -lm`; run `"$f/.triangle-bound"`, then repeat with `--mutate`. Normal PASS, mutant `unresolved box` (exit 1). Do not keep the executable.

## 4. The remaining triangle necessarily uses two tied contact branches

**Additional cut.** Any compatible opposite-axis recycled point tied at two contact maxima has defect \(d>1/100\). Indeed its normalized shifted axial profile has maximum \(\le1/2\), so squared norm \(\le1/2\). As \(|\lambda+d\mathbf1|^2=1+4d^2-2|b|^2\), this gives \(|b|^2\ge 1/4-2d-2d^2\). With \(s=-q\), the recycler gives \(s\ge|b|/3\), hence \(|b|-s\le\rho/\sqrt2\). Therefore \(\sigma\rho+2as\ge2a|b|\) since \(\sigma>\sqrt2 a\). If \(d\le.01\), then \(|b|>.479\), \(|w|<.368\), and (4) would require \(2(.348)(.479)<L+.01+.176(.368)\), the reverse of the exact comparison. A saturated virtual lens cannot implement this tied-hub fork.

**Still missing.** In every opposite-axis roll, an actual single-lender triangle must use *two distinct tied branches of an added recycler* with defect \(>1/100\). The actual joint placement of two different nearest-contact profiles, that tied hub and a common dedicated unit edge is open. For distinct labels the prefix-sum minimum in (2) drops to \(1/2\): test uniforms containing the first label, the second label, and both at the hub, respectively. The scalar relaxation survives exactly: take \((p,q,s)=(.2385,.2385,.472)\), planar radii \((.474,.474,0)\), planar borrower sum norm .478 and defects \((.0005,.0005,.014)\). The norm identities fix the axial lengths and the dedicated unit midpoint fixes the axial borrower sum length. `cuts_check.py:distinct_scalar` checks (4), the two cross-edge budgets, the dedicated and axial-drag inequalities, averaged lenses and the centroid bound with rational intervals. This is only a tuple of scalar allowances; it does not supply the simultaneous axial directions or the individual lender constraints, so there is no actual placement or list obstruction. Longer paths, two independent recycled lenders, and inputs without the circle remain open. The exact subrule failure in §2 is not a failed frame.
