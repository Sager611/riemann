# ℝ⁶ row 4: original loans clear one wave; no single longitudinal cut

Fresh review requested. Same inherited compact module and notation as [RR1 §1](REVIEW_REQUEST.md#1-fixture-and-the-circle-inequality), including its full radius-1/2 circle, its three lenses and the four contacts. Use an opposite-axis frame (recycler \(-n\)); write \(q=n\cdot b\), \(u=P_{n^\perp}b\), \(\rho=|u|\). `[R1]` gives a common squared cap \(<99/100\) for same-contact pairs both recycled in **any** such roll. Everything here concerns the flexible guard, not a seven-colouring obstruction.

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

**Replay:** `export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`; `bash .scratch/memcap.sh 290 12 uv run --no-project --with numpy python -O Borsuk/agents/n6cov5/cuts_check.py`. Append `--mutate` to shorten the contact unit edge; require `missing prescribed edge 0-1` (exit 1).

**Missing.** Control actual loans from the *added* recycled branches and longer alternating paths, or exhibit an exact incompatible one. The original lenses alone no longer explain a first-wave conflict; a longitudinal threshold cannot replace list propagation. The unrestricted endpoint also allows inputs without this circle, for which the longitudinal widths used here do not apply.
