# ℝ⁶ row 4: long forced paths exist; one-branch triangles do not

Fresh review requested. At squared radius 3/8 and cutoff 5/32, keep the full inherited circle, all three lenses and the four contacts. Opposite-axis rolls recycle along the negative circle axis. Two exact extensions refute automatic clearance in these rolls, one requiring all five edges of an alternating path. Both escape at roll zero. A third extension already has four forced steps at roll zero, but remains colourable. In every opposite-axis roll, an intrinsic unit triangle on one common dedicated branch is impossible. No all-frame obstruction or endpoint settlement is claimed.

## 1. Exact path certificates

Use identical Cartesian coordinate charts for the axial 3-plane and its transverse complement. Set \(H=(+++,+--,-+-,--+)\) with entries ±1, \(p_i=(H_i/(2\sqrt2),0)\), \(n=H_0/\sqrt3\). The inherited module has the radius-1/2 circle centred at \(c=(.03H_0,.201H_0)\), with direction plane \(U=\{(u/7,u):u\perp n\}\). Its three lenses are \((.13H_0-7v,zH_0+v)\) with \(z=.201-\sqrt{519}/50\) and \(v\) a permutation of \((9,9,-18)/500\). Admissibility and the closed module cover using dedicated colours on the circle and contact colours on the lenses in every opposite-axis roll are [inherited](../n6cov4/REVIEW_REQUEST2.md#4-passive-circle-lemma-for-arbitrary-compatible-inputs); the lenses are strictly recycled in every roll by the bounds of [§3 there](../n6cov4/REVIEW_REQUEST2.md#3-why-fusing-these-modules-cannot-kill-every-frame).

Use the exact rational coordinates and repairs in [MINIMAL_FAILURES.md](MINIMAL_FAILURES.md). Each seed chain places its first point at the first seed and puts the stereographic image of the next seed difference on the previous point. That image has norm one because \(4|t|^2+(1-|t|^2)^2=(1+|t|^2)^2\). There are no other unit pairs on the additions, and all cross-distances to the module and contacts are strictly subunit. The checker verifies these finite rational comparisons as follows:

- Norm, height and nonedge squares are rational. The contact square is \(|x|^2+3/8-H_j\cdot w/\sqrt2\) for \(x=(w,b)\); check at both rational endpoints enclosing \(1/\sqrt2\).
- Maximal squared distance to the **entire** circle is \(|x-c|^2+1/4+|P_U(x-c)|\). With \(m=3/4-|x-c|^2\), check \(m>0\) and \(m^2>(49/50)|P_{n^\perp}(b+w/7)|^2\). This is equivalent to the strict circle bound because \(P_U c=0\) and \(|P_U x|=\sqrt{49/50}|P_{n^\perp}(b+w/7)|\).
- The lens square is convex in \(z\), so both rational enclosing endpoints suffice for each actual lens. Square-root enclosures are checked by integer squares.
- Roll zero uses sites \(-H_j\) up to common normalization. For ±60°, apply \(v\mapsto [v\pm H_0\times v+(H_0\cdot v)H_0/3]/2\). The checker verifies the tetrahedral Gram matrix and the exact score maxima, including the tie in the good frame of the six-site path.

The four-site chain has lists `C₀ | C₀,D₁ | C₂,D₁ | C₂` at −60°: the terminal lenders delete the two distinct contact options and the central unit edge prohibits both dedicated choices. The six-site chain at +60° has lists `C₀ | C₀,D₁ | C₁,D₁ | C₁,D₃ | C₂,D₃ | C₂`. It has one consecutive `C–D–C–D–C` conflict path using three distinct contacts, where the two terminal branches are forced. The forced first contact deletes the second site's contact, and the alternating deletions end at the other terminal's sole contact. Any single site deletion separates the path into pieces assignable starting at their own terminal (explicit repairs in MINIMAL_FAILURES). Hence a rule that only searches shorter contradictory subinputs or paths would miss this strict failure, even though it has no extra exact unit edges touching the additions. The five-site prefix at roll zero has four forced steps, including two dedicated edges; its terminal can still contact. This refutes a bound of one dedicated edge on propagation in that roll, not a bound on contradictions there.

The two failures persist in open frame neighbourhoods and at every threshold less than 1 because all their labels are strict and the conflict edges unit. For either compact input the canonical-roll assignments, including both copies of the tied site of the six-site chain, are closed parts. Their monochromatic unit edges are absent, and the strict cross-distances preserve the original module cover. Compactness gives diameter <1, so enlargement less than half that gap works. Likewise the finitely many single-deletion repairs give one subunit margin for all proper subinputs of each failing core at its bad roll, with the module retained. These input-specific statements do not assert a uniform selector.

## 2. A transverse cap excludes all dedicated one-branch unit triangles

**Claim.** In every opposite-axis roll, no three compatible points sharing one nearest contact and one closed dedicated cone are mutually unit. This includes ties. There is one subunit threshold for this motif over all such rolls and compatible inputs, and the exclusion survives sufficiently small positive enlargement.

Write \(b=qn+u\), \(r=|u|\), \(R^2=3/8\), \(d=R^2-|x|^2\). Let \(t\) be the unit planar site direction of the common dedicated cone, \(z_t=t\cdot u\). Dedicated comparisons give \(z_t\ge r/2\) from the 120° sector, and \(z_t\ge-\sqrt2 q\) by comparison with the recycler. Thus \(q>-.354\) by \(q^2+r^2\le R^2\). In fact every compatible point has \(q<.55\): if \(q\ge.55\), then \(|x|^2\ge .55^2\), \(|w|<.27\). The average squared distance to the original lenses is greater than \(.55^2+.341448+.878(.55)-.451(.27)>1\). Here their squared norms exceed .341448, and their mean axial and transverse parts are \(.13H_0\) and \(zH_0\) respectively, with \(-.255<z<-.254\).

The circle support inequality gives (orthogonal Cauchy–Schwarz on the axial terms)
\[
\sigma r\le L+d+2a q+\kappa\sqrt{3/8-d-q^2-r^2},\quad
\sigma=\sqrt{.98},\ L=.251097,\ a=.201\sqrt3,\ \kappa=\sqrt{.0308}.
\]
For a unit triangle the sum \(D\) of its three defects is at most 1/8, since the average squared norm of a unit triangle about the origin is \(1/3\) plus the squared centroid norm. Put \(r'=(r-1.012d)_+\). It satisfies the displayed scalar inequality with defect zero: if positive, subtract \(1.012\sigma d\ge d\) and increase the radicand; if zero, \(L+2a q>0\) on the stated range. Consequently \(r'<.363+.705q\) for \(q\ge0\), and \(r'<.363+.702q\) otherwise (use \(R<.613\)). Also \(r'<.51\): the defect-zero right side is at most \(L+\sqrt{4a^2+\kappa^2}\sqrt{3/8-r'^2}\), strictly less than \(\sigma r'\) at \(.51\) and thereafter. The same radius bound before shrinking gives \(r<.363+1.012d\) for \(q<0\).

Use the common translated centre \(m=.25 n+.27t\). Define
\[
f(q,r)=(q-.25)^2+r^2-.54\max(r/2,-\sqrt2 q)+.27^2.
\]
Then \(|b-m|^2\le f(q,r)\le f(q,r')+d\). For \(q\ge0\), the derivative in \(r\) has upper bound \(2R-.27\) and \(1.012(2R-.27)<1\). For \(q<0\) the max term is nondecreasing, so the increase is bounded by \(2r(r-r')\le 2(.363+1.012/8)1.012d<d\) when \(d>0\), and is zero otherwise.

Here is the entire scalar estimate \(f(q,r')<.215\); the checker verifies the rational endpoint comparisons.

| q range | Upper envelope |
|---|---|
| [0,.11] | \((q-.25)^2\le.25^2\); convex quadratic in \(r'\) on \([0,.363+.705(.11)]\). |
| [.11,.39] | \((q-.25)^2\le.14^2\); use \(0\le r'\le.51\). |
| [.39,.55] | Check radial endpoints \(0,\sqrt{3/8-q^2}\). The latter gives \(.5104-.5q-.27\sqrt{3/8-q^2}\), convex in \(q\); check .39 and .55. |
| [−.1,0] | With \(v=-q\), use the \(r'/2\) term and radial endpoints \(0,.363-.702v\). At both radial endpoints the bound is convex in \(v\). |
| [−.354,−.1] | Use \(-\sqrt2 q\ge1.414v\) in the max and \(r'^2\le(.363-.702v)^2\). Check the convex quadratic at \(v=.1,.354\). |

For the three common-contact unit edges the [reviewed axial bound](../n6cov5/REVIEW_REQUEST2.md#3-exact-exclusion-of-every-same-contact-borrower-triangle), whose axial argument does not use the fan, gives \(-2\sum_{i<j} b_i\cdot b_j\ge 2/3+4D/3-4D^2/9\ge 2/3+D\). On the other hand
\[
-2\sum_{i<j} b_i\cdot b_j=\sum_i|b_i|^2-|\sum_i b_i|^2\le\sum_i|b_i-m|^2<3(.215)+D<2/3+D.
\]
The middle inequality follows by completing the square in \(m\) (the unconstrained minimizing centre is the transverse centroid). This contradiction covers each closed dedicated branch in every roll. The compact space of rolls and compatible triples with the fixed module and closed comparisons gives a uniform upper bound \(<1\) for the minimum of the three pair lengths. An enlarged conflict has distance at least \(1-2\eta\); small enough \(\eta\) therefore also excludes the motif. This does **not** exclude triangles with only two sites in the dedicated cone or longer unforced contradictions.

## 3. Residual gate and replay

Delete the forced arrows from the enlarged implication graph. Any contradictory closed directed walk either uses none (an intrinsic contradiction on nonforced branches), or consecutive forced arrows on it delimit a path from the contact literal of a forced branch to the dedicated literal of a forced branch. Conversely such a terminal-to-terminal path, its reversed complement and the two forced arrows form a contradiction. This argument is finite-walk based, even on a compact input. The new examples target the second mechanism; they do not rely on an intrinsic cycle. For the circle subclass the narrower next exact test is a **canonical-roll terminal-to-terminal five-edge path** with three distinct contact labels and two dedicated cones, enforcing every nonedge and every circle/lens cross-distance, followed by control of longer terminal paths and intrinsic contradictions at positive enlargement. Numerical misses at canonical roll give no exclusion. There is no reduction for circle-free inputs.

Replay: `python -O Borsuk/agents/n6cov6/check.py`. Normal: cap, four-site failure, four-edge prefix, six-site failure and both canonical repairs. `--mutate` must reject a shortened final edge (`missing unit edge 4-5`); `--mutate-cap` must reject the stronger envelope `.214` (`bad translated cap`).
