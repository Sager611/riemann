# G5 continuation: intrinsic thick sites and two-packet exclusion

**Review requested. G5 remains open.** Every sufficiently high-cutoff critical guard kernel has intrinsically separated near-unit witnesses, even when its original guard gaps tend to zero. It has either a conflict between two such thick sites or at least three quantitatively separated thick sites. The latter case can occur in admissible inputs that jointly two-colour.

Throughout, \(A\) is a finite set of diameter at most one in the common ball of squared radius \(3/8\). This applies to the guarded sets and finite exact branch kernels of the [buffered reduction](REVIEW_REQUEST.md). Write \(xy\) for a conflict if \(|x-y|>T\), where \(49/50\le T<1\). Put
\[
 H=\{x\in A:\exists\,y,z\in A,\ |x-y|,|x-z|>T,\ |y-z|\ge1/5\}.
\]
These witnesses come from the **core itself**, not the surrounding input. No whole-set branch extension, lower radius floor, or external ℝ⁴ radius range is used.

## Simultaneous five-colour extension

For a nonzero vector \(v\) let \(\hat v=v/|v|\). The identity
\[
 |v-w|^2=(|v|-|w|)^2+|v|\,|w|\,|\hat v-\hat w|^2
\]
bounds the change in direction by \(|v-w|/T\) for chords of length at least \(T\). For each thin \(x\in A\setminus H\) with a conflict, choose **any** conflict neighbour and take the unit direction \(n_x\) pointing from it to \(x\). On any conflict \(xy\) we have \(|n_x-\widehat{x-y}|\le(1/5)/T\) whenever \(x\) is thin. Isolated thin sites can be assigned arbitrarily.

Take five frame directions \(a_i\) of norm at most one with support \(\max_i a_i\cdot u\ge\beta\) for every unit \(u\), and colour all thin sites by maxima of \(a_i\cdot n_x\). On a thin–thin conflict, \(|n_x+n_y|\le 2/(5T)\), whereas a shared maximizing colour implies \(a_i\cdot(n_x+n_y)\ge2\beta\). If \(\beta>1/(5T)\) this is impossible. Now assign macro colours \(g(x)\) jointly on \(H\) with no conflicts inside any class. It suffices that all mixed conflicts oriented from thick \(x\) to thin \(y\) satisfy
\[
 a_{g(x)}\cdot\widehat{y-x}\le\eta,\qquad \eta+1/(5T)<\beta .
\]
Then \(a_{g(x)}\cdot n_y<\beta\). This is a single assignment, not five independent extension tests. The regular simplex frame gives \(\beta=1/4\), and any one specified unit vector can be a frame vertex. Indeed in the sum-zero hyperplane of \(\mathbb R^5\), take \((\sqrt5/2)(e_i-\mathbf1/5)\). The scores \(s_i\) satisfy \(\sum s_i=0,\sum s_i^2=5/4\). For \(m=\max s_i\), \(-4m\le s_i\le m\), so \(s_i^2\le4m^2-3m s_i\) and \(1/4\le m\). At these cutoffs \(1/25+1/(5T)<1/4\).

**Ball criterion.** A class of thick sites lying in \(B(z_i,\sigma)\), \(\sigma+R<T\), with \(R\) the common radius and \(2\sigma\le T\), can use frame direction \(a_i=\hat z_i\): for \(x\) in that class and \(xy\) a conflict,
\[
 |(y-x)+z_i|\le R+\sigma<T<|y-x|.
\]
Squaring gives \(z_i\cdot(y-x)<0\). This works even with other thick classes, provided the five directions give the stated support margin. If a centre is zero, there are no outgoing conflicts and its direction is free. In particular, if **all** \(H\) fits one such ball, reserve one regular-simplex colour and use the construction. Jung's bound in ℝ⁴ gives radius at most \(\sqrt{2/5}(29/50)<367/1000\) if \(\operatorname{diam}H\le29/50\); \(\sqrt{3/8}<613/1000\). Thus any bad \(A\) has \(\operatorname{diam}H>29/50\). The [two-triangle control](REVIEW_REQUEST.md) falsifies a universal small-ball premise: all six targets are thick at these cutoffs and have minimum radius \(1/\sqrt3\), but jointly three-colour.

**Directional alternative.** If \(A\) is not five-colourable and \(H\) has no internal conflict, then the convex hull of unit chords oriented from \(H\) to thin conflict neighbours contains \(B(0,1/25)\). Otherwise a support direction \(a_0\) has all such scalar products at most \(1/25\); reserve its colour for \(H\) and apply the mixed extension. In fact for every unit \(a_0\) some product is strictly greater. Therefore the convex hull of the unnormalized displacements contains \(B(0,T/25)\) as well.

## Two packets cannot account for an independent thick core

Set \(\rho=10^{-14}\) and \(T\ge1-\rho\). Suppose \(A\) is bad, \(H\) independent at \(T\), and no three sites of \(H\) are pairwise at distance \(>\rho\). A maximal separated set gives at most two centres \(x_1,x_2\in H\) covering \(H\) at radius \(\rho\); exactly two are needed by the diameter bound. Shift the source of each outgoing chord to its assigned centre, choosing each centre's own assignment to itself. The new displacement hull contains a ball of radius \(T/25-\rho>1/49\), by the support bound and perturbation at most \(\rho\).

At each centre retain two intrinsic witnesses, all thin by independence, with gap at least \(1/5\). Let \(M\) be the mean of these four marked displacements, hence \(|M|\le1\). The hull contains \(-M/49\). Mix its convex representation with weight \(49/50\) and the four marked displacements with weight \(1/50\): the resulting displacement mean is zero, and each mark has weight at least \(1/200\).

Group the weighted targets by their assigned centres, renormalizing within each packet. Let \(m_i\) be the conditional mean displacement from \(x_i\), \(a_i=|m_i|\), \(V_i\) the conditional target variance, and \(h=T-\rho\). The shifted chord lengths lie in \((h,1]\), so \(h^2\le a_i^2+V_i\le1\). Each separated marked pair gives \(V_i\ge(1/200)^2(1/5)^2=10^{-6}\), by the weighted pair formula. Also \(V_i\le3/8\), hence \(a_i>1/2\). The two nonzero means are oppositely directed by the zero mixture. The packet target means therefore differ by at least \(a_1+a_2-|x_1-x_2|\ge a_1+a_2-1>0\). Averaging cross-target squared distances gives
\[
 1\ \ge\ V_1+V_2+(a_1+a_2-1)^2
 \ \ge\ 1+2(1-a_1)(1-a_2)-2(1-h^2).
\]
But \(1-a_i\ge10^{-6}/2\) and \(1-h^2\le4\cdot10^{-14}\), a contradiction.

**Limit consequence.** For any bad sequence at \(T_n\uparrow1\), marked thick sites and their witnesses can be extracted simultaneously. Every limiting core obtained along such a sequence contains two exact branches at separation at least \(29/50\), with unit partners within the core at gaps \(\ge1/5\). Moreover a subsequence supplies either a **unit edge between two** such thick sites or **three** such sites pairwise separated by at least \(\rho\). No continuity of the original guard gaps is required. The estimates before extraction have fixed margins. [Lean](Macro.lean) checks the normalization, simplex score, frame extension, oriented ball criterion, and scalar two-packet contradiction; the ball-hull and variance arguments are inline above.

## Actual independent thick control

The support-hull case is not impossible geometrically. Take a regular unit tetrahedral frame \(u_1,\dots,u_4\) in \(\mathbb R^3\perp e_4\), so \(u_i\cdot u_j=-1/3\) for \(i\ne j\). Put \(R=3/5\), let \(k_i=(1/5,1/5,1/5,11/50)_i\), and set
\[
 b_i=R/\sqrt{1+k_i^2},\quad c_i=k_i b_i,\quad
 \alpha_i=\sqrt{1-c_i^2},\quad
 y_i^\pm=-b_i u_i\pm c_i e_4,\quad x_i=(\alpha_i-b_i)u_i.
\]
Here \(1/10<c_i<13/100,\ 58/100<b_i<589/1000,\ \alpha_i>99/100\); thus \(2/5<|x_i|<42/100\). Both \(x_i y_i^\pm\) are unit. Other inter-group target/contact squared distances are at most \(R^2+(42/100)^2\), since the projected dot is positive. Squared distances between contacts in different groups are at most \(2R^2+(2/3)R^2+2(13/100)^2=0.9938\); same-group contact distances are \(2c_i\).

The eight \(y_i^\pm\) are the sphere contacts. Balancing their horizontal components requires equal values of \(b_i\) times the total weight in group \(i\); all four groups must occur. Four single contacts cannot balance vertically: no signed sum of the four \(k_i\)'s vanishes. A five-contact balance uses both signs in group 1, and signs \(+,+,-\) in groups 2–4. The latter three ratios sum to \(9/50\), which group 1 cancels with an interior mixture of its signs. These five contacts are affinely independent: zero total coefficient forces all four projected group totals zero, then the vertical component separates the doubled group. Weighted squared distances prove the minimum radius is \(R\).

Give each \(y_i^\pm\) a second unit partner near \(x_i\), while keeping the thick graph intrinsic. For \(y=y_i^\pm\), let \(d=x_i-y=\alpha_i u_i\mp c_i e_4\), let \(f=-c_i u_i\mp\alpha_i e_4\), and add \(q=y+\sqrt{1-\lambda^2}d+\lambda f\), \(\lambda=1/1000\). These are unit perpendicular \(d,f\), so \(|q-y|=1\). The sign of the height of \(q\) is opposite to that of \(y\), hence the squared distance to the other contact of this group is strictly less than \(1\) (subtract the two squared distances). The displacement from \(x_i\) is in \([\lambda,2\lambda)\); all other distance bounds retain slack and \(|q|<R\). Thus for \(t<1\) sufficiently high and \(\delta=\lambda\), the guard consists exactly of the twelve \(x_i,y_i^\pm\). At any \(999/1000\le T<1\) its conflict graph is four disjoint two-leaf stars. Its thick sites are the four \(x_i\), independent. They balance zero with positive inverse-length weights; averaging squared distances then gives circumradius greater than \(2/5\), so no ball of radius \(T-R\) contains them. Outgoing unit directions are \(-\alpha_i u_i\pm c_i e_4\): their convex hull contains \(B(0,1/10)\), since the support in a unit direction \((v,s)\) is at least \((99/100)\|v\|/3+(1/10)|s|\). Yet the input jointly two-colours at \(999/1000\), with all \(y\)'s in one class and all \(x,q\)'s in the other. This rules out a universal shared outgoing halfspace, not G5. [Exact arithmetic replay](check.py).

**Exact missing implication:** eliminate high-cutoff critical cores with an intrinsic thick–thick conflict or with multiple separated independent thick packets whose outgoing directions surround zero. A concrete sufficient next test is a frame and joint thick assignment meeting \(a_i\cdot\widehat{y-x}<\beta-1/(5T)\) simultaneously on every outgoing conflict of label \(i\), with a common positive slack. Fixed \(1/5\) gaps are necessary inside an obstruction, not a licence to discard thin sites or extend an arbitrary thick cover.
