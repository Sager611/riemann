# Fresh review 1 of CAPTURE2.md (reviewer subagent, Thu Dec  3 19:19:50 UTC 2026)

**The two-family argument survives.** Proposition C0, the VF capture bounds, and the four final VF probability ceilings are supported. Several *intermediate* “certified” numbers are wrong, and the balanced-family condition is sufficient, not necessary. There is also a short exact witness for the specific balanced Lipschitz-cap obstruction, so that conclusion need not rest on SLSQP.

**A — PASS.** For constant-sign \(q\), \(|q|^2\le16\bar q^2\), hence \(1=(5/4)|q|^2-4\bar q^2\le16\bar q^2\). This gives \(c\ge1/20>4\delta\) in the stated range. Ties preserve \(q=\sigma\odot(p-2\mu)\). Classifying a chord as balanced if *any* balanced sign is admissible makes the classes exhaustive and disjoint at chord level. Otherwise swapping negates the sign and permuting the four rays puts its unique plus at index 1. In fact a VF-only chord in this range has no tie: flipping a tied sign would produce either a balanced or an excluded constant sign.

**B — PASS WITH FIXES.** The algebra checks by hand:

- **I1–I3:** Orthogonality gives \(a=4y^2/3+z\); summing \(q\) gives \(4\bar q=-2(\bar p-y+w)\). Substitution in \(\bar p^2=1/5-a/4+b+c\) gives the displayed quadratic and positive root.
- **I4–I5:** In \(p^\top G(\sigma\odot p)\), the two Gram terms are \((5/4)(-2\bar p^2+4\bar p y+2y^2/3-z)\) and \(-2\bar p(y-\bar p)\). Their sum gives I4 after halving and subtracting the overlap term. For I5, \(\bar q_v=(y_v-\bar p_v)/2,\ e\cdot q_v=2\bar p_v+2y_v/3,\ \zeta'\cdot q_v=0\), giving exactly \(L\).
- **I6–I7:** The midpoint difference has mean-coordinate \(\Delta/2\) and centered coordinates \((\eta e+\zeta')/2\). Before the overlap correction the direction difference has mean \((\eta-\Delta)/2\) and centered part \((3\Delta/2+\eta/2)e-\zeta'\). The Gram norms give the stated formulas; the correction costs at most \(\sqrt5\sum\mu\).
- **I8–I9:** Use \(|\zeta_i|\le\sqrt{2z/3}\). State **both** \(p_{\min}>0\) and \(p_2>0\), as the code does. Then \(b=\sum\mu_i(p_i-\mu_i)\) first bounds \(\sum\mu\le2b/p_{\min}\), then \(\sum\mu\le b/p_2\). I9 follows from \(|m|^2=1/20+(a+b+c)/4\) and the larger endpoint norm.
- The rigid endpoints have equal norm \(\rho\) and squared separation \(2\rho^2(1+\sqrt6/4)=1\). This verifies the perpendicularity, midpoint norm, \(\bar p_v\), and \(y_v\). Rename the scalar \(s_v=|m_v|\): \(s_v\) already denotes a coordinate **vector**.

**C — PASS.** The root covers every true chord: \(y^2\le3\delta,\ b,z\le4\delta,\ |w|\le2\bar p\le1\). The \(10^{-12}\) padding on the root square root more than covers binary64 rounding at this input; using interval square root there too would remove the special case. The only infeasibility tests are lower-bound violations of \(a+b+c\le4\delta\), \(|w|\le b/p_2\), or I9. The last uses the correct *lower* bound \(\max(0,|\phi_0|-\sqrt5|m|\bar\mu)\). Undecided denominators and discriminants never prune; splits cover both closed halves. `iv.py` widens the arithmetic endpoints. The saved `empty_0101.out` reports exhaustion after 10,035 boxes, not a small-box or budget stop. Smaller balls are nested. The remaining threshold gap is \(2.051443\ldots\times10^{-6}\), not literally at most \(2\times10^{-6}\).

**D — PASS.** For maximization, every feasible point is either in a live box or covered by a discarded score \(\le\texttt{best}\); `best` never decreases. Thus `max(heap_top,best)` is safe even when the midpoint used for `best` is not realizable. Minimization applies the same invariant to the negative quantity. `UNK` scores \(+\infty\). All six columns of **Lemma V** round in the safe direction against `sup_102/105/110/121.out`; nesting gives validity at smaller radii. This proves bounds, not attainment to four digits.

**E — PASS WITH FIXES.** Fix one width-one completion \(K\) of \(X\) before drawing \(Q\). Start with a cell containing **any** VF-only *pair*, even if that cell also contains a balanced pair. D1 gives \(|\phi(d^*)|\le |L|+|u-d^*|^2/4\le |L|+\Omega^2/4\), not the displayed equality. K3/K4 give the midpoint cap and the gradient estimate; squaring is legitimate since the certified \(m_{\rm low}\) is positive. Project \(m_K(d^*)\) into \(d^{*\perp}\) before applying the three-dimensional cap lemma. The frame is Haar, \(m_K\) is even, and \(W_v\) is antipodally invariant. Thus four vertex labels per cell suffice, with no additional orientation factor. Coarea and Lemmas B/T give the stated area factor; \(5\cdot4\cdot2=40\).

`assemble()` uses the full-precision inputs and verifies the tangent condition. The four **final** ceilings survive, but its intermediate outputs do **not** match the write-up. Safe displays from the saved runs are:

| \(r\) | \(g_v\ge\) | chosen \(\rho_0\) **approximately** | \(F(\rho_0)\ge\) | cap \(\le\) | \(E_{\rm vf}\le\) |
|---|---:|---:|---:|---:|---:|
| .3102 | .233973 | .437294742 | .575418 | .002151 | .000320 |
| .3105 | .223008 | .417954713 | .550617 | .008794 | .006112 |
| .3110 | .212430 | .398068355 | .525021 | .020057 | .037148 |
| .3121 | .192259 | .358474991 | .473795 | .045784 | .264428 |

The \(F\)-bounds refer to the actual verified radii, not the decimal approximations. Assert rational display ceilings/floors against interval endpoints before converting to nearest `float`. State the certified radius range in Theorem V.

**F — PASS WITH FIXES.** The balanced incidence set is closed in the compact rotation–pair incidence space. Its relative complement is a countable union of compact sets; projecting gives a Borel VF event. At cell level the two projected events can overlap, giving the claimed inequality, not an equivalence. Safe **strict** balanced targets are `.99968, .99388, .96285, .73557`; the larger headline values `.9939, .9629` are not safe targets. Both integer coefficients work: \(9014(.0105)^2+.006112<1\) and \(7957(.011)^2+.037148<1\). This is conditional UB(1) for compact \(X\), without contact hypotheses; it supplies no explicit uniform \(T<1\). For that extension one must also change D1 and the midpoint/gradient estimate as in `LAYER.md` §10: a shorter chord need not be a support chord of \(K\).

**G — PASS WITH FIXES.** The `.3043` row gives a certified **upper** estimate of `1.033507`. It fails to certify \(E_1<1\); it does not prove that the exact method value exceeds one there. Monotonicity does not reverse the inequality. A claim of crossing needs a lower witness. `thmL_probe.py` probes the **relaxed method domain**, not realized chords, and its final trigonometry and formatting use ordinary floats. Report approximations, not rounded-up lower bounds such as “\(\ge1.68\)” from `1.677`. SLSQP outputs are candidates with feasibility tolerances, not exact extrema; the hub column tests a restricted model. Likewise the four VF ratios are observations about four certificates, not a uniform \(O((r-r_{\rm vf})^2)\) law.

The narrow D4 obstruction can actually be **proved**. Put \(h=1/10,\ a=\sqrt{1/5-h^2},\ \lambda=1/\sqrt5\), and take
\[
s=(a+h,a-h,0,0),\qquad t=(0,0,a+h,a-h).
\]
This is a balanced unit chord: \(|u|^2=5(a^2+h^2)=1\), and both squared endpoint norms are \(3a^2/2+5h^2/2=.31\). Writing \(D=a-\lambda\ne0\), its exact D4 expression is
\[
|m-m_0|+\tfrac12|u-d_\sigma|
=\tfrac12\sqrt{D^2+5h^2}+\tfrac12\sqrt{5(D^2+h^2)}
>\sqrt5\,h=s_0 .
\]
So even optimizing the **specific D4 sum on actual chords** cannot restore its nontrivial cap at \(r_{\rm vf}\). This does not rule out another decoupled estimate, establish that the actual midpoint cap is large, or prove that a coupled estimate is necessary. The supported decision is: *through .3121 the VF charge leaves a positive budget; controlling the balanced event within that budget suffices, and the existing D4 product does not supply that control.*

**OVERALL: PASS WITH FIXES**

1. Replace Theorem V’s intermediate numbers and all unsafe headline ceilings/targets; distinguish approximate radii and ratios from directed bounds.
2. Fix V1’s equality, the mixed-cell proof opener, the projection, and the theorem’s radius scope.
3. State I8’s positivity hypotheses, disambiguate \(s_v\), and report the threshold gap accurately.
4. Recast `.3043` as a failed certificate unless a lower witness is supplied. Qualify probe, SLSQP, sharpness, and scaling claims.
5. State the reduction as sufficient only; restrict the obstruction to D4. Use the explicit balanced chord above if a proved obstruction is wanted. Keep the \(T<1\) extension open.