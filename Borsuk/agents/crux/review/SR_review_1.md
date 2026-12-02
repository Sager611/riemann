# Fresh reviewer 1, Theorem SR (SR_note.md, first version), 2026-12-02 07:58 UTC

GAPS FOUND

INCOMPLETE as written: two repairable definition gaps. After these fixes, I find no further gap in the stated equivalence.

## Gaps and fixes

1. **Step 1: empty classes make \(\widehat\nu\) undefined.**

   Proper splittings explicitly allow \(A_k=\varnothing\). With the usual \(d(y,\varnothing)=+\infty\), \(\nu_k(y)=+\infty\), so \(\nu/\sum\nu\) is not defined. Without that convention, the distance itself is undefined.

   **Fix:** after choosing \(\eta\), replace the distances used in the weights by
   \[
   d_k(y)=
   \begin{cases}
   d(y,A_k),&A_k\ne\varnothing,\\
   4\eta,&A_k=\varnothing.
   \end{cases}
   \]
   Define \(\phi_k,\nu_k\) using \(d_k\). An empty colour then has \(\phi_k=0\) and \(\nu_k=2\eta\); all required arguments survive.

   Handle \(\overline V=\varnothing\) separately: every cell is a singleton, so \(G=\mathrm{id}\), \(C_k=T_k\), and Proposition N prove the result directly.

2. **Step 1: the formula for \(\Psi\), and its support argument, use \(\widehat\phi\) outside its domain.**

   At points with \(\tau(u)=1\), \(\sum_k\phi_k(x(u))\) may vanish. Thus
   \[
   (1-\tau(u))\widehat\phi(x(u))
   \]
   is not literally defined: zero times an undefined vector is not a definition. The displayed support inclusion in the proof of (P) has the same problem. W2 also needs a domain qualification.

   **Fix:** explicitly define
   \[
   H(u)=
   \begin{cases}
   (1-\tau(u))\widehat\phi(x(u)),&\tau(u)<1,\\
   0,&\tau(u)=1.
   \end{cases}
   \]
   When \(\tau(u)<1\), \(d(x(u),\overline V)<\eta\), so some \(\phi_k(x(u))>\eta\); normalization is valid. At points where \(\tau=1\), continuity follows from
   \[
   \|H(u)\|_1=1-\tau(u).
   \]

   On the entire closed set \(-Y\), use
   \[
   \Psi_-(u)=H(u)+\tau(u)\widehat\nu(x(-u)).
   \]
   Paste this with \(\Psi_Y(u)=\widehat\phi(x(u))\) on \(Y\).

   State W2 globally for the **unnormalized** weights:
   \[
   |y-y'|=1\implies
   \operatorname{supp}\phi(y)\cap\operatorname{supp}\phi(y')=\varnothing.
   \]
   Normalized supports agree wherever normalization exists. This also removes the undefined support expression from the proof of (P).

## Audit after these fixes

1. **The forward implication and “proper” condition are correct.**

   Taking closures preserves each strict diameter bound. If \(y\in\partial K\) belonged to every \(P_k\), choose \(u\in N(y)\). Its diametral partner \(x(-u)=y-u\) belongs to some \(P_k\), which already contains \(y\), contradicting \(\operatorname{diam}P_k<1\).

   This proves the empty total intersection; it does **not** require the covering sets to be disjoint.

2. **Both requirements on \(\eta\) follow from compactness.**

   For each nonempty \(A_k\), compactness and the absence of a diametral pair give
   \[
   \operatorname{diam}A_k<1.
   \]
   Since
   \[
   \operatorname{diam}N_{3\eta}(A_k)
   \le \operatorname{diam}A_k+6\eta,
   \]
   a sufficiently small common \(\eta\) gives M1.

   For M2, an empty \(A_k\) makes it immediate. Otherwise, suppose arbitrarily small common neighbourhoods intersect. Choose \(\eta_m\downarrow0\) and
   \[
   z_m\in\bigcap_kN_{3\eta_m}(A_k).
   \]
   The sequence is bounded because it stays near compact \(A_1\). A convergent subsequence has limit in every closed \(A_k\), contradicting \(\bigcap_kA_k=\varnothing\). Shrinking \(\eta\) preserves both M1 and M2.

3. **The repaired weights satisfy W1 and W2.**

   A coordinate cannot simultaneously have \(d_k<2\eta\) and \(d_k>2\eta\), proving W1. M2 ensures a positive \(\nu\)-coordinate everywhere; the empty-class convention also does so whenever an empty class exists.

   A common positive \(\phi_k\)-coordinate places both points in \(N_{2\eta}(A_k)\), whose diameter is strictly below \(1\), proving W2.

4. **The repaired \(\Psi\) is well-defined, continuous, simplex-valued, and satisfies (P).**

   Both \(Y\) and \(-Y\) are closed. On their intersection, \(\tau=0\), so the two continuous prescriptions agree. The closed-set pasting lemma applies.

   All antipodal cases are covered:

   - **Both points in \(Y\):** use W2 and K2.
   - **Exactly one point in \(Y\):** orient the pair so \(-u\in Y\). The \(H(u)\) contribution is disjoint from \(\widehat\phi(x(-u))\) by W2; the \(\widehat\nu(x(-u))\) contribution is disjoint by W1. If \(\tau(u)=1\), only the latter contribution remains.
   - **Neither point in \(Y\):** impossible for an antipodal pair in \(B=Y\cup(-Y)\).

5. **Step 2, including the identity and (Q), is correct.**

   Disjoint probability-vector supports imply \(c\ne0\), while \(\sum c_k=0\). The simplex vertices have kernel precisely \(\operatorname{span}(1,\ldots,1)\), so \(G_0\ne0\). Moreover,
   \[
   \langle G_0,v_j\rangle
   =-c_j+\frac1n\sum_{k\ne j}c_k
   =-\left(1+\frac1n\right)c_j.
   \]
   Membership in \(T_k\) therefore means that \(c_k\) is maximal. That maximum is positive, hence \(k\in\operatorname{supp}\Psi(u)\). Continuity and oddness follow directly.

6. **The elementary odd-extension argument is valid.**

   \(B\) is closed and invariant. Odd averaging preserves the prescribed map on \(B\), and nonvanishing persists on an invariant neighbourhood. A sufficiently fine antipodal triangulation supplies the required invariant subcomplex inside that neighbourhood.

   Extend over vertices by arbitrary choices in antipodal pairs; extend edges using path-connectedness. For higher-dimensional simplices,
   \[
   \pi_{j-1}(S^{n-1})=0\qquad(2\le j\le n-1)
   \]
   supplies the extensions. The antipodal simplices are distinct, so defining the opposite extension by oddness creates no conflict. The original reference to \(\pi_{-1}\) at \(j=0\) should simply be replaced by the vertex-choice sentence.

7. **Step 3 exhausts every possible saturated antipodal pair.**

   The useful explicit observation is
   \[
   u\in\operatorname{sat}(C_k)\setminus C_k
   \implies N(x(u))\text{ is non-singleton}.
   \]
   A singleton cell meeting \(C_k\) already lies in \(C_k\).

   Consequently, the exhaustive cases are: both points already in \(C_k\); exactly one outside, swapping \(w\) and \(-w\) if necessary; both outside. These are precisely cases (i)–(iii).

   Every non-singleton cell corresponds to \(y\in V\), hence lies wholly in \(Y\). On that entire cell, \(\Psi=\widehat\phi(y)\). Thus meeting \(C_k\) forces \(k\in\operatorname{supp}\widehat\phi(y)\). Case (ii) then contradicts (P), and case (iii) contradicts W2 because K2 gives \(y-y'=w\).

8. **Proposition N is correctly applied.**

   The \(C_k\) are closed, cover \(S\), and their saturations have no antipodal pair. Proposition N supplies compact boundary pieces of diameter strictly below \(1\), then covers \(K\). No uniform numerical margin is required.

## Minor remarks

- The title and consequences should distinguish **proper splitting** from an ordinary diameter-reducing cover. If ordinary splitting is intended, add the conversion lemma: \(\dim\overline V\le n-1\); enlarge a strict-diameter cover slightly, refine to multiplicity at most \(n\), take a finite closed shrinking, and merge by original colour. This produces a proper splitting without losing the diameter bounds.
- The theorem is compatible with Hadwiger: an empty singular set gives the smooth case.
- It is also compatible with Kahn–Kalai: nothing here guarantees a proper splitting of the singular closure. High-dimensional counterexamples must fail that criterion; the proof does not remove the diameter-graph obstruction.
