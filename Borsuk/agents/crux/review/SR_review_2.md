# Fresh reviewer 2, Theorem SR (SR_note.md, first version), 2026-12-02 07:58 UTC

GAPS FOUND

Two repairable definition gaps. After these repairs, the argument proves SR; I find no substantive topological or convex-geometric obstruction.

## Gaps

1. **Step 1: empty colour classes make \(\widehat\nu\) undefined.**

   Empty \(A_k\) are explicitly allowed. With \(d(y,\varnothing)=+\infty\), the displayed definition gives \(\nu_k(y)=+\infty\), so normalization entails undefined expressions \(\infty/\infty\). This also affects the stated smooth case.

   **Fix:** handle \(\overline V=\varnothing\) separately by Hadwiger or the identity odd map. Otherwise replace distances in the weight definitions by
   \[
   d_k(y):=\min\{d(y,A_k),4\eta\},
   \qquad d(y,\varnothing):=+\infty.
   \]
   Each \(d_k\) is finite and continuous, including the constant \(4\eta\) for an empty class. This leaves \(\phi_k\) unchanged and preserves the support properties of \(\nu_k\). M2 still guarantees \(\sum_k\nu_k>0\).

2. **Step 1: the formula for \(\Psi\) uses \(\widehat\phi\) outside its domain.**

   When \(\tau(u)=1\), \(\sum_k\phi_k(x(u))\) can vanish. Multiplication by \(1-\tau(u)=0\) does not define \(0\cdot\widehat\phi(x(u))\). The support argument has the same problem when it mentions that undefined vector.

   **Fix:** explicitly define
   \[
   H(u):=
   \begin{cases}
   (1-\tau(u))\widehat\phi(x(u)),&\tau(u)<1,\\
   0,&\tau(u)=1.
   \end{cases}
   \]
   When \(\tau(u)<1\), \(d(x(u),\overline V)<\eta\), so some \(A_k\) is within \(\eta\) and \(\widehat\phi(x(u))\) exists. Moreover,
   \[
   \|H(u)\|_1\le 1-\tau(u),
   \]
   proving continuity at points where \(\tau=1\).

   Define the second branch on **all of the closed set \(-Y\)** by
   \[
   \Psi_-(u)=H(u)+\tau(u)\widehat\nu(x(-u)).
   \]
   On \(Y\cap(-Y)\), \(\tau=0\), so this agrees with \(\Psi_Y(u)=\widehat\phi(x(u))\). Closed-set pasting now proves continuity. In the proof of (P), handle \(\tau=1\) using W1 alone; do not mention the inactive, possibly undefined \(\widehat\phi(x(u))\).

## Remaining checks and minor remarks

- **Necessity and “proper splitting”: correct.** If \(y\in\partial K\) belonged to every \(P_k\), choose \(u\in N(y)\). Its partner \(x(-u)=y-u\) belongs to some \(P_j\), contradicting \(\operatorname{diam}P_j<1\). Thus the total intersection condition genuinely follows from a splitting of \(K\).

- **M1 and M2: valid compactness arguments.** For nonempty \(A_k\), compactness and absence of diametral pairs give \(\operatorname{diam}A_k<1\), and
  \[
  \operatorname{diam}N_{3\eta}(A_k)\le \operatorname{diam}A_k+6\eta.
  \]
  For M2, an empty class makes it automatic. Otherwise, if arbitrarily small common neighbourhoods were nonempty, choose
  \[
  z_m\in\bigcap_k N_{1/m}(A_k).
  \]
  These points are bounded by proximity to the fixed compact set \(A_1\). A convergent subsequence has limit in every \(A_k\), contradicting their empty intersection. Shrinking \(\eta\) establishes M1 and M2 simultaneously.

- **W1, W2 and (P): correct after the domain repair.** W1 and W2 should be asserted only where the relevant \(\widehat\phi\) vectors exist. Every antipodal pair in \(B\) has at least one member in \(Y\). Both members in \(Y\) are handled by W2. Exactly one in \(Y\) is handled by W1 together with W2 when the \(\phi\)-term is active, and by W1 alone when \(\tau=1\).

- **Step 2: correct.** The stated identity
  \[
  \langle G_0(u),v_j\rangle=-(1+1/n)c_j(u)
  \]
  has the correct sign and coefficient. The zero-sum condition and simplex relation prove \(G_0\ne0\); its minimizing simplex indices are precisely the maximizing coordinates of \(c\). Those coordinates are positive and belong to \(\operatorname{supp}\Psi(u)\), proving Q.

- **Odd extension: valid.** \(B\) is closed and invariant. A sufficiently fine antipodal triangulation produces the required invariant subcomplex inside the nonvanishing neighbourhood. Extend over vertex pairs first by choosing opposite values. For subsequent \(j\)-simplices, \(1\le j\le n-1\), the obstruction vanishes because \(\pi_{j-1}(S^{n-1})=0\). There is no missing top-dimensional obstruction.

- **Step 3: exhaustive and correct.** Every point of \(\operatorname{sat}(C_k)\setminus C_k\) belongs to a non-singleton cell meeting \(C_k\). Such cells lie entirely in \(Y\), and \(\Psi=\widehat\phi(y)\) throughout \(N(y)\). Consequently, the possibilities are exactly: both points already in \(C_k\); exactly one outside, after swapping \(w\) and \(-w\); or both outside. These are cases (i)–(iii). Q, P and W2 give the asserted contradictions. Proposition N then applies to the closed covering \(C_k\).

- **The Borsuk-equivalence remark needs a short additional justification.** Ordinary diameter-\(<1\) covers of \(\overline V\) can be made proper because \(\dim\overline V\le n-1\): enlarge the classes slightly while preserving their diameter bounds, take a finite closed refinement of multiplicity at most \(n\), and regroup by the original labels. The regrouped \(n+1\) classes have empty total intersection.

- **Consistency:** the corrected theorem recovers Hadwiger and FS. It does not assert that every singular closure admits a proper splitting, so it does not contradict Kahn–Kalai counterexamples.

**Completion status: INCOMPLETE as written; the two explicit definition repairs suffice for SR.**
