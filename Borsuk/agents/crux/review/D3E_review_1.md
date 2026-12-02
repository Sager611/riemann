# Fresh reviewer, Proposition D3E + Corollary D3E′ (S120_note.md), 2026-12-02 07:27 UTC

NO GAPS

Proposition D3E and Corollary D3E′ are valid in the stated finite crux setting.

### Algebra and proof audit

1. **Identity I1.** Put \(d=\delta_y\), \(A=A_y^q\), \(B=A_y^r\), and \(S=A+B=1+3d\). Then
   \[
   \begin{aligned}
   |\nu_y|^2
   &=1-2d-\bigl[d^2+(A-d)^2+(B-d)^2\bigr]\\
   &=1-2d-S^2+2AB+2dS-3d^2\\
   &=2AB-6d-6d^2.
   \end{aligned}
   \]
   Since \(\nu=\sqrt2\,b\), this gives
   \[
   |b_y|^2=AB-3d(1+d).
   \]

2. **Positivity and excess.** If \(d>0\), then \(\mu_p(y)=-d<0\), so B2 gives \(\mu_q(y),\mu_r(y)>0\); consequently \(A,B>0\). If \(d=0\), admissibility gives \(\mu_q,\mu_r\ge0\), with sum \(1\). A zero would force \(\mu\) to be a contact coordinate vector; \(|w|^2=1\) then forces \(b=0\), making \(y\) that contact. Thus again \(A,B>0\).

   Because \(|b_y|^2>0\),
   \[
   E(y)=\frac{AB}{|b_y|^2}
       =1+\frac{3d(1+d)}{|b_y|^2}\ge1.
   \]
   Equality holds exactly when \(d=0\), equivalently when \(y\) is spherical.

3. **Identity I2 and the distance formula.** In addition to \(A,B,d\) above, put \(C=A_z^p\), \(D=A_z^r\), \(e=\delta_z\). Then \(C+D=1+3e\), and
   \[
   \begin{aligned}
   \langle\mu_y,\mu_z\rangle
   &=(-d)(C-e)+(A-d)(-e)+(B-d)(D-e)\\
   &=BD-d(C+D)-e(A+B)+3de\\
   &=BD-d-e-3de.
   \end{aligned}
   \]
   Also,
   \[
   \begin{aligned}
   |y-z|^2
   &=\tfrac12\bigl(|w_y|^2+|w_z|^2-2\langle w_y,w_z\rangle\bigr)\\
   &=1-d-e-\langle w_y,w_z\rangle\\
   &=1+3de-BD-2\langle b_y,b_z\rangle.
   \end{aligned}
   \]
   Hence \(|y-z|^2\le1\) is precisely
   \[
   2\langle b_y,b_z\rangle\ge3de-BD,
   \]
   with equality exactly when \(y\sim z\).

4. **Compatibility C′ and cyclic versions.** Dividing the preceding inequality by the positive quantity \(2|b_y||b_z|\) and reversing its sign gives
   \[
   -\cos\phi
   \le\frac{A_y^rA_z^r-3\delta_y\delta_z}{2|b_y||b_z|}
   \le\frac{\kappa_r(y)\kappa_r(z)}2.
   \]
   The last inequality uses \(\delta_y\delta_z\ge0\).

   Explicitly, cyclic substitution in the same expansion gives
   \[
   \begin{aligned}
   \langle\mu_z,\mu_x\rangle
     &=A_z^pA_x^p-\delta_z-\delta_x-3\delta_z\delta_x,\\
   |z-x|^2
     &=1+3\delta_z\delta_x-A_z^pA_x^p-2\langle b_z,b_x\rangle,\\
   \langle\mu_x,\mu_y\rangle
     &=A_x^qA_y^q-\delta_x-\delta_y-3\delta_x\delta_y,\\
   |x-y|^2
     &=1+3\delta_x\delta_y-A_x^qA_y^q-2\langle b_x,b_y\rangle.
   \end{aligned}
   \]
   Thus the cyclic compatibility inequalities use \(\kappa_p(z)\kappa_p(x)\) and \(\kappa_q(x)\kappa_q(y)\), respectively. The common vertices are correctly identified throughout:
   \[
   (S_p,S_q):r,\qquad (S_q,S_r):p,\qquad (S_r,S_p):q.
   \]

5. **Quarter coverage and the \(135^\circ\) step.** If a direction set meets every half-open quarter, then for any direction \(\theta\) it meets
   \[
   [\theta-45^\circ,\theta+45^\circ).
   \]
   Its circular distance from some member is therefore at most \(45^\circ\). Apply this to the antipodal direction of a given \(b\)-vector. The selected member makes an angle at least \(135^\circ\) with that vector.

   Half-open endpoints cause no problem: the required bound is non-strict. For such a pair, C′ gives
   \[
   \sqrt2\le-2\cos\phi\le\kappa_t(u)\kappa_t(v),
   \]
   with \(t\) the appropriate common vertex.

6. **Chain (i)–(iii).** All extrema exist because the sets are finite; all relevant \(\kappa\)'s are positive.

   **(i)** With \(m=\kappa_r(y_0)=\min_{S_p}\kappa_r>0\), the far-angle point \(z\in S_q\) satisfies
   \[
   m\kappa_r(z)\ge\sqrt2,
   \qquad
   M_q=\kappa_r(z_0)\ge\frac{\sqrt2}{m}.
   \]

   **(ii)** On \(S_q\), the two indices are \(p,r\), so
   \[
   \kappa_p(z_0)\kappa_r(z_0)=E(z_0),
   \qquad
   \kappa_p(z_0)=\frac{E(z_0)}{M_q}.
   \]
   Using common vertex \(p\), a far-angle \(x\in S_r\) therefore gives
   \[
   M_r=\kappa_p(x_0)\ge\frac{\sqrt2\,M_q}{E(z_0)}.
   \]

   **(iii)** On \(S_r\), the indices are \(p,q\), so
   \[
   \kappa_q(x_0)=\frac{E(x_0)}{M_r}.
   \]
   Using common vertex \(q\), a far-angle \(y\in S_p\) gives
   \[
   \kappa_q(y)\ge\frac{\sqrt2\,M_r}{E(x_0)}.
   \]
   Finally, on \(S_p\), \(\kappa_q(y)\kappa_r(y)=E(y)\), yielding
   \[
   \begin{aligned}
   m\le\kappa_r(y)
   &\le\frac{E(y)E(x_0)}{\sqrt2\,M_r}\\
   &\le\frac{E(y)E(x_0)E(z_0)}{2M_q}\\
   &\le\frac{E(y)E(x_0)E(z_0)}{2\sqrt2}\,m
   <m.
   \end{aligned}
   \]
   Every reciprocal inequality has the correct direction. The strict hypothesis applies to the actual triple \(y\in S_p,z_0\in S_q,x_0\in S_r\), completing the contradiction.

7. **Corollary D3E′ and Theorem R.** Three positive excesses each below \(\sqrt2\) have product below
   \[
   (\sqrt2)^3=2\sqrt2.
   \]
   Thus D3E applies to the full nonzero-\(b\), non-contact neighbour sets, including the case where one set is empty.

   The stated shallow inequality is exactly equivalent: writing \(P=A^iA^j\) and \(T=3\delta(1+\delta)\), with \(P-T=|b|^2>0\),
   \[
   E=\frac{P}{P-T}<\sqrt2
   \iff T<(1-2^{-1/2})P.
   \]

   After relabelling, the missing quarter contains no nonzero-\(b\) neighbour of \(p\), hence \(M_p=\varnothing\). Contact neighbours have \(b=0\), and all zero-\(b\) points are handled separately in Theorem R. Choose either remaining contact as \(q\) and any \(j'\ne j\); the cross-edge hypothesis is vacuous. Theorem R yields the required five parts.

### Minor remarks

- Explicitly define \(D_p\) in the corollary as the direction set of \(S_p\); its meaning is clear but presently implicit.
- State once that quarters concern nonzero \(b\)-directions; this makes the exclusion of \(b=0\) from \(M_p\) explicit.
- The numerical claims are not verified here. D3E does prove the shallow-shadow assertion, but does not establish the claimed canonical partner choice when deep neighbours occupy the missing shallow quarter; Lemma X′ correctly remains open.
