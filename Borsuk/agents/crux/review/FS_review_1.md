# Fresh reviewer, Theorem FS + Proposition N + crux corollary (FS_note.md), 2026-12-02 07:27 UTC

NO GAPS

The proofs of Proposition N and Theorem FS are sound. The crux corollary is sound **as a conditional reduction using the stipulated external results**. No subcomplex hypothesis on \(A\) is needed.

### Minor remarks and verification

1. **K1–K4 are correct.** Constant width \(1\) implies diameter \(1\). If \(a,b\) are support points in directions \(u,-u\), then
   \[
   \langle a-b,u\rangle=1,\qquad |a-b|\le1,
   \]
   hence \(a-b=u\). This also proves uniqueness of both support points. Continuity and surjectivity of \(x\), the description of its fibres as spherical normal cones, and the smoothness criterion follow. K3 and the final equivalence in K4 are correctly used.

2. **Proposition N works in both directions.** In the forward construction, compactness supplies the strict uniform bound that is implicit in “hence”:
   \[
   \operatorname{diam}\operatorname{conv}\bigl(x(C_i)\cup\{c\}\bigr)
   =
   \operatorname{diam}\bigl(x(C_i)\cup\{c\}\bigr)<1.
   \]
   Both the diameter of \(x(C_i)\) and the maximum distance from \(c\) to \(x(C_i)\) are strictly below \(1\). Conversely, \(x^{-1}(\overline P_i)\) is already saturated, so the stated inclusion can be strengthened to equality. A cover can be made disjoint by assigning overlaps, if “partition” is intended literally.

3. **T1–T5 are correct.** In T4, normalize the displayed vector:
   \[
   u=\frac{v_j-\varepsilon v_i}{|v_j-\varepsilon v_i|}.
   \]
   The inequalities are unchanged. Indeed, any \(\varepsilon>0\) works; “small” is unnecessary.

4. **The prescription of \(g\) is well-defined, continuous and odd.** For fixed \(y\), the prescribed closed subsets are disjoint. In fact, whenever \(y\sim y'\),
   \[
   N(y)\cap(-N(y'))=\{y-y'\}
   \]
   by K2. Dugundji applies because \(N(y)\) is metrizable and the prescribed subset is closed; the extension can take values in the convex hull of the prescribed vectors, which lies inside \(\Gamma_{c(y)}\). Normalization is therefore legitimate. If \(y\) has no neighbours, simply choose a constant map into \(\operatorname{int}T_{c(y)}\). Finiteness of \(V\) justifies the closed-set pasting on \(U\), and the orientation convention for \(w\) gives precisely the required agreement on \(U\cap(-U)\).

5. **The equivariant extension step is valid for arbitrary closed \(A\).** To remove any uncertainty about the references, one can supply this elementary argument:

   * Extend \(g:A\to\mathbb R^n\) continuously to \(F_0:S\to\mathbb R^n\), and set
     \[
     F(u)=\tfrac12\bigl(F_0(u)-F_0(-u)\bigr).
     \]
     Then \(F\) is odd and equals \(g\) on \(A\).
   * Thus \(F\ne0\) on an invariant open neighbourhood \(O\) of \(A\).
   * Choose a sufficiently fine antipodally invariant triangulation of \(S\). The simplices meeting \(A\), together with their faces, form an invariant subcomplex \(P\) satisfying \(A\subseteq P\subseteq O\). Define \(G=F/|F|\) on \(P\).
   * Extend over the remaining simplices, one antipodal pair at a time. A simplex of dimension \(j\le n-1\) has boundary mapping to \(S^{n-1}\), and this map extends because
     \(\pi_{j-1}(S^{n-1})=0\). Choose values freely on any remaining vertices. Define the extension on the opposite simplex by oddness.

   This proves the claimed extension without assuming that the original \(A\) is a subcomplex.

6. **The final cover has all the required properties.** Closedness and covering follow by pullback. Oddness and T2 exclude antipodal pairs. Each nonsingleton cell lies entirely in its assigned \(C_i\) and meets no other \(C_j\), because its image lies in the appropriate target interior. Singleton cells cause no saturation issue. Consequently \(\operatorname{sat}(C_i)=C_i\), exactly as claimed.

7. **The projection argument at the crux is correct.** Translate \(o\) to \(0\), and let \(W\) be the contact plane. Orthogonal projection preserves width in directions in \(W\), and diameter \(1\) gives
   \[
   \operatorname{proj}_W K
   \subseteq B_W(p,1)\cap B_W(q,1)\cap B_W(r,1)=R_T.
   \]
   Inclusion between two constant-width-\(1\) bodies forces equality: the nonnegative support-function deficits at \(u\) and \(-u\) sum to zero. Therefore the planar normal arc at \(p\) is contained in \(N_K(p)\).

   There is also a shorter proof of singularity: K3 gives the distinct normals \(p-q,p-r\in N_K(p)\); they make angle \(60^\circ\), and K4 supplies the intervening arc. The same applies to \(q,r\).

8. **Qualify two explanatory statements.**
   * The normal-space formulation does not evade a universal upper bound on the margins of resulting position-space partitions. What is established is a positive, uncontrolled margin, without needing an explicit band estimate.
   * The final “compact problem” sentence should explicitly retain the constant-width, three-contact scope and the dependence on Lemma X. Any broader reduction from arbitrary compact crux sets needs its separately proved reduction theorem cited. Numerical evidence for TRI2 is not a proof of Lemma X.
