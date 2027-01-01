# A width-one example separated from every axial body

This example belongs to the [diameter-line class](DEFECT.md) whenever the line tolerance is at least 3/256000. It is not in the [Hausdorff neighborhood](STABILITY.md), even after moving the comparison body. The construction strengthens the parameters of [the original example](../helpers/rotfreeexample/RESULT.md).

Fix orthonormal q,b,c in ℝ⁴. On the unit sphere write t=q·u, x=b·u, y=c·u. Define

    P=x³−3xy²,    g(t)=(t²−1/4)²,
    h(u)=1/2+(99/1600)T₃(t)+P g(t)/16000,    T₃(t)=4t³−3t.

**Width and centre.** The curvature operator ∇²T₃+T₃I on the sphere has eigenvalues −8T₃(t),−8t³,−8t³. Thus the first two terms of h have curvature ≥I/200. For ambient derivatives, |P|≤1, |DP|≤3, ‖D²P‖≤6; on the sphere ‖∇²P‖≤9. Similarly |g|≤9/16, |g′|≤3, |g″|≤11 and ‖∇²g‖≤14. The product rule gives ‖∇²(Pg)+Pg I‖≤10·9/16+18+14<38. Since 38/16000<1/200, the homogeneous extension of h is convex (positive tangential Hessian; on lines through 0 use h(u)+h(−u)=1). It is a support function of constant width one.

Using |P|≤1−t² and 1−T₃(t)=(1−t)(2t+1)² gives |Pg|≤(9/8)(1−T₃(t)). The maximum h=899/1600 is attained at t=1 and t=−1/2. Contacts in directions q, −q/2±√3 b/2 sum to zero. Hence the circumcentre is 0 and R²=808201/2560000>.314.

**Line defect.** Every diameter line is x(u)+ℝu where x(u)=h(u)u+∇h(u). If u is not parallel to q its distance to ℝq is the length of the projection of x(u) onto ⟨u,q⟩⊥. Only gDP/16000 contributes. Since |DP|=3(x²+y²) and

    1/16−(1−z)(z−1/4)² = z(z−3/4)²,

this distance is ≤3/256000. At either pole the two lines coincide.

**Separation from all rotated or translated axial bodies.** On S³ the degree-three projector Π₃ has kernel 16Z(u·v) for probability measure, where Z(t)=2t³−t. Indeed the harmonic dimension is 16, Z(1)=1 and the rotationally invariant kernel has constant diagonal. In particular its sup norm as an operator is at most 16. Direct projection gives

    Π₃h=A Z(t)+D P,     A=99/800,     D=3/1280000.

Here T₃=2Z−t and P is harmonic. In degree three the cosine sector of frequency three in the b,c plane is one-dimensional, so the coefficient for Pg is the average of g with weight (1−t²)^(7/2). The second and fourth moments of t with this weight are 1/10 and 1/40, giving 3/80.

An axial support about any unit v, plus any translation, has degree-three part B Z(v·u); a translation is degree one. Suppose the Hausdorff distance were ≤ε=10⁻⁷. Evaluating the projected difference at q and v, with m=q·v and s=√(1−m²), gives

    |A−B Z(m)|≤16ε,    |B−A Z(m)−D P(v)|≤16ε.

Therefore |B|<1/4 and (A−D)s²≤32ε since |P(v)|≤s³ and 1−Z(m)²=(1−m²)(1+4m⁴). In particular s<.006. Take the average of the six samples at u=b cos(jπ/3)+c sin(jπ/3) with alternating signs. This extracts D from Π₃h and has absolute value ≤|B|s³/2 on the axial harmonic, by the triple-angle identity. Consequently D≤16ε+.006³/8<3/1280000, a contradiction.
## A second example with genuinely bad frames

For the preceding smooth example the actual count B vanishes; see the [midpoint check](CERTIFICATE.md#midpoint-check). To make the signed averaging nontrivial let h_*=(h+h_RT)/2, with h_RT the revolved Reuleaux triangle along the same q as in [PROOF.md](PROOF.md). Both sets have the three displayed radial contacts, so the new radius is (899/1600+1/√3)/2. Line defect is at most 3/512000, since the axial summand has zero transverse offset.

The projected degree-three harmonic of h_RT is Z/(2π). Indeed for 0≤t≤1 one may add t/√12 to h_RT−1/2 without changing its degree-three component. This gives (1−√(1−t²))/2 below √3/2 and (√3 t−1)/2 above. Its integral against Z(t)√(1−t²) on [0,1] is 1/128 by substitution t=sin θ. Multiply by 64/π for the coefficient. Thus the same separation argument works for h_* with A_*=(A+1/(2π))/2, D_*=D/2, ε=5·10⁻⁸: again |B|<1/4, s<.006, and 16ε+.006³/8<D_*. This body is beyond both explicit Hausdorff neighborhoods.

Take a transverse normal u perpendicular to b,c. Both the perturbing term and its gradient vanish there. The diametral chord in direction u has midpoint −m q with

    m=(3·99/1600+1/√12)/2 > 1/√20.

Its endpoints have equal squared norm 1/4+m²>.30, hence mutual cosine strictly greater than −2/3. Two unit directions in the **interior** of one simplex cone realize this angle: the extremal pair from the cone lemma can be approximated in the interior, then joined there continuously to equal directions. A proper rotation maps the chord's endpoint directions to these directions. Strict inequalities persist on an open set. Thus Pr(B>0)>0, and the [diameter-line theorem](DEFECT.md) still gives the strict weighted sign.
