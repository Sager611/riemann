# Review request: two six-part theorems

Please check the following **paper proofs** independently. The [full derivations](PROOF.md) include all numerical inequalities, proof of coverage, and replay commands. Neither [the map](MAP.md) nor the claims in the external literature are inputs to the two new bounds.

For compact X⊂ℝ⁵ of diameter 1 centre the minimum ball at zero and call its squared radius r. Choose a minimal support of contacts pᵢ with 0 in their convex hull.

## A · r≤.2933, dependent on X

Claim: six simplex cones in a suitable orientation give diameters ≤.999999.

Proof. In sum-zero coordinates a unit vector of cone i is −Pp/|Pp|, P the centring projector, p≥0, pᵢ=0. A pair at distance ≥H=.999999 has negative dot between unit directions ≥M=H²/(2R²)−1, R²=.2933 (maximize over the two radii at corners). Project Pp onto the cone: the projection is −Pq with qⱼ=(h−pⱼ)₊ off i and qᵢ=0, 6h=Σ(p+q). Indeed the residual has nonnegative entries off i and vanishes on the support of q, so is polar and orthogonal to the projection. The scalar equation has a unique positive root by slopes.

Normalize h=1. Write T=supp q, S the other off-i indices, s=|S|, t=|T|, A=(s+1)/s. Then Σ_S p=s+1, so s>0; t>0 by the dot bound. With V denoting sum of squared deviations within a block, orthogonal decomposition gives |Pp|²=A+V_S+B where B=|Pq|². The projection ratio ≥M gives B≥.9866(A+V_S). But B≤max_{0≤k≤t} k(6−k)/6 by maximizing the convex quadratic at box corners. Its maximum divided by A for t=1,2,3,4 is 2/3,1,1,3/4. Thus negative dot is always ≤1/√2, and here the split must be 2+3. Bounding any positive qⱼ by .9 would reduce the respective maxima for t=2,3 to ≤1.21,1.41, too small. Hence b=mean_T p<.1. Now B/A=(1−b)²+V_T/A≤1−2b+5b² since V_T≤t(t−1)b². This gives b<.007 and V_S/A≤.0134/.9866.

For a,d the normalized negative centred indicators of S,T, a·d=−1/√2. In their plane the primary endpoint has component (√2a+bd)/√N, N=|Pp|²/A≥1.9866. Its perpendicular-to-a in-plane error is ≤b/√(2N)<.0036. The orthogonal within-block errors √(V_S/(AN)), √(V_T/(AN)) are <.083,.0101. Hence its dot with a exceeds .9964 and distance to a is <.085. The second endpoint must have primary block T: any noncomplementary primary vectors have dot ≥−.5 by intersection counts, and .17 error cannot reach −M. Both radii exceed .9985R since R²(1+.9985²+1.414214·.9985)<H².

Order the endpoints by block sizes 2 then 3. There are 60 labels (cone and split). In the plane of a,d rotate a toward d, fixing both deviation spaces. Among 61 phases jπ/122 from any starting frame, two occurrences of the same label would put the earlier first and later second primary directions at angle 3π/4+θ, π/122≤θ≤π/2−π/122. Their negative dot exceeds .7249 by the sine and cosine Taylor bounds. With errors it still exceeds .7249·.9964²−2·.0036−.0036²−2·.083·.0101>.7107, giving squared distance >2R²·.9985²·1.7107>1. Impossible. Closed endpoint enclosures give compact frame events, each of Haar measure ≤1/61 by right invariance; the union has measure <1. Assign ties arbitrarily.

## B · fixed for the support

Claim: Ω=B(0,√r)∩⋂B(pᵢ,1) for six support contacts splits into six parts of squared diameter ≤.9995 if d=Σ_{i<j}(1−|pᵢ−pⱼ|²)≤1/6 (in particular every X at r≥33/80), or if the frame test below holds. This covers regular supports for r≥.364. At Jung equality the aligned rule gives diameter ≤.916.

Proof. Scale by √2. Write zᵢ=√2pᵢ, qᵢ=Peᵢ. **Frame test:** in orthonormal coordinates |zᵢ−a qᵢ|≤e for each i, .93≤a≤1, 0≤e≤.1, and .7075−r+.765e≤.368a. For regular supports use a=√(12r/5), e=0 and square at .364.

With Δ the off-diagonal defect matrix (zero diagonal), g=1−2r, the Gram matrix is I+Δ−gJ. Thus the positive barycentrics satisfy (I+Δ)λ=g1, λᵢ≤g, 6g−1=Σ_{i<j}Δᵢⱼ(λᵢ+λⱼ). At r≥33/80, m=6 by the row tops and (1−4g)d≤6g−1 gives d≤1/6. Under this defect bound, 6g−1≤2gd implies g≤3/17. On the sum-zero space A=√(I+PΔP) exists since ‖Δ‖≤d by summing single edges. The points A(eᵢ−λ) have the required Gram matrix. In these coordinates
zᵢ−qᵢ=PΔ(eᵢ+λ)/2+((I+A)⁻¹−I/2)PΔ(eᵢ−λ)
by Pλ=−PΔλ and the square-root identity. The second term has norm ≤.023d by the spectral range [√(5/6),√(7/6)] of A and |eᵢ−λ|²≤11g−1≤1. For the first, each unit edge contributes before halving at most 2g if nonincident or |s qⱼ+t qᵢ|≤√(5/6)s with s=1+λᵢ,t=λⱼ (5t≤2s). Both bounds are <1.074. Hence e=.094, a=1 suffice since r≥7/17.

For x∈√2Ω put u=|x|². Contacts give xⱼ≥−(1−r−u/2+e√u)/a ≥−b(u), b=.368−k(u−.585), k=(.5−e/1.53)/a∈[.43,.538] using √u≤.765+(u−.585)/1.53. At Jung take b=7/12−u/2. All offsets are positive. Use the six largest-coordinate cells. If x,y share maximum i, v=|y|², q=u+v, B=b(u)b(v), then
D=|x−y|²≤min(q+√(2uv), 2q/3+10B−uv/(18B)).
Indeed the cone angle was proved in A. Summing (xᵢ−xⱼ)(xⱼ+b(u))≥0 gives xᵢ≥u/(6b(u)); retaining term i of the offset product gives x·y+6B≥(b(u)+u/(6b(u)))(b(v)+v/(6b(v))). The mixed terms use u b(v)/b(u)+v b(u)/b(v)≥u+v by monotonicity.

[Exact rational boxes](check.py) on [0,5/6]² and four consecutive slope intervals bound D<1.999 (Jung: 1.678112). On each square use upper q,uv in the first bound, upper q,B and lower uv in the second, maximizing each offset independently at corners. All four closed children are required on a split. Independently [the Lean proof](Envelope.lean) checks the scalar conclusion by quartic positivity after bounding B by the squared mean offset. Undo the scaling. Both proofs apply directly to compact sets; restricting from the closure handles bounded sets.

## Review focus

- Check projection signs, complementary labels, the phase order at the wrap and the swapped block errors.
- Check scale, the two defect implications, polar-frame identity and mixed-term inequality.
- Check the translation of (1) into each certificate. Only the scalar implication is Lean-checked; the overall proofs await a verdict. The middle rows, including three contacts at 1/3, stay open.
