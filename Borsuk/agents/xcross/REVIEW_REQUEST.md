# Open3 / PLE: review packet

**Decision:** the 24-point angle obstruction cannot be realized. A whole-row W cutoff covers every short edge by own-colour-safe deep vertices, but no deep-only cover need extend to V2. Allow shallow endpoints or keep some short edges in the bipartite remainder. Open3, PLE and V2_Q remain open. Analytic arguments below await reviewer; finite certificates are exact.

## Setup

Admissible X ⊂ ℝ⁴ has diameter ≤1, contained in B(0,√r), with three planar contacts p_i of norm √r whose triangle contains 0. Write x=(u_x,b_x) ∈ W⊕Π. Work on 1521/5000 ≤ r ≤ 1/3, T=999/1000; far means distance ≥T. Patch: |b_x|>1/4. Owner i means u_x in the closed nearest-p_i cell. Q consists of patch points with a far patch partner in a common closed cell. V2 assigns each point in Q its owner (a closed-cell choice) or shared colour 3/4, properly. C1/L2′ (open3b) and Lemma U/R0 (ple3) give PLE from V2. The converse is not known: a geometric V2 obstruction alone would not disprove actual PLE lists.

## 1. Triangle transport: outcome B

For any far triangle a,b,z, the variance identity gives |a+b+z|² = 3Σ|x|² − Σ|x−y|² ≤ Δ := 9r−3T². Negative Δ forbids triangles. If a,b,z′ is another far triangle, then

    |u_z−u_z′|² + (d−d′)² + 2dd′(1−cos φ) = |z−z′|² ≤ 4Δ,

where d=|b_z|, d′=|b_z′|, φ=angle(b_z,b_z′). This follows by subtracting the two bounded sums and using the triangle inequality. A path of k such twin steps has endpoint squared distance ≤4k²Δ.

Index the 24-point obstruction by i mod 24. The exact generator of ple3 puts θ_i=15i+1/3 degrees and owner i mod 3. Its edges are precisely cyclic index separations ≥7: separations ≤6 fail both tests, and same-owner separations ≥7 start at 9. Each vertex has an opposite same-owner neighbour. An independent set fits in seven consecutive indices: relative to any member all indices lie in [−6,6], and the two extremes must differ by ≤6. Thus each shared colour covers ≤7 and each owner colour ≤3, giving 23<24. For the geometry, (z,z′;a,b) triples of data are (0,3;10,17), (3,6;13,20), (6,7;14,22). All required edges are present, as is (0,7). But 36Δ ≤ 215892/10⁶ < T². This excludes even a non-induced realization with arbitrary b-angles and owners. If the original b-angles are prescribed, the first twin step alone is impossible: φ=45° gives b-distance² >1/32 > 4Δ. No dimension assumption needed for the arbitrary-angle exclusion.

## 2. Deep/shallow capacity on the full row

Set d²(r)=179/300−(7/5)r and λ=7/40. Deep means |u_x|²≥d²(r); shallow otherwise. Short means a far patch pair with cos(angle(b_x,b_y))≥−λ.

**Claim D.** For any owner i, every deep x of owner i satisfies |x−q_i/4|<T/2, where q_i=p_i/√r. Thus deep points take their own colours without conflicts, including at closed-cell ties. Every short edge has a deep endpoint.

**W support.** Let M=arccos(1−1/(2r)) and δ=2π−2M. The consecutive contact gaps are ≤M by diameter and centre containment (each gap ≤π), hence ≥δ by summing. Set ℓ(r)=−cosδ=1−2(1−1/(2r))². For x in cell i, use coordinates u=(h,t) at q_i. The nearest-angle condition gives h≥|u|√(1−1/(4r)). Choose the contact across q_i from u. If the opposing gap is g and the near-side gap g′, the unsigned angle θ from q_i to u satisfies 2θ≤g′ and 2θ+g+δ≤2π. Thus θ+g ∈ [θ+δ, 2π−(θ+δ)]. Its cosine is at most cos(θ+δ). The cap |x−p_j|≤1 at this opposing contact gives

    ℓ(r)h + √(1−ℓ(r)²)|t| ≤ (1−r−s)/(2√r),  s=|x|².

**Radius proof and exact certificate.** A violation of |x−q_i/4|<T/2 needs h≤2s−(T²/2−1/8)<H(s):=2s−187/500. Split the r interval into six equal closed slices [a,b]. Put D=d²(b), A=ℓ(a), B=↓√(1−ℓ(b)²), ρ=↓√a, h₀=↓√(D(1−1/(4a))), where ↓ rounds down to 10⁻⁶ rational by integer square root. The monotonicities give h≥h₀ and |t|≥√(D−h²) whenever h²≤D. The violation requires s≥s₀=(h₀+187/500)/2. On [s₀,b], define L(s)=(1−max(a,s)−s)/(2ρ). Then the cap requires

    g(h):=Ah+B√(D−h²) ≤ L(s),  h₀≤h≤H(s).

`check.py` verifies 0<s₀<a<b, 0≤h₀≤H(b)<√D, A>0, B>0, and g(h₀),g(H(s))>L(s) at s=s₀,a,b in every slice (36 checks). The square test verifies B²(D−h²)>max(0,L(s)−Ah)². Concavity in h reduces to both endpoints; g∘H and the constant g(h₀) minus piecewise affine L are concave on each s subinterval. Thus the cap is contradicted everywhere, including endpoints. No lower bound on the contact weights is assumed.

**Short edge proof.** For shallow x,y, let a,c be their W lengths and b,d their Π lengths. At a short pair, −x·y ≤ ac+λbd ≤ λr+(1−λ)d²(r), since ac+bd≤r by Cauchy. Both row endpoints satisfy (1+λ)r+(1−λ)d²(r)<T²/2 by fractions; the expression is affine. Thus |x−y|²<T², contradiction. The bound uses actual W/depth, not just owner labels or angles.

**List implication.** Deep points may be assigned existing own colours (L2′) simultaneously. If the shallow far graph is bipartite, use 3/4 on it; this gives PLE (and V2 restricted to Q). In particular each shallow component may lie in any closed b-arc of length 2 arccos(−λ): bisect into two arcs; no far edge of shallow points fits either arc. Any PLE failure must contain a shallow odd cycle, with length ≥5 when r<T²/3. This criterion is uniform at T; it does **not** establish bipartiteness across the row.

## 3. Why preassigning only deep endpoints is insufficient

**Exact selective-cover barrier.** At r=1/3, P=(p₀,p₁,p₂), F=(f₀,f₁,f₂) are equilateral frames in W and Π, with diag Gram 1/3, off diag −1/6 and sums zero. In basis (p₀,p₁,f₀,f₁) take the following representatives, divided by 10⁸:

| orbit | representative numerator |
|---|---|
| Z | (1000,0,99950000,0) |
| X | (77289289,−8223388,−33485976,32978048) |
| Y | (−26509265,44685484,−69362708,−84656354) |

Rotate both planes simultaneously by 120° and 240° to get Z_i,X_i,Y_i, i=0,1,2. Include the three contacts: their mean squared distance to any centre c is 1/3+|c|², certifying the minimal ball. `selective.py` verifies ball, all distances, unit diameter, patch depths, and unique owners i,i,i+1 mod 3. Only X_i are deep. Far edges include Z_iX_i, Z_{i+1}Y_i, X_iY_i and the Z triangle. Thus all nine patch points are conflicted. X_iY_i is short, forcing X_i into O in **any** rule demanding a deep endpoint in O on every short edge. Then no Z_i can take its unique owner and the triangle cannot take 3/4. V2 itself succeeds: in Z,X,Y order use (0,3,4;4,1,2;1,3,4). The checker verifies all far constraints and that this colouring covers every short edge by O, now allowing the shallow Y₀. Not a full V2 or PLE failure. (The symmetric orbit template was constructed to have the required matches; rounded numerators checked exactly.)

**Freeze-all fails even with actual lists.** The C15* template at r=1/3: with R=1/√3 and unit equilateral q_i=p_i/R, e_j=f_j/R in the two planes, take contacts, poles (0,Re_j) and nine crowns (q_i/2,−Re_j/2). The crowns are deep and are patch points since |b|²=1/12; poles are shallow. All on the sphere. Contact-pole distance²=2/3, contact-crown distance²≤2/3+R/2<1. Distinct poles have distance²=1; pole-crown distance²=1 at matching j and 1/2 otherwise. Crown-crown distance²≤3/4+1/4=1. Freezing each crown to W label i deletes all three contact colours from each pole, which leaves a unit triangle with two colours. This is the old C15* obstruction repurposed for the new freeze-all rule, not a new PLE falsifier at β=1/4.

## 4. Actual-list filter: one rigid owner ⇒ no triangle

Call a patch point rigid at i if it lies in cell i and the squared W-distance gaps to both other contacts are >1/20. By L2′ every point with actual list {i,3,4} is rigid at i. If r<T²/3, TF excludes all triangles. Otherwise write 0=Σw_j p_j, Σw_j=1, w_j≥0. Identity r=Σ_{j<k}w_jw_k|p_j−p_k|²≤(1−Σw_j²)/2 implies (w_i−1/3)²≤(4/9)(1−T²)<(1/24)². For rigid x,

    2 u_x·p_i = Σ_j w_j [2u_x·(p_i−p_j)] > (1−w_i)/20 ≥ 1/32.

So h=u_x·q_i>√3/64, and every such x lies in a ball centred at (√3/64)q_i of squared radius ≤ r−3/4096. Since 3(1/3−3/4096)<T², TF applies to the rigid same-owner class. This only excludes triangles in this class; it does not make the full list extension automatic.

## Remaining list problem

With chosen owners, let H be the same-owner far graph and S the short far graph. The stronger split is: O independent in H, meeting every edge of S and every odd cycle of G_T[Q]. The first two conditions are 2-CNF; D satisfies them before the odd-cycle clauses. Section 3 shows that adding those clauses can force a shallow endpoint into O. Alternatively fix b-hemispheres and require O to cover edges internal to either hemisphere, not all S. This is the ple3 HALF 2-SAT formulation; the missing uniform step is excluding mutually contradictory implication paths for some cut. Neither formulation is established here.

## Replay and compact bridge

`bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -B -O Borsuk/agents/xcross/check.py` and repeat with `selective.py`. No approximate comparisons in either checker. The uniform finite sufficient criteria above extend to compact admissible X when true for every finite subset with contacts adjoined, by R0/FiniteMargin (proper finite colourings at one T give diameters ≤T). All finite counterexamples here to a restricted rule are already compact. Missing: a uniform split with adaptive shallow own choices, or a list extension that uses non-owner colours. Do not fix the deep cover; it can be unextendible.
