# Row 4 in ℝ⁶ at r = 3/8: exact fan barriers and an orbit-hull rule

Paper proofs below, pending fresh review; no Lean claim. All distances are Euclidean. Let the four specified contacts be the vertices of a unit regular tetrahedron centred at 0, let V be their span and Π = V⊥. Put R = √(3/8). Admissible means X contains the contacts, lies in Ω = B̄(0,R) ∩ ⋂ B̄(p_i,1) and has diameter ≤1. The contacts force diameter 1 and minimum enclosing ball B̄(0,R): any other centre c has mean squared contact distance R² + |c|². A support of size ≤3 cannot attain R² = 3/8: the weighted pairwise-distance identity bounds its squared radius by (1−1/3)/2. Convex hulls preserve these constraints.

## 1. Two exact pair inequalities

Write x=(w,b) in V⊕Π. Realise V as 1⊥ in ℝ⁴ with p_i=(e_i−1/4·1)/√2. Put λ=1/4·1+√2 w and δ=3/8−|x|², so Σλ=1, δ∈[0,3/8]. Then |x−p_i|²=1−δ−λ_i, hence λ_i≥−δ. The nearest contact maximises λ. For y=(w′,c) use μ and ε analogously. Set F=δ+ε+λ·μ. The distance identity and shifted inner product are

    |x−y|² = 1−F−2 b·c;     F=(λ+δ1)·(μ+ε1)−4δε.                         (1)

**Same nearest contact.** If both maxima occur at i, normalise λ+δ1 and μ+ε1 to have sum 1. Each is a convex combination of uniforms on nonempty subsets containing i: order entries decreasingly with i first, and write the vector as a combination of uniforms on prefixes (weight k times the k-th drop). Between two such uniforms the dot product is |S∩T|/(|S||T|) ≥1/6: for size pairs 1,k it is ≥1/4; for 2,2 or either size 4 it is ≥1/4; for 2,3 it is ≥1/6; for 3,3 it is ≥2/9. With D=δ+ε,

    F ≥ (1+4D−8δε)/6 ≥ (1+4D−2D²)/6 ≥ 1/6,      0≤D≤3/4.                (2)

The 1/6 is exact for the outer body: take δ=ε=0 and uniforms on sizes 2 and 3 meeting only at i, with |b|²=1/4 and |c|²=1/3. A second useful bound: the largest entry of a nonnegative vector is ≥ squared norm divided by sum. With |λ+δ1|²=1+4δ²−2|b|², and (1+4δ)(1+4ε)≤(1+2D)², (1) gives

    F ≥ (1−2|b|²)(1−2|c|²)/(1+2D)² − D².                                (3)

For max(|b|,|c|)≤√(2/15), use (2) if D≥17/100 and (3) otherwise. The lower bounds are 8111/30000 and (11/15)²/(67/50)²−(17/100)², both >27/100. Thus nearest-contact colouring alone gives squared part diameters ≤299/300 for this slice. For min(|b|,|c|)≤5/32 and max≤R, split at D=9/200. The respective bounds are 23519/120000 and (487/512)(1/4)/(109/100)²−(9/200)², both >39/200. Since 2|b||c|≤5√6/64<24/125, (1) gives squared distance <997/1000. These inequalities hold on the closed cells (ties included).

**Parallel transverse fibre.** If b=c has norm q and |x−y|=1, (1) and nonnegativity of shifted coordinates give 2q²≤4δε, hence D≥√2 q. Also |w−w′|=1, so |w|²+|w′|²≥1/2 and D≤1/4−2q². Solving gives **q≤q*=(2−√2)/4**, sharp: in axes with tetrahedron p_i=(±1,±1,±1)/(2√2) (even minus count), take w=±e_j/2 with common b of norm q*. Squared contact distances are ≤5/8+q*²+1/(2√2)=1 and squared norms 1/4+q*²<3/8. The same pair at any smaller q is also admissible together with the contacts.

## 2. Centred contact-aligned regular seven-fan: exact worst case 1

For any transverse frame (n,f₀,f₁,f₂), n unit and the f_j forming a centred unit equilateral triangle in n⊥⊂Π, score by the seven unit regular-simplex sites

    A_i = (√(7/8) p_i/R, n/√8),       B_j=(0, (√7/3) f_j − (√2/3)n).

Scores are inner products with sites; their mutual inner products are −1/6. This is the family with contact sites aligned, zero apex, and only the Π frame adjustable. For a fixed i let v_i=p_i/R, w=v_i/(2√2), and take the full orbit Y={(w,b): |b|=1/2} together with the contacts. All orbit points have norm R, and their squared distances to contacts are 3/4−√3/4 (i) and 3/4+√3/12 (others). The orbit diameter is 1.

Subtract the same bottom axial score and divide all scores by √7/3. Writing b=u+zn with u⊥n, the top scores become (3/(2√2))⟨w,v_l⟩+kz with k=√(7/8), and the bottom scores ⟨u,f_j⟩. Set b=hf₀+(h/(4k))n, h=(1/2)√(14/15). Then |b|=1/2. At b and −b the top score i is 3/8±h/4 and the largest bottom score is h and h/2 respectively. Both gaps are 3/8−3h/4>0. The other top scores are strictly smaller, so the orbit antipodes are a strict same-label unit pair in every frame. Admissibility gives the matching upper bound 1. Arbitrary offsets and changes to the W alignment are not covered.

## 3. Guarded angular fan: exact barrier at all cutoffs ≤q*

Choose an arbitrary regular tetrahedron of unit sites f₀,...,f₃ in Π and use their closed nearest-site cones D_j (by largest inner product; ties arbitrary). The rule at cutoff s sends x to its nearest contact if |b|≤s or b∈D₀ is selected; otherwise it uses one of the three transverse labels from D₁,D₂,D₃. A frame, its distinguished D₀, ties and s may depend on X.

Build one compact X as the convex hull of the contacts, Y={(0,b): |b|≤1/4}, and both pairs (±e_j/2, (−1)^j q* u), j=1,2, for fixed transverse unit u and the W axes above. Within either pair the distance is 1. Interpair squared distances equal 1/2+4q*²<1. Pair-point to Y squared distances are ≤1/4+(q*+1/4)²<1; the other bounds follow from §1 and R²+(1/4)²<1. Thus X is admissible. D₀ contains no pair ±u: that would give all four site scores equal, hence zero, impossible at a unit u. Take a pair whose transverse fibre is strictly outside D₀. Mix both endpoints by the same weight t>0 toward a point in Y. For arbitrarily small t, the common transverse coordinate can be made of norm >q* and a unique transverse winner: take its target near (0,±u/4), with sign matching the fibre, avoiding the finite set of tie planes. The coordinate stays strictly outside D₀ by continuity. Then both points use the same transverse label for **every** s≤q*, at distance 1−t. Consequently the worst part diameter is exactly 1 for any such frame/cutoff, even with arbitrary tie-breaking. This does not block rules with a higher cutoff, a translated apex or individual recolouring within a fibre.

**Finite interpretation of both barriers.** For each T<1, use the strict winning pairs above (distance >T). In §3 use high norm >q*, so the pairs work simultaneously for all cutoffs ≤q*. Each pair keeps its strict labels on an open set of frames. Compactness of O(3) gives a finite subcover; the chosen pairs plus the contacts form a finite admissible obstruction at that T. Neither result asserts an uncolourable diameter graph.

## 4. Positive uniform rule when rotating the fibres keeps the diameter small

Define Sat(X)={(w,U b): (w,b)∈X, U∈O(Π)}. Let Δ≥0 and assume diam(Sat(X))²≤1+Δ. All Π-invariant admissible sets satisfy Δ=0, including all admissible full-orbit hulls. Use §3's rule with fixed cutoff 1/8 and any Π frame. Every same-label pair either has the same nearest contact and at least one norm |b|,|c|≤1/8, or has both norms ≥1/8 and shares a Π cone. In the first case (1)–(2) give squared distance ≤5/6+√6/16<79/80. In the second case the angle inequality for that cone is b·c≥−|b||c|/√3. Rotation of the two points independently gives |w−w′|²+(|b|+|c|)²≤1+Δ, hence

    |x−y|² ≤ 1+Δ − 2|b||c|(1−1/√3) < 79/80+Δ.

For completeness, the cone is spanned by the three rays −f_l with l≠j (the nonnegative ray coefficients are proportional to the three score differences). Their Gram matrix is positive multiple of M=I−J/4. Minimise aᵀMd over a,d≥0 with aᵀMa=dᵀMd=1. This product of compact sets has a minimum m; m<0 from distinct rays and m>−1 since equality would require d=−a. In a positive coordinate of a, stationarity of the normalised quotient gives (Md)_i=m(Ma)_i; analogously on the support of d. Thus on the h common coordinates a_i=Σa/4 and d_i=Σd/4. On the k a-only coordinates a_i=(Σa−Σd/m)/4, and analogously on the l d-only coordinates. Summing gives m²=kl/((4−k−h)(4−l−h)), with k,l≥1, k+l+h≤3. The values are 1/9, 1/3 and 1/4. This proves the inequality.

Thus **T=√(79/80)** is a strict finite margin at Δ=0; at Δ≤1/160, **T=√(159/160)** works. Closure does not increase the stated diameter bound, and a subpartition is obtained by assigning overlaps arbitrarily. The rule covers compact and bounded sets directly. In particular the arbitrary-X obstruction in §3 cannot be Π-invariant; its two same-fibre unit pairs at q*>0 cause saturation diameter >1. At the larger cutoff 5/32, the same proof using §1's mixed bound gives T=√(997/1000) for Δ≤1/160: the high-pair gap 2(5/32)²(1−1/√3) exceeds 1/160+3/1000. At this cutoff the equal-fibre obstruction does not apply; different transverse directions can still create conflicts.

**Near-top transfer in this subclass only.** Fix Δ≤1/160 and any relaxed T′∈(√(997/1000),1). For four-contact sets with squared radius sufficiently close to 3/8, use the same saturation bound with Π perpendicular to the actual contact span. Otherwise a sequence of compact counterexamples tends to r=3/8. Rotate their spans to one V and take a Hausdorff-convergent subsequence in the common compact ball, together with their contact vertices and weights. The weighted distance identity `2r=Σ_{i,j} λ_i λ_j |p_i−p_j|²≤1−Σ λ_i²≤3/4` forces equal weights and all unit edges in the limit. Saturation is 1-Lipschitz in Hausdorff distance (rotate approximants by the same rotation), so the limit meets the same bound. Its seven parts of diameter ≤√(997/1000) extend by thickening in the approximating sets, adding at most twice the Hausdorff distance per diameter. This contradicts the relaxed threshold. This proves no full-row or unrestricted endpoint claim.

## 5. Above-barrier screen and next family

**Three-circle screen at cutoff 5/32.** In the same V axes let a²=1/4−t², h=3/20, t=1/22. For each of three transverse centres u_j at 120° in a plane, include `(±a e_j, h u_j+t v)` for every unit v⊥u_j. Take their union with the contacts and then the convex hull. Each point has squared norm 1/4+h²; contact distances have square ≤5/8+h²+√15/11<1. Across different circles the squared distance is ≤2a²+4(h²+t²)<1. Within a group the only unit pairs are opposite V signs with opposite v. Their q²=h²+t²>(5/32)². Hulls create no other unit pairs: in convex representations of the endpoints, equality in the triangle inequality forces every cross difference to equal the same unit vector, so each endpoint was already a generator. These pairs cannot share a nearest contact, as the maxima for ±a e_j are disjoint.

There is a surviving frame for this exact witness. Keep the Π sites proportional to `(1,1,1),(1,−1,−1),(−1,1,−1),(−1,−1,1)`; take the u_j at 0°,120°,240° in the plane of the first two columns of the rotation of quaternion `(8,11,−5,−37)`. `verify.py` checks over ℚ(√3) that in each B cone no circle pair is both present. For a centre u outside the cone, both endpoints in the cone would put their midpoint h u inside, impossible. Otherwise first form the bounded polygon in u⊥ given by `|n_l·v|≤n_l·u` for the three site-difference normals n_l. A pair in the cone would give a vector of length t/h in this polygon. The checker confirms independence of the normals and nonparallel strips in the tested plane, enumerates every feasible intersection of two strip sides (up to sign), and bounds each norm strictly below t/h. Convexity of norm gives the same bound on the polygon. Hence all closed cells have diameter <1 on this compact X. This is a certified survivor on one witness, not a universal rule. The floating proposal stopped at frame 225; no expansion. Replay from the repo root:

```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 \
  bash .scratch/memcap.sh 290 20 uv run --no-project --with numpy python -O Borsuk/agents/n6row4/verify.py
```

Expected: exact margins OK; two of nine centre/cone combinations need strip checks (other seven have a negative centre margin). A deliberate `t/h → 1/100` mutation fails with `captured chord`.

**Next family: flexible two-label guard.** Use cutoff 5/32. Keep low points and high D₀ points at their nearest-contact colours. Give each high point in D_j, j>0, a choice of that nearest contact and transverse label j. For each pair at distance ≥√(997/1000), forbid both contact choices when their nearest labels agree, and both transverse choices when their transverse labels agree. These are Boolean clauses with two literals; low points cannot constrain a same-contact choice by §1. Aim: an orientation with satisfiable clauses for every finite X, or an exact all-frame blocker. This mechanism repairs §3 on that hull (all points have |b|≤1/4, so the nearest-only slice bound applies) and includes the successful assignment in §4. The new obligation is controlling alternating implication paths between high points; no claim it is proved.
