# Q10 wave 2: all top cells safe; bottom-frame selection remains open

**Claims for review.** At phase zero and the wave-1 axial shift, every top cell has an absolute uniform subunit diameter on the admissible endpoint region, in every frame, without orbit compatibility. Three bottom score deficits can be equalized on SO(3), but an exact input makes all three equal and strictly bad. A second exact input defeats both signs of one support-balanced axis at every azimuth and phase. A tilt repairs that input. These are not a general Q10 proof or an all-frame obstruction.

## 1. Top-cell certificate (arbitrary asymmetric sets)

Normalize the ball radius to 1, diameter to √3 and shift to H=2/5, as in [wave 1](REVIEW_REQUEST.md). Scores are `A_i=2a_i·w+c·b−H`, `B_j=−c·b+H+2f_j·b`, and `m(b⊥)=max_j f_j·b⊥≥|b⊥|/2`. By contact rotation use top cell A₀. In its W coordinates write `w=s a₀+√3 h₀ u`, `h=|h₀|`, `z=c·b`, `t=|b⊥|`. Necessary conditions for a closed A₀ winner:

- `0≤s≤1`, `0≤h≤1/2`, `−1≤z≤1`, `0≤t≤1`. The h bound follows by comparing the h-coordinate with the opposite signed contact's, at distance ≤√3.
- `s≥h` (other top scores); `s+z−t/2≥2/5` (bottom scores).
- `N=s²+3h²+z²+t²≤1`, `N+s+3h≤2` (ball and the farther of contacts a₁,a₂).

For a pair in the same top cell, squared distance is at most `(s−s′)²+3(h+h′)²+(z−z′)²+(t+t′)²`. Equivalently one can bound by `N+N′−2(ss′−3hh′+zz′−tt′)`; this is the same expression with exact parameters but gives another interval bound using the independent norm constraints. Order by s≤s′.

`top_cert.c` covers the stated product of closed boxes. Each coordinate is an integer multiple of 1/S at interval ends (S=1024); inequalities are scaled by S or S². Endpoint rejection uses upper bounds on `s−h` and `2s+2z−t`, lower bounds on N and N+s+3h (z² minimum includes zero if bracketed). Pair tests take the smaller of the two distance upper bounds: bound differences/sums by extrema; bound N by `min(1,2−s_lo−3h_lo)` and `zz′` below by the minimum of four corner products. A box is closed only by impossible endpoint/order or strict D²<3. Otherwise bisect a coordinate into both closed children; budget or unsplittable boxes fail. All intermediates are <64 S² in absolute value, except the independent count (≤5,000,001); arithmetic is signed 64-bit. No sampling or float operation.

Replay `cc -std=c17 -O2 -Wall -Wextra -Werror Borsuk/agents/q10phase/top_cert.c -o /tmp/q10phase_top` then `/tmp/q10phase_top`: 1,371,463 boxes; squared distance ≤3145696/1048576 before dividing by 3. This also covers score ties. `--mutate` changes H to 1/5 and must fail.

## 2. Cyclic equalization and why it does not suffice

**Continuous equalization.** Let R range over SO(3) on Π. For any continuous three real quantities Q_j(R) cyclically permuted by rotating the template 120° about its axis, there is an R with Q₀=Q₁=Q₂. Otherwise the nonzero Fourier component `G=Q₀+ωQ₁+ω²Q₂` (ω=e^{2πi/3}) gives a continuous map to S¹ after normalization. Along a full spin of the template around the axis the image winds a number ≡±1 mod 3, by cyclic equivariance on each third of the loop (lift its argument). But twice the spin is null-homotopic in SO(3), so the winding must be zero. Contradiction.

Apply to `Q_j(R)=max_{|x−y|=√3} min(g_j(x),g_j(y))`, over the compact pair set of a given admissible X, where `g_j=min(H+f_j·b−c·b−max_i a_i·w, min_{ℓ≠j}(f_j−f_ℓ)·b)`. This is continuous by the uniform continuity of the score margins on compact X. `Q_j≥0` iff a unit pair is in the closed bottom cell. If even one cell is good at an equalizing frame, all are good, and §1 handles A. The tempting premise “not all three can be bad when equal” is false:

**Strict three-cell witness.** Fix a frame, write `g*_j` for f_j rotated 90° in the transverse plane, and choose residual orthonormal vectors `u₀=c,u₁=a₀,u₂=u` perpendicular to that plane. Add the six points

`x_{j,±}=f_j/2 ± (g*_j/√2+u_j/2)`

to the contacts. Each has norm 1, and |w|≤1/2 bounds every squared contact distance by 3. Each matched pair is at distance √3. For different j the residual dots vanish. Same endpoint signs have dot −3/8; opposite signs have dot `1/8 ± √(3/8)>−1/2` (since √(3/8)<5/8). So all other non-contact pairs are strictly shorter. At both endpoints f_j uniquely wins the bottom comparison with exactly `3/4−√(3/8)>0` margin in g_j units. Since either w or z is zero and the other has norm ≤1/2, the top comparison gap is ≥2/5 for every phase, larger than that bottom margin. Unit pairs involving contacts cannot increase Q_j (at a contact each bottom gap to the top maximum is negative at phase zero). Thus all three Q_j are equal and positive. Rotating the azimuth by 60° puts the two planar directions of each matched pair in distinct open bottom wedges; phase zero plus §1 is then good. The example does not defeat all rotations.

**Single support ring barrier.** For a tilted C₃ ring d_j in Π, equalize `h_X(d_j)−h_X(−d_j)` by the same lemma. All three can be taken nonpositive: a reflection preserving the template ring as a set, composed with −I, is proper and maps the ring to its negatives. Thus three positive supports ≤√3/2 are always available. They are insufficient as a pointwise criterion, even with `h_X(c)=h_X(−c)`. Let A be the common lateral length of d_j. If A≤√3/2, add `b±=f₀/2±(√3/2)g*_0` to the contacts. They are equatorial, obey all slot bounds, and are at distance √3 in closed B₀. Mix toward their midpoint for strict pairs approaching √3. If A>√3/2 use `b±=f₀/2±(√3/2)c` (wave 1), strict in B₀. Each has dot against every slot ≤ `A/2+√(3(1−A²))/2≤√3/2` (angle difference at least 30° in the two-component bound). Both test sets are admissible and axially balanced. This refutes using the vacancy inequalities alone, not exploiting extra information at equalizing frames.

## 3. Support balancing the axis cannot alone select its azimuth

Let c be fixed; in Π add to the contacts the normalized points

`p±=±(√3/2)c`, `y±(v)=±s c+r v` for v∈{u,v₀}, with `s=5/(4√3)`, `r=√23/(4√3)`, and u,v₀ unit lateral vectors 60° apart.

The projection supports at ±c both equal √3/2. Norms are ≤1, all contacts are within √3, and the squared diameters attained are 3 for p₊p₋ and p₋y₊(v), p₊y₋(v). All other pairs are shorter: opposite ring signs give squared distance at most `4s²+r²=123/48<3`; same sign at most r². Distances from a tip to its same-sign ring are smaller than to the opposite ring. For either signed axis take its lower tip, tied among B cells but strictly above A. Its upper ring partners beat all top scores for every azimuth since `s<H+r/2` (equivalently `10<16√3/5+√23`). At least one lateral direction u or v₀ is not a bottom boundary (boundary rays are 120° apart). Select its strict B winner. The lower tip is in that closed cell, and convex interpolation toward the partner gives two strict winners at distances tending to √3. This works for all phases (w=0).

Take the convex hull for the strict-margin obstruction: all balls and diameter bounds persist by convexity. For each T<1, strict pairs above T√3 persist on open neighborhoods in the compact family of both signed axes and all azimuths/phases; finitely many suffice. Include contacts. This finite witness is only for the restricted axis family. Tilt the axis to u at phase zero: p₊p₋ have opposite nonzero lateral projections; projections of p₋ and y₊ (respectively p₊ and y₋) differ by more than 120°, since the extra lateral component has size ≤r sin 60°<s, so the angle is at least 135°. No common bottom cell, §1 handles top cells, and contacts uniquely win their A labels. No additional unit pairs arise in the finite convex hull: equality in the strictly convex squared norm of a convex combination of differences of generators forces all positively weighted differences equal, hence each endpoint is a generator.

## 4. Exact good frame for the non-invariant Veronese body

Use normalized points `x(v)=√(3/2)(vvᵀ−I/3)` in trace-free symmetric 3×3 matrices, |v|=1. Norms are 1 and squared distances `3(1−(v·v′)²)`; the coordinate axes give the specified contacts. W is diagonal, Π off-diagonal in orthonormal coordinates `b_i=√3 v_j v_k` for {i,j,k}={1,2,3}; `L(w)=(3 max v_i²−1)/2`. Choose `c=(1,1,1)/√3` and `f_i=(2e_i−e_j−e_k)/√6` in Π. Bottom label i maximizes the pair product `v_j v_k`. Its remaining inequality is

`L(w)+(1−√2)v_j v_k+(1+1/√2)v_i(v_j+v_k)≤2/5`.

Suppose an orthogonal pair shares closed B_i. Its two products `v_jv_k`, `v'_jv'_k` are maximal, hence nonnegative, so choose projective representatives with both j,k coordinates nonnegative. If their i-coordinate product vanishes, the j,k supports are disjoint. The endpoint with i-coordinate zero must then be a contact unless both j,k coordinates are nonzero, in which case the other is a contact. Contacts strictly win top labels. Otherwise i-coordinates have opposite signs. Write the positive-i endpoint as `(a,b,d)` in the (i,j,k) order with b≥d by symmetry. Its max-product condition implies `b≥d≥a>0`; write `p=a/d≤1`, `q=b/d≥1`. After dividing the bottom inequality by d² it reads

`(3/5)q²−(9/10)p²−9/10+(1−√2)q+(1+1/√2)p(q+1)≤0`.

The left side is increasing separately on `q≥1,0≤p≤1` (differentiate; use `√2<3/2`). At `q=1,p=1/4` it is `183/160−3√2/4>0`. So `p<1/4`.

Write the second endpoint `(-α,β,γ)`. Orthogonality gives `aα=bβ+dγ`, so `β+γ≤pα<α/4`, `βγ≤α²/64`, and `α²≥16/17`. Its bottom left side is ≥ `(3α²−1)/2−(√2−1)α²/64−(1+1/√2)α²/4 > (135/128)α²−1/2 ≥ 67/136>2/5`, using `√2−1<1/2` and `1+1/√2<7/4`. Contradiction. Hence B is safe and §1 handles A. Compactness gives a strict margin for the surface and its convex hull (no new unit pairs by the strict-convexity argument in §3, with finite convex combinations). This rules out this natural non-invariant body as an all-frame witness; it is not a general selection argument.

## 5. Uniform bridge for the remaining problem

For general compact X, it now suffices to choose a frame with max Q_j<0. If one such frame exists for every admissible compact X, the strict margin is uniform: the nonempty compact subsets of the closed ball containing the contacts and respecting the diameter bound form a compact Hausdorff family. For each X and its good frame pick T_X<1 above the maximum class diameter in original units (including the top bound). In a Hausdorff neighborhood the same frame has class diameters <T_X, by compactness of pairs and closedness of the cell tests. A finite subcover gives one strict T=max T_X. Conversely, a universal obstruction with strict witnesses at each frame/phase transfers to finite sets per T by the same finite-subcover argument as §3. Neither premise is established here.
