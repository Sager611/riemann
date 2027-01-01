# W near a body of revolution

**Claim for review.** Let K be an SO(3)-axial body as in [REVOLUTION.md](REVOLUTION.md), with squared circumradius in [.314,1/3]. For any other width-one body L, centred at its own minimum-ball centre, the same strict inequality E[(B−1)w]<0 holds if

    sup |h_L−h_K| ≤ 1/400000001.

The supremum is over unit directions after aligning the axes and origins. This controls the support values, not the derivatives. The proof does not assume differentiability of the expected count.

### 1. Put the perturbation in the cell inequalities

For η=‖h_L−h_K‖∞, the Hausdorff distance is η. Let Δ=x_L(u)−x_K(u). Opposite support points differ by u on each body, so |Δ±u|≤1+η by comparing each L point with the opposite end on K. Averaging squares yields |Δ|²≤2η+η². Thus each true unit chord of L matches a unit chord of K with each endpoint displaced by at most √(2η+η²), with the *same* displacement on both ends. In sum-zero coordinates a winner inequality can therefore fail on the K endpoints by at most

    ε=10⁻⁴ ≥ √(4η+2η²).

Each endpoint x of a K diameter satisfies |x|≥1−R. For sum-zero x, max xⱼ≥|x|/√20: the five deficits from the maximum are nonnegative, so the sum of their squares is at most the square of their sum. Thus if i wins at the perturbed endpoints, their original i-coordinates are each ≥(1−R)/√20−ε>.09. A convex combination of the two K endpoints lies on the axis, say μq. It has |μ|>.09 and i is within ε of its maximum coordinate. Associate the cell to the pole with sign μ. It follows that its axis coordinate is within ε/.09 of the maximum at that pole.

Set τ=1/900, so ε=.09τ. Call one pole regular if its largest coordinate exceeds every other by at least τ. At such a pole only the exact winner can count. If g≥τ bounds the winner gap from below, set λ=ε/g. The two inequalities for y are relaxed by replacing the two **final axial numerators** by a+λ and b+λ in the strip calculation. Indeed λ times each actual gap is ≥ε. The points themselves still satisfy all unperturbed meridian constraints.

On each axis tetrahedron use the largest available lower tier g for the minimum pole gap, separately per pole, always taking g≥τ since we need only cover the regular portion. The tier list is τ, .002, .003, .005, .007, .01, .015, .02, .03, .05, .07, .10, .15, .20, .30, .50. The difference between extreme and runner-up coordinates is a linear numerator divided by the norm of the projected chart point, as in the main proof. Only if the entire gap interval lies strictly below τ may this pole be skipped. Write P for the number of pole flags surviving this enlarged test. Let n₊,n₋ count the other coordinates within τ of the maximum at each pole. There are at most 1+n≤2n associated labels at a pole when n≥1; when n=0 charge just its flag. Therefore

    B_L ≤ P + 2(n₊+n₋).

### 2. Exceptional ties have small weighted measure

Each unordered coordinate pair can contribute to n₊ only if it includes the winner and its gap is ≤τ. Write d=(eᵢ−eⱼ)/√2, t=q·d. The density of t on S³ is (2/π)√(1−t²). Hence Pr(|t|≤τ/√2)≤(2√2/π)τ<.901τ. Conditionally write q=t d+√(1−t²)Y, Y uniform on the sphere of the complementary three-space inside the sum-zero space.

For the other three coordinates k, set vₖ=(eᵢ+eⱼ)/2−eₖ. They have norm √(3/2), are orthogonal to d, and have mutual cosine 1/3. At least one of the chosen pair wins only if

    Y·vₖ ≥ −τ/(2√(1−τ²/2))       for all k.

At zero thresholds this orthant has probability 1/8+3 arcsin(1/3)/(4π): expand the product of the three sign indicators, using antipodal symmetry and the planar wedge formula for each pair of signs. Lowering the thresholds adds at most 3τ/(4√(3/2)√(1−τ²/2)), by uniformity of each unit projection on [−1,1]. For τ≤.002 the sum is <.208 (use arcsin(1/3)<.340). Sum over ten pairs and both poles. The price at weight ≤20 is at most

    40 E[n₊+n₋] ≤ 40·20·.901·.208 τ <152τ.

### 3. Signed upper bound

The weight changes by ≤20·140η since the exponent changes by ≤140η and the clipped exponential is 20-Lipschitz. With |B_L−1|≤4 we have

    E[(B_L−1) w_L] ≤ E[(P−1) w_K] +152τ +11200η.

Use the [local-gap enlarged strips](../helpers/rothalo/RESULT.md) at depth 18. The maximum signed numerator divided by 2⁹⁴ is −10508403009073818415128379392/2⁹⁴<−.530. This uses all four Gram diagonals. The multiplicative Haar factor exceeds .452. Thus the right-hand side is <−.452·.530+152/900+.000029<−.07.

Replay: `bash Borsuk/agents/helpers/rothalo/replay.sh`. The finite computation bounds only the pole term. The assignment, tie and perturbation estimates above supply the transfer to general L. The earlier uniform-shift replay at λ=.01, τ=.0006 gives the weaker 8.9·10⁻¹² radius independently.