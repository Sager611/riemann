# An exact cost obstruction for small axis-aligned boxes

**Claim (two exact counts, review pending).** Consider the shapes of five affinely independent balancing contacts with minimum weight μ ≥ 0.1, 0.30922 < r < 0.3659, and no four anchors reaching S ≥ 0.36384. After arbitrary contact permutations, at least **107,221,275** axis-aligned boxes of side at most **0.040 in each squared distance** are needed to cover them.

This is a packing statement, not a lower bound for all proof strategies. It uses precisely the exclusions in [COUNT.md](COUNT.md), not later improvements to those exclusions. It does not exclude adaptive, larger, or coupled cells. In particular [SPREAD.md](SPREAD.md) certifies an entire 0.155-side box in a different way.

## Witness and counting

Let each squared distance independently be $(967-41k)/1000$ for $0\le k<12$. Check definite rank, positive balance, minimum weight and r. The exact labelled count is 12,866,552,949. The side constraint allows at most one labelled grid point per box since the step is 0.041. A box allowed all 5! permutations therefore covers at most 120 labelled grid points. Divide and round up; stabilizers cannot weaken this lower bound.

These are shapes of actual sets of diameter 1. Given the five sites $p_i$ of radius R = √r about zero, add $q=-(1-R)p_1/R$. It is strictly inside the ball since R > 1/2, gives one distance 1 and preserves all five contacts. The squared distances $|q-p_j|^2=1-(1-R)D_{1j}/R$ for j ≠ 1 are at most 0.967 since R < 0.61 and all squared distances among the five are ≥ 0.516. If qp₁ is absent among the four vertices, their squared minimum radius is ≤ $3\cdot0.967/8<0.36384$. Otherwise two incident edges from q have squared length ≤ $1-0.39\cdot0.516/0.61 < 0.671$. For arbitrary probability weights α on these four vertices, call those two indices j,k. Their weighted variance is at most
$$
 \frac38\cdot0.967-\frac{0.967}{2}\sum_i(\alpha_i-1/4)^2
 +\frac14\cdot0.033-0.296\,\alpha_q(\alpha_j+\alpha_k)<0.36384.
$$
Indeed if one weight is ≤ 0.128 the squared-deviation term alone suffices. Otherwise the final negative term alone suffices. Taking the maximum over weights gives the squared minimum radius (the minimizing centre is a convex combination of active sites). Repetitions use at most three sites. The bound extends to any four points of the closed hull: minimum enclosing radius is convex as a function of the ordered tuple, since the same convex combination of enclosing centres works with the averaged radii. Thus the four-anchor exclusion is genuine. 

## Exact replays

- [pack.cpp](pack.cpp), edge system. Work in units of 0.001 for squared distances. From a distinguished vertex 0 let b be the four incident squared distances. Twice the Gram of the four edge vectors is M with $M_{ij}=b_i+b_j-d_{ij}$. Check positive definiteness by leading minors, solve $Mx=b$ by cofactors. Circumcentric weights are x and $1-\sum x_i$, and $r=b^Tx/2000$. [packing.txt](packing.txt) gives the cumulative cutoffs j/100, labelled counts, and lower bounds after the symmetry quotient, one row per j.
- [pack_x.rs](pack_x.rs), lifted system. With $A_{ij}=1000-d_{ij}$, solve $Ay=1$ by eliminating vertex 0. Write $a=1000\cdot1-b$. Test the scaled Schur complement $1000A_{1:4,1:4}-aa^T$ for positive definiteness, solving with right side b by an independent two-row minor expansion. Then $y_0=(1-a^Ty_{1:4})/1000$, $\lambda=y/\sum y$, and $r=(1-1/(1000\sum y))/2$. Check the radius and weight cuts by multiplication.

Both exploit label symmetry, but the first chooses the vertex of **minimum** incident sum and the second the **maximum**. Break ties by averaging. Sort the four incident edges; run over all six remaining edge indices. If v is the number of vertices tied at the chosen extreme and the sorted incident list has multiplicity factor $f=\prod_\ell n_\ell!$, each retained line contributes $5\cdot(24/f)/v$ labelled objects: 5 choices of distinguished vertex, 24/f incident permutations, and division by v for counting the same labelled shape from several distinguished vertices. For repeated incident values only the *sum over all remaining assignments* needs this multiplicity; each permutation reindexes that sum bijectively. Both accumulate in twelfths and check the unfiltered mass $12\cdot12^{10}$.

All three- and four-row minor sums in the first program are bounded by $6\cdot2000^3$ and $24\cdot2000^4$ respectively. Each weight numerator is bounded by $24\cdot1000\cdot2000^3$, hence even the final numerator dot b fits signed 64 bits. Radius cross-products widen before multiplication. In the second program two-row minors fit 64 bits ($2\cdot10^{12}$), and remaining products use 128 bits (scaled determinants ≤ $24\cdot10^{24}$, replaced-column determinants ≤ $24\cdot10^{21}$, final comparisons < $10^{32}$).

```sh
cd Borsuk/agents/borsukgram5
c++ -std=c++20 -O3 -Wall -Wextra -Werror pack.cpp -o pack
rustc -C opt-level=3 -D warnings pack_x.rs -o pack_x
./pack 12
./pack_x 12
```

For a quick test, 8 levels instead of 12 give 975,972,978 labelled at μ ≥ 0.1 and at least 8,133,109 boxes. These results concern the particular ten-coordinate packing, not all shapes with small μ or arbitrary parameterizations.
