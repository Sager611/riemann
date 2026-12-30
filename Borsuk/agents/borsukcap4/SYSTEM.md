# Surviving rule: copy one contact into the free direction

**Open.** Suppose a compact diameter-one set X in ℝ⁴ has minimum ball $B(0,\sqrt r)$ with $.31675<r<.363$ and four positively balancing, affinely independent sites $(p_i,0)\in X$. Write $x=(a,b)$. Test the five scores
$$
 p_i\cdot a+w_i\quad(0\le i<4),\qquad q\cdot a+\sigma(3/5)b+w_4,
$$
where $q\in\{0,p_0,p_1,p_2,p_3\}$, $\sigma=\pm1$ and $w_0=0$. Choose frame and four real offsets from X. The free colour is the epigraph or hypograph of a piecewise-affine height threshold. In particular with $q=p_j$ its comparison against j is an ordinary height cut. No extra continuous parameter is needed beyond the four offsets. Choosing q=0 alone fails even if the free slope can vary arbitrarily, by [BARRIER.md](BARRIER.md).

The unproved goal is a choice giving every closed cell diameter <1. The experiments test .95 too, but do not imply this stronger bound. The free contact selection is discrete. One cannot infer that a single orientation suffices from successful runs with a fixed labelling.

## Exact oracle for a finite X

Fix $T>0$, a frame and let $s_i$ be the unweighted scores. For each pair $e=\{x,y\}$ at distance ≥T and each label i impose
$$
 \bigvee_{j\ne i} \left[w_i-w_j<\max_{z\in e}(s_j(z)-s_i(z))\right].
$$
This is exactly exclusion of e from closed cell i: some rival must beat i strictly at one endpoint. All feasible branches are strict difference constraints, decidable by cycle sums. [finite.py](finite.py) proposes offsets by relaxation, then checks the exact inequalities on every pair. Failure of its numerical iteration is **not** rejection by the oracle. Negative answers here rely on strict blockers, positive ones on explicit rational offsets and rational or quadratic-field comparisons.

## Single bounded system for the universal problem

For each of the ten frames F introduce five pairs $x_{Fi},y_{Fi}$, i=0,…,4. A counterexample to the **closed** rule at T exists iff the following system has a solution:

1. Four horizontal contacts of squared norm r as above; their affine differences span ℝ³. Positive weights sum to 1 and balance them at 0.
2. All 100 endpoint variables have squared norm ≤r. Together with the four contacts every cross-distance squared is ≤1, **across frames as well**. Points may coincide. For each designated pair require squared distance ≥$T^2$.
3. For each F there exist four offsets $d_{Fi}$ modulo a common constant such that for each designated endpoint z of pair i,
$$
 s_i^F(z)+d_{Fi}\ge s_j^F(z)+d_{Fj}\quad\text{for all }j.
$$
Equivalently, on the graph of five labels give arc $i\to j$ the cost $\min_{z\text{ in pair }i}(s_i^F(z)-s_j^F(z))$. All 84 simple cycle sums per frame must be nonnegative. Strict inequalities on distinct rivals, or strictly positive cycle sums, certify a failure even after arbitrary tie-breaking.

**Why equivalent.** The easy direction uses the largest increase in offsets in each frame. Conversely, for a fixed frame on a compact X, suppose every offset vector leaves some closed cell containing a far pair. Select positive $M$ larger than every score difference on X. On the probability simplex let $w_i=M'\alpha_i$ for $M'>5M$. A zero coordinate cannot win because some coordinate is ≥1/5. For each i the locus with a far pair in closed cell i is closed by compactness, and these loci cover each face using only its indexed labels. The KKM lemma gives an offset at which all five cells contain a far pair. Repeat independently for the ten frames, in the same X. This is the [existing fixed-frame reduction](../open5/KKM.md) with a finite disjunction of frames. The converse construction takes just the listed points and contacts, and if needed adjoins the inner ball and completes them without changing the enclosing ball.

Thus the target is to **exclude a single system of at most 104 points**, not to exclude ten independent ten-point systems. Testing through 40 points is insufficient. Feasibility at T=1 with strict blockers would end the rule. Infeasibility at T=1 would prove it for each compact body at the requested radii, not automatically a uniform margin on an open range.
