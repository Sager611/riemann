# Review request: axial slopes and the lifted-contact repair

Please check the conditional negative results below. They are **not** unrestricted Borsuk counterexamples. Priorities:

1. One rational 40-point configuration obstructs adaptive contact scores plus every axial fifth slope, both signs and the height-cut limit. Check quantifiers, interpolation, strictness at ties, and the independent cycle oracle.
2. Seven-point star for per-owner cuts and 40-point simultaneous discrete tilt blockers. Check actual compatible completion admission and pair lists. Five-contact failure is a replay of prior work.
3. [MAP.md](MAP.md) and [ROTATIONS.md](ROTATIONS.md) are finite diagnostics. In particular a .9458989 axial sample bound is **not** proof of uniform validity. The positive full-contact lift has an exact finite system, not a proof of feasibility. See [REPLAY.md](REPLAY.md).

Full arguments:

---

# A compatible four-contact set defeats every adaptive axial slope

**Claim for review.** There is a rational 40-point diameter-one set in ℝ⁴ whose minimum ball has exactly four affinely independent, positively balancing contacts, with
$$
r= .333777711902712461444449.
$$
Write coordinates as $(a,b)\in\mathbb R^3\times\mathbb R$, contacts $(p_i,0)$ and $S_i(a)=p_i\cdot a$. On this **one** set the five winner scores
$$
 S_0(a)+w_0,\ \ldots,\ S_3(a)+w_3,\quad s b+w_4
$$
fail for **every** $s\in\mathbb R$, every choice of weights and any tie-breaking. Failure means some part contains a unit pair. This includes taking the better sign, shifting the horizontal origin arbitrarily, and choosing all parameters after seeing the entire set. A horizontal cut at any height followed by any choice of four contact weights fails as well. This does **not** preclude a fifth normal with a horizontal component.

## Geometry and reproducibility

[all.json](all.json) stores a radius numerator, four unit-vector records, eighteen unit-pair records, twenty pair indices and four rows of offsets. Put $D=10^{12}$. For a unit-vector record $[i,j,k,l,\sigma]$, start with $q=(i,j,k)/D$. Into $2q/(1+\|q\|^2)$ insert $\sigma(1-\|q\|^2)/(1+\|q\|^2)$ in zero-based position l. This rational vector has norm 1. Multiply by the stored radius numerator divided by D to obtain the sites. For a pair record take the first four integers divided by D as midpoint and add/subtract half the unit vector encoded by the remaining five. Every comparison below is rational. No approximate optimizer output enters the check.

[all.py](all.py) and [cycles.py](cycles.py) check all distances, all squared norms and four strictly positive balancing coefficients by independent methods. The minimum weight is >.18. All noncontacts lie strictly inside; the four contacts have height zero. Averaging the squared distances to a candidate centre z with the balancing coefficients gives $r+\|z\|^2$, proving minimality. By [the completion lemma](../borsukcomplete45/GENERATOR.md), the set can be retained together in a complete body of diameter one in this same ball. The obstruction is not an incompatible configuration from a relaxed lens.

## Why offsets cannot help

For fixed normals let one baseline vector of offsets put a designated unit pair **strictly** in each of the five cells. At any other offsets choose the label with largest offset increase. Both endpoints of its old pair still win strictly. This is the easy direction of [the KKM blocker lemma](../open5/KKM.md). One simultaneous assignment of five pairs within the same body suffices; no universal offset ordering is assumed.

Write $\sigma\in\{-1,1\}$ and $t=|s|/(1+|s|)$. Scaling all scores by $1-t$ leaves winners unchanged. The four index groups of five in the certificate refer to these cases:

| Group | Sign | t interval | Pair indices for labels 0,1,2,3,4 |
|---:|---|---|---|
| 0 | + | [4/25,1] | 0,1,2,3,4 |
| 1 | − | [4/25,1] | 5,6,7,8,9 |
| 2 | + | [0,4/25] | 10,11,2,12,13 |
| 3 | − | [0,4/25] | 14,6,15,16,17 |

Read the group's five offsets divided by D as $d_1,d_2,d_3,u,v$, with $d_0=0$. Consider the baseline
$$
 (1-t)(S_i+d_i),\quad t\sigma b+f(t)
$$
where f is affine with $f(4/25)=u$ and f equal to v at the other endpoint. For a contact label check both endpoints of its designated pair strictly win among the four **unscaled** contact scores. For each comparison involving label 4 check both endpoints of the t interval, including 1 when present. [all.py](all.py) verifies minimum strict gap >.000009. By linear interpolation the desired inequalities persist. For $t<1$ the four contact scores remain strictly ordered wherever required. The largest-increase argument now proves failure for all offsets at that slope.

At $t=1$ the comparison with colour 4 separates strictly: the four contact pairs lie below $\sigma b=-v$ and the fifth pair lies above. Moving the cut down or leaving it fixed retains the fifth pair; moving it up retains all four contact pairs below, and the same largest-increase argument on the four **unscaled** contact scores forces one contact pair. This covers either sign and arbitrary treatment of equality.

**Second check.** [cycles.py](cycles.py) ignores all supplied offsets. At each finite endpoint and group form
$$
 C_{ij}=\min_{x\text{ in pair }i}\langle x,v_i-v_j\rangle
$$
for the five normals. Strict blocking offsets exist iff $w_j-w_i<C_{ij}$ for $i\ne j$ is feasible. This is equivalent to strictly positive total on every simple directed cycle: necessity by addition, sufficiency by subtracting a common small positive ε and taking shortest-path potentials. At the infinite endpoint only cycles through label 4 are strict; the rest vanish and the separate contact order comes from the finite endpoint. The 84 cycles per endpoint give 672 exact comparisons. As a function of t each arc cost for scaled normals is concave, so cycle positivity extends across the finite interior. This independently certifies the same mechanism.

## A smaller first failure: height thresholds

[seven.json](seven.json), checked by [small.py](small.py) and [bank.py](bank.py), gives four contacts at $r=(563027753727/10^{12})^2$ and three other points. One centre is at unit distance from each leaf. All three are strictly closest to contact 0; their heights in increasing order are leaf, centre, leaf. A single cut within this owner, in either direction and even with arbitrary tie-breaking at the cut, cannot put the centre opposite **both** leaves. Thus even a separate threshold per nearest-contact colour fails. No global minimality claim is needed. The shifted-owner version is different; the main obstruction above handles a *common* cut with arbitrary shifted scores.

## Discrete tilt tests

With signs ±, write the fifth score as $q\cdot a\pm .6 b+w_4$. The same largest-increase proof works separately for each fixed frame. [rings.py](rings.py) decodes rational contacts and designated unit pairs, checks their simultaneous admission, and checks strict offsets for every listed frame. [bank.py](bank.py) checks that the frame lists match the claims:

- [eighteen.json](eighteen.json) blocks **all 18** choices $q=0,\pm p_j/2$ with either sign, on one set.
- [full-1.json](full-1.json) blocks all ten choices $q=0,-p_j$ with either sign.
- The narrower tests [ten-0.json](ten-0.json), [ten-1.json](ten-1.json), [tilt1-4.json](tilt1-4.json) and their companions use smaller frame lists. They aided discovery, not the proof of the larger examples.

Choosing $q=+p_j$ rather than a half tilt or negative lift **repairs these examples**, not necessarily every body. See [the remaining finite system](SYSTEM.md).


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


