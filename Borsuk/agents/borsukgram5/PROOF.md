# Closed boxes of five-contact shapes

## Claim and coordinates

Use diameter one. For each data file in [cert/](cert/), write D₀ for the symmetric hollow matrix of the ten **squared** distances in lexicographic pair order (units 10⁻⁸). Write w for the stored halfwidth (units 10⁻⁶).

**Claim, exact checks pending review.** Every affinely independent five-contact shape in the closed box $|D_{ij}-(D_0)_{ij}|\le w$, after any relabelling, admits five parts of diameter **≤ 0.9999**. The parts cover the whole intersection of the centred minimum ball and the five unit balls about the contacts. This is one partition per box up to isometry, not a sampled colouring. The boxes do not form a cover of the full domain.

The coordinates are ten-dimensional when r varies and generically nine-dimensional at fixed r. Here r is squared radius. Set $A=11^T-D$ and $J=I-11^T/5$, with 1 the all-ones vector. In the relevant range the lifted contacts $(\sqrt2 p_i,\sqrt{1-2r})$ have Gram A, which is positive definite by affine independence. Thus
$$
 \lambda={A^{-1}1\over 1^TA^{-1}1},\qquad
 r=(1-(1^TA^{-1}1)^{-1})/2,\qquad
 G=r11^T-D/2.
$$
The λᵢ are positive and sum to one. Conversely for A positive definite with $A^{-1}1>0$, G is positive semidefinite of rank four (conjugate the projection perpendicular to $A^{-1/2}1$), realizing these sites with positive balance. For feasible coordinates require also $0<D_{ij}\le1$ off diagonal. The weighted mean squared distance to any point x is $r+\|x\|^2$, proving minimality. At positive weights $\partial r/\partial D_{ij}=\lambda_i\lambda_j$ for i < j. Differentiating is unnecessary for the following **nonlocal** bound:
$$
 r=\max_{\alpha\ge0,\ 1^T\alpha=1}\frac12\alpha^T D\alpha,
 \qquad |r-r_0|\le(2/5)w .
$$
Indeed the quadratic is r minus the squared norm of the weighted site sum; $1-\|\alpha\|^2\le4/5$. This also works for zero balancing weights.

## Transfer without a least-weight denominator

The subscript 0 refers to D₀. On $1^\perp$ let $H=JGJ=-JDJ/2$, and write B for its positive square root. In this fixed Euclidean four-space the sites have the form
$$
 p_i=BJe_i+u,\quad Bu=b=JG1/5=-JD1/10,
 \qquad \|u\|^2=1^TG1/25 .
$$
This follows by centring the rows of a realization, then rotating the centred rows to those of B. Matrices and vector norms below use the Euclidean operator norm and Euclidean norm respectively.

A stored bound m satisfies $H_0>mI$ on $1^\perp$, m > 2w. The row sum bound on $D-D_0$ gives $\|H-H_0\|\le2w$. Two row sums of a symmetric hollow perturbation differ by at most 6w because the common edge cancels. Their centred vector thus has norm ≤ $3\sqrt5 w$ (variance ≤ range²/4), so $\|b-b_0\|\le 3w/4$. Set
$$
 \tau=\sqrt{m-2w},\quad
 d={2w\over\sqrt m+\tau},\quad
 \eta=\sqrt{4/5}\ d+10^{-5},\quad
 \zeta={3w/4+d\|u_0\|\over\tau},\quad U=\sqrt{r_0+2w/5}.
$$
Then $\|B-B_0\|\le d$: the difference Z satisfies $BZ+ZB_0=H-H_0$. Test this equation on a unit eigenvector of symmetric Z attaining its norm in absolute value. Also $B(u-u_0)=b-b_0-Zu_0$, proving $\|u-u_0\|\le\zeta$.

Let Pᵢ be the rounded template sites (each within $10^{-5}$ of $p_{0i}$); write R,C for the encoded rational bounds. We impose
$$
 |x|^2\le R,\qquad |x|^2-2P_i\cdot x\le C .
$$

* Mode 0: keep the original centre. It suffices that $R\ge U^2$, $C\ge 1-r_0+2w/5+2U(\eta+\zeta)$. Indeed $|p_i-P_i|\le\eta+\zeta$ and $|x|\le U$.
* Mode 1: translate everything by $u_0-u$. It suffices that $R\ge(U+\zeta)^2$, $C\ge(1+\eta)^2-r_0+2U\,10^{-5}$. Indeed the corresponding translated sites are within η of Pᵢ, since $\|Je_i\|=\sqrt{4/5}$, and $|P_i|^2\ge r_0-2U\,10^{-5}$.

There is no denominator involving a weight. Rank loss of H and loss of positive balance are different phenomena. In particular a small fifth weight alone need not make a box narrow.

## Certificate format and verification

Each JSON array comprises name, D₀ upper triangle in units $10^{-8}$, w and m in millionths, mode, P in units $10^{-5}$, R and C in millionths, 30 junctions, 120 cut lists, and high-precision reference rows Y in units $10^{-13}$. Roundoff in the **search** is immaterial.

1. [check.py](check.py) derives the exact centre by the inverse above; it tests $H_0>mI$ on $1^\perp$ by adding $11^T$ to $H_0-mJ$. To orient the rounded P, let W be the first four rows of Y and set $Z=W^{-1}G_{0,1:4,1:4}W^{-T}$. The check $\|Z-I\|_\infty<10^{-9}$ in absolute row sum gives $\|\sqrt Z-I\|_2<10^{-9}$. Recreate row five of Y from λ and multiply all rows by $\sqrt Z$. These exact sites differ from P by ≤ $10^{-5}$ by the explicit distance and norm checks.
2. [cross.py](cross.py) forms the edge Gram at vertex five. Solving for the circumcentre by determinants verifies positivity and r. Test m on the basis $e_i-e_5$ of $1^\perp$. The second orientation check uses $Y^TY>10^{-3}I$ and the [alignment lemma](../borsukcell5/PROOF.md): there is an exact realization within Frobenius norm $\sqrt{2000}\|YY^T-G_0\|_F$ of Y. Both scripts verify the stored R,C using rational root bounds.

**Cover and diameter.** The bent-cell construction and exact vertex primitives are those of [the preceding certificates, §3](../borsukcell5/PROOF.md). Junctions $v(S)$, in units of $10^{-5}$, are indexed by nonempty proper subset masks 1 through 30. Each permutation of the five labels (in lexicographic order) gives one cone on its four proper prefixes, coloured by its first label. The two checks verify nonzero determinants with opposite signs across all adjacent swaps. The common facet of each adjacent pair therefore has cones on both sides. A segment from an interior point to a missed open set can be chosen to avoid the finitely many faces of dimension ≤ 2. First exit from the finite closed union cannot occur in a cone interior or a facet interior. Thus the cones cover.

Restrict to sums of nonnegative ray coefficients ≤ 3. This follows from R by dotting with the sum of the four rays in the first check, and by bounding the norm of the coefficient-sum functional in the second. For each cut $(i,z)$, z in units $10^{-4}$, impose $2(z-P_i)\cdot x\le |z|^2+C$, or for i = 0 take $P_i=0$ and use R for C. Necessity follows from $|x-z|^2\ge0$. Every vertex pair in the union of clipped polytopes of each colour is checked, sufficient by convexity. One check clips exactly in coefficient space, flooring on the $10^{-5}$ Cartesian grid and charging $4\cdot10^{-5}$ per pair; the other solves ambient four-plane intersections and charges $2\cdot10^{-6}$ per pair for nearest rounding. All arithmetic affecting acceptance is rational or integer. Signed 64-bit distance products are used only below $10^7$ in absolute coordinates.

Choosing the least available label on overlaps gives a partition; restriction to any X in the lens, even nonclosed, preserves the uniform diameter margin. No sample-to-continuum inference is used.

## Measured boxes

The following widths are **certified lower bounds on achievable tolerance**, not claims of maximality. Mode 1 recentres the partition with the sites. Miss = smallest larger attempted width not passing that search (either mode), not an obstruction. The timing column measures continuation including failed fits, not initial seeding or the two replays. The inputs named al_* round previously studied squared distances; [points.py](points.py) gives every construction. These were successful examples, not random draws. Four more pilots at w = .0005 (regular .31 and .318, near-face .31, archived .040) did not pass the initial search. In particular these data cannot justify uniform extrapolation to unsampled shapes.

| Centre | r | min λ | m | w | mode | first larger miss | CPU s |
|---|---:|---:|---:|---:|---:|---:|---:|
| [triple](cert/triple.json) | 0.310000 | 0.03623 | 0.14283 | 0.001976 | 0 | 0.002000 | 9.59 |
| [equal](cert/equal.json) | 0.324000 | 0.20000 | 0.40500 | 0.001937 | 1 | 0.001997 | 7.37 |
| [mild](cert/mild.json) | 0.330000 | 0.18248 | 0.35163 | 0.003375 | 1 | 0.003480 | 7.90 |
| [pairs](cert/pairs.json) | 0.337000 | 0.19305 | 0.35786 | 0.004750 | 1 | 0.004898 | 8.10 |
| [al_cont_d0.140](cert/al_cont_d0.140.json) | 0.348475 | 0.19943 | 0.29206 | 0.003996 | 0 | 0.004000 | 8.55 |
| [short](cert/short.json) | 0.350000 | 0.14641 | 0.17860 | 0.003875 | 1 | 0.003996 | 7.49 |
| [light](cert/light.json) | 0.355000 | 0.06291 | 0.32341 | 0.013000 | 1 | 0.013406 | 11.37 |
| [al_cont_d0.100](cert/al_cont_d0.100.json) | 0.357786 | 0.17506 | 0.18764 | 0.002784 | 0 | 0.002905 | 6.82 |
| [flat](cert/flat.json) | 0.360000 | 0.00332 | 0.28992 | 0.011500 | 1 | 0.011859 | 10.48 |
| [upper](cert/upper.json) | 0.366000 | 0.19399 | 0.39857 | 0.020000 | 1 | 0.020625 | 11.69 |

## Replay and scope

With assertions enabled, from the repository root:

```sh
cd Borsuk/agents/borsukgram5
for f in check cross span corners light mutate stress outcomes count; do
  uv run --no-project --with numpy python "$f.py" || exit 1
done
```

The checkers import selected primitives from [borsukcell5](../borsukcell5/), not data from a local search. No solver or special arithmetic package is required for verification. Both box checks pass all ten templates. [mutate.py](mutate.py) independently rejects changes to width, eigenvalue bound, frame, orientation, tangents and radius cap, and rejects two changes to the common support proof. [stress.py](stress.py) is only a numerical falsification test: 1,024 corners of the shared cube, 9,812 balancing template corners and 52,936 additional shapes for the deletion estimates.

Candidate generation: [design.py](design.py) tries 18 separation passes at w=.0005, [optim.py](optim.py) increases w and brackets the first loss by warm continuation, in both alignment modes. These fits are nonconvex; a miss is not an upper bound. For reproduction use a **copy** with empty cert/ and results/, NumPy and SciPy installed, run design.py on the ten names above, then optim.py without arguments. Keep neighbouring data in place. The archive is the authority for exact checks, not numerical reproducibility. [count.py](count.py) --run and [holdout.py](holdout.py) resume their own numerical experiments.

[SPREAD.md](SPREAD.md) covers a full squared-distance cube by six common supports. [PACKING.md](PACKING.md) gives the packing obstruction to using only boxes as small as those measured here. [COUNT.md](COUNT.md) estimates broader workload; [LIGHT.md](LIGHT.md) addresses small weights and weak rank.

