# Exact domain for four anchors

Let X ⊂ ℝ⁴ have diameter one and choose four sites of its closed convex hull. Every point of X is within distance 1 of every site, and the sites are pairwise at most 1 apart by convexity and continuity. Use squared distances throughout. Write $D_{ij}=1-\delta_{ij}$ for i≠j, and Δ for the symmetric hollow matrix of deficits. Put $A=I+\Delta$, $b=\sum_{i<j}\delta_{ij}$, and S for the sites' own squared minimum radius.

## Shape space

At s ∈ [.357,.375), set $a=16(3/8-s)$ and $B=a/(1-a/2)$. The exact region S ≥ s is

$$
 \delta_{ij}\ge0,\quad b\le B,\qquad
 1^T A^{-1}1\le 1/(1-2s).
$$

All matrices in the indicated simplex are positive definite by strict diagonal dominance. The region is convex by the Schur complement. It has six independent parameters; the radius is determined, not an extra parameter. At fixed S it has five dimensions. Permuting the four sites acts by the induced permutations of six edges, preserving opposition; the generic orbit has size **24**, not 720. Reflection adds no new edge permutations. Boundary stabilizers do not affect volume.

**Necessity.** The weighted variance of k points of diameter ≤1 is at most $(1-1/k)/2$. At the minimum ball centre a balancing subset of active points exists by separation, so if S > 1/3 all four must balance with positive weights α and are affinely independent. Let pᵢ be their coordinates relative to that centre. Then $2G=A-(1-2S)11^T$, where G is their Gram. Consequently $A\alpha=(1-2S)1$ and

$$
 3/8-S=\tfrac12\sum_i(\alpha_i-1/4)^2+\sum_{i<j}\alpha_i\alpha_j\delta_{ij}.
$$

In particular $\alpha_i\le1-2s$ and $\alpha_i\ge1-3(1-2s)\ge.142$. Hence $b\le.018/.142^2<1$. Writing the two least weights as $1/4-z\pm v$ and using the other two's mean,
$$
 3/8-S\ge 2z^2+b(1/4-z)^2+(1-b)v^2\ge b/(16+8b).
$$
Solving gives b ≤ B. Inverting A now gives the last condition.

**Sufficiency.** Since Δ is nonnegative with row sums <1, $A^{-1}1=(I-\Delta^2)^{-1}(I-\Delta)1>0$. Normalize it to α. With $S=(1-1/(1^TA^{-1}1))/2$ the formula for G yields a positive semidefinite matrix of rank three with kernel α: conjugate the projection perpendicular to $A^{-1/2}1$. The constructed sites have the required distances, radius and balance. They force the minimum ball by averaging squared distances with α. A diameter-one realization if needed is obtained by adding a point at distance $1-\sqrt S$ in the opposite direction to one site.

**Extrema.** All deficits can be zero, and equality b = B is attained on a single short edge: for deficit t on that edge, $1^TA^{-1}1=2+2/(1+t)$. Every edge ranges exactly from $\sqrt{1-B}$ to 1. The inner simplex b ≤ a follows by taking uniform variance $(6-b)/16$ as a lower bound for S. Thus at fixed S = s the sum lies in [a,B], and equality at a occurs for any equal row sums, including regular or two opposite short edges.

## Volume in the six squared distances

For X uniform on the 5-simplex of unit-sum edge deficits let Δₓ be its matrix, $P=I-11^T/4$, $M=P\Delta_XP$, $v=P\Delta_X1/4$. The exact labelled volume is
$$
 V(s)=\frac{1}{720}\,\mathbb E[t(X)^6],\qquad
 t-8t^2 v^T(I+tM)^{-1}v=a,\quad t\in[a,B].
$$
Indeed the scalar equation follows by taking the Schur complement in the constant direction. For deficits $tX$, S is strictly decreasing along a nonzero ray up to B: the derivative is $-\sum\alpha_i\alpha_j X_{ij}<0$ by differentiating the inverse formula. The root exists by the two simplex bounds (or their equality argument at b=B). The radial volume formula uses the Jacobian $t^5$ and the ordinary unit-simplex volume. Divide by 24 for unlabelled shapes.

Let $U=8\|v\|^2$. The row sums lie in [0,1] and average 1/2, so $0\le U\le1/2$. Each is beta(3,3) with variance 1/28; hence $\mathbb E U=1/14$. Since $\|M\|\le1$,
$$
 \frac{a^2 U}{1+a}\le t-a\le \frac{B^2 U}{1-B}.
$$
Therefore exact bounds on 720V are $a^6+6a^7/(14(1+a))$ below and $\min(B^6,a^6+\sum_{j=0}^5B^ja^{5-j} B^2/(14(1-B)))$ above. The numerical estimates from [volume.py](volume.py) are independent scrambled integrations, not accepted inequalities.

## Anchor plane and height

Work at the four anchors' own centre, put their span in the horizontal plane, and denote signed height by τ. Choose one sign so that τ ≥ −1/2 throughout X: otherwise heights differ by more than 1. Every X then lies in the four unit balls cut by that half-space. Weighted averaging also gives horizontal squared norm plus τ² ≤ 1−S. No assumption on the actual enclosing centre of X is needed. In particular there is **no** ball of squared radius S available here. If the enclosing centre is c, its squared radius r obeys $\|c\|^2\le r-S$ by averaging the constraints on the anchors. This can only strengthen the above lens; do not identify r with S unless they coincide.

## Numerical ranges

| s | B | Smallest edge squared | Smallest length (approx.) | Rigorous bounds on labelled V |
|---|---:|---:|---:|---:|
| .3625 | 2/9 | 7/9 | .881917 | [9.52,10.49]·10⁻⁸ |
| .360 | 3/11 | 8/11 | .852803 | [2.87,3.34]·10⁻⁷ |
| .357 | 36/107 | 71/107 | .814587 | [8.68,11.00]·10⁻⁷ |

Scrambled estimates in the same order: 9.73736·10⁻⁸, 2.96554·10⁻⁷ and 9.07462·10⁻⁷ (between-scramble standard errors 2.2·10⁻¹², 8.2·10⁻¹², 3.1·10⁻¹¹). Each uses eight scrambled 2¹⁵-point Sobol sets with uniform simplex spacings and 36 bisection steps. These agree with, but do not replace, the rational bounds.
