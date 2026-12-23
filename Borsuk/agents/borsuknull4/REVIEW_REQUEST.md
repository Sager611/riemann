# P6: null images and simultaneous parameter choices

**Lean-checked; independent review requested.** [NullImage.lean](NullImage.lean) checks both uses of §1 in the [extension proof](../borsukextend4/REVIEW_REQUEST.md#proof), not the full extension or a five-cover. Source and raw replays are pinned in [SHA256SUMS](SHA256SUMS).

## Outer-null transfer

Let $E=\operatorname{EuclideanSpace}(\mathbb R,\operatorname{Fin}4)$ and $S=S(0,1)$, with ambient volume $\lambda$. For any $A\subseteq E$ and $f:E\to E$ Lipschitz on $A$, $\lambda(A)=0$ implies $\lambda(f(A))=0$. No measurability or Lipschitz extension is required. Mathlib gives $\lambda(S)=0$ and makes $\mathcal H^{\mathrm{finrank}_{\mathbb R}E}$ Haar. Haar mutual absolute continuity identifies their null sets. The Hausdorff image bound is $\mathcal H^4(f(A))\le L^4\mathcal H^4(A)$, also for arbitrary subsets. For $f:A\to E$, use its value on $A$ and zero elsewhere; distances on the subtype are the ambient distances, and the restricted images agree exactly.

A countable union of these images is outer-null. Every nonempty open $U\subseteq E$ has positive volume, so it contains a point outside the union. This includes arbitrary nonempty open boxes and balls.

## Branch weights

For compact $K\subseteq E$ with all crossed distances at most 1, the ordered unit edges form a compact subset of $K^2$. Their difference image $D\subseteq S$ is compact. For edges $u=x-y$, $v=x'-y'$, let $w=x-x'$. The two crossed chords give $|w|^2\le\langle w,u-v\rangle$, hence $|w|\le|u-v|$. The first-endpoint map $p$ is unique and 1-Lipschitz. Its compact image contains the closure $B$ of the sites with two distinct unit partners.

Suppose $h:E\to\mathbb R^5$ is Lipschitz on $B$ and at least one $h_i(x)=1$ at each $x\in B$. On the compact stratum $B_*=\{x\in B:\forall i,\ h_i(x)\ge 1/2\}$, the joint ratio $r_i=h_4/h_i$ for $i<4$ is Lipschitz: the ratio is smooth on the positive orthant, locally Lipschitz there and Lipschitz on the compact score image. Its bad image is exactly $(r\circ p)(D\cap p^{-1}(B_*))$, null by composition on that preimage. Pick $a\in(1,2)^4$ outside it, with $a_4=1$. If all $a_i h_i(x)$ were equal to $c$, a covered coordinate gives $c\ge1$; $a_i\le2$ then gives $h_i(x)\ge1/2$ for all $i$. Thus $a_i=h_4(x)/h_i(x)$ for $i<4$, a contradiction.

## Relative odd perturbation

$V\subseteq\mathbb R^5$ is the kernel of the coordinate sum (the same five-score coordinates as in [Extension.lean](../borsukextend4/Extension.lean)). The continuous linear equivalence $J:E\to V$ adjoins minus the sum of the first four coordinates; its inverse drops the last. The score-space norm in Lean is the finite product norm; no volume on $V$ is used. On $E$, identify a unit $u$ with a unit quaternion. Left multiplication $Q(u)$ is real linear and norm-preserving; $\overline{u}u=1$ makes left multiplication by $\overline u$ its inverse. Thus the implemented inverse is also the transpose in Euclidean coordinates.

Take compact $D\subseteq S$, Lipschitz $G:D\to V$, and Lipschitz $\chi:D\to[0,\infty)$ with $G\ne0$ wherever $\chi=0$. On $D_n=D\cap\{\chi\ge 1/(n+1)\}$, the bad map is
$$
b(u)=-\chi(u)^{-1}Q(u)^{-1}J^{-1}G(u).
$$
Each $D_n$ is compact. Conjugation and multiplication give a smooth map of the tuple $(u,J^{-1}G(u))$; reciprocal scalar multiplication is smooth on positive cutoff values. On the compact images these maps are Lipschitz, proving the stratum estimates. Since the strata exhaust $\{\chi>0\}$ in $D$, a single parameter $a$ outside all $b(D_n)$ rules out any zero of $G(u)+\chi(u)JQ(u)a$. At $\chi=0$ the vector is unchanged, so every maximum tie is preserved. Odd $G$ and even $\chi$ give an odd perturbation.

Lean also checks Lipschitz propagation through weighting, both endpoint evaluations and mean subtraction, and for $\chi=(m/2-\|G\|)_+$ with $m>0$. Mean subtraction preserves the entire maximum-label set. With the half-gap cutoff, the checked conclusion fixes $G$ wherever $\|G\|\ge m/2$; $\chi\equiv1$ is covered by the general theorem.

## Controls and remaining scope

- Same identity map: the sphere image is null; the closed unit ball image has positive volume. Dropping the sphere/null-source constraint is invalid.
- The tie theorem is label-by-label equivalence, not selection of one maximizer. The sibling replay checks preservation under partner subtraction given separated positive supports.
- Still to instantiate: closed branch fibres and their distance cutoffs (coverage, Lipschitzness, separated supports), the symmetric compact branch-direction set and its positive minimum, and the final short compact colour classes. These are geometric obligations outside the null-image statements.

[Main raw replay](lean.log) and [input audit](extension-audit.log): strict single-thread Lean exit 0. All printed dependencies are exactly `propext`, `Classical.choice`, `Quot.sound`; no `sorryAx` or custom axioms.
