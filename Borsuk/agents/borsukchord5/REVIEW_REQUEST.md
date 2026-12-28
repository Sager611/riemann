# Review request · balanced chord selection, not a middle-slab theorem

Please review the two claims in [PROOF.md](PROOF.md). The [verdict](VERDICT.md) is a numerical feasibility screen, **not** a claimed obstruction. The conclusion that the numerical gate was not met does not depend on assuming local search is optimal.

1. For a compact diameter-D set X⊂B(0,R) in ℝⁿ, D/2≤R<D, there is one completion K⊃X within the ball, of diameter D, admitting a balanced diameter in every prescribed linear two-plane of directions. The midpoint need not be in that plane.
2. In any fixed three-dimensional direction space E, two orthogonal balanced diameters may be chosen so the first midpoint is perpendicular to **both** axes. This removes one continuous parameter beyond merely factoring out rotations.

**Proof.** Adjoin B(0,D−R) without increasing diameter by triangle inequality. Extend to a maximal diameter-D set by unions of chains. It is the intersection of closed radius-D balls about its points by maximality, and lies inside B(0,R) by the adjoined ball.

If x supports K in unit direction e, the active normals w=(x−y)/D for y∈K, ‖x−y‖=D form a compact nonempty set. Otherwise x has a full neighbourhood in K by compactness. Their dot products with x are at least (D²−R²)/(2D)>0, so their positive cone is closed. It contains e: otherwise separate, obtaining v with v·e>0 and v·w≤0. Subtract a small positive multiple of x to make all active inequalities strict while retaining v·e>0. Compactness gives negative derivatives near the active centres and uniform slack elsewhere, so x+tv for sufficiently small positive t remains in all the balls, impossible.

Write e as a nonnegative sum of active normals with coefficient sum ≥1. Expanding each ball and summing gives 2D e·(z−x)≤−‖z−x‖² for every z∈K. Thus x=x(e) is unique and x−De∈K by maximality, so x(−e)=x−De. Compactness and uniqueness give continuity. Hence m(e)=x(e)−De/2 is continuous and even. The odd continuous function f(e)=e·m(e) has a zero on the circle of every plane. The endpoint norm inequalities give ‖m(e)‖²≤R²−D²/4 there.

For the stronger choice let F be f extended continuously by radial homogeneity on E. On S²⊂E the pair (f(e),F(e×proj_E m(e))) is odd and continuous, so has a common zero by Borsuk–Ulam. At that zero the normalized cross product is a valid second direction. If it vanishes then proj_E m(e)=0 by balance, so any balanced perpendicular direction works.

**Checks requested.** Review the common-completion quantifier, simultaneous selection including the degenerate cross product, the contact support parameter dimensions and the distinction between an observed threshold, a finite solver exclusion and a continuum cover. In particular E has dimension 3 for a triangle in ℝ⁵: the stronger selection costs 7 chord parameters plus 2 shape parameters (0 at r=1/3).
