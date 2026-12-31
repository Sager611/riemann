# Fixed-angle transfer of the repaired R2 boxes

At $T=.9998$ the [upstream](../../borsukfour4/PROOF.md) all-contact endpoint extends from $.314$ to **$.31408$** and its three/four-contact endpoint from $.31675$ to **$.3168247$** (squared radii). These are separate small consequences, not results of the new mesh search. They rely on the completed R2 replay, not the pre-repair log.

For a certified box $[a,b]\times J$ and bound $D$, take $b\le r\le b(.9998/D)^2$ with angles in J. In the centred coordinates of §1, contraction by $\sqrt{b/r}$ sends the radius constraint and contact centres to their counterparts at b, and each contact ball into the corresponding ball, since its radius does not increase. Thus the original cover at b, dilated back, covers the entire new lens with diameter at most $.9998$ in unscaled coordinates. The original box is retained. No assumption that the contracted set still has diameter exactly one is involved.

For each of 1,233 boxes use
$$D^2=\min\{.9997^2,\max\{(t+.000002)^2,(d+.000002)/3\}\},$$
where t and d are the C++ diameter and Rust scaled squared diameter printed by the accepted R2 checkers. It suffices to use Rust's bound: its maximum includes every **used** vertex's squared norm and all required pairs, with the mirror convention. Unused vertices do not enter the five polytopes. Each sum is a nonnegative integer on the $2^{-48}$ grid; after acceptance the numerator is below $3\cdot2^{48}<2^{53}$. Division by $2^{48}$ is exact and the six-decimal print error is below $2\cdot10^{-6}$. The cap follows separately from the acceptance test.

[radial.py](../radial.py) authenticates the archived [R2 receipts](r2.txt.gz) against the full log hash, checks the exit codes, hashes and box endpoints, and uses rational arithmetic and [the upstream coverage checker](../../borsukfour4/cover_check.py) on both added intervals. Only boxes containing the published endpoint that reach the entire new interval are used. See [VERDICT](VERDICT). From the parent directory: `python3 -B radial.py`. Review pending.
