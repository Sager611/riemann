# Low-pair certificate

## Reduction checked by `low.cpp`

Let $r$ be squared circumradius, $R=\sqrt r$, and $T=.9999$. The sites are in the radius-$R$ ball and within unit distance of each contact. Put the common owner, maximizing planar dot product, at $(R,0)$. Label the first site's height $h\le g$ and the other's $k$.

The three angular gaps sum to $2\pi$, are at most $\pi$ (the origin is in the convex hull), and each is at most $\theta=\arccos(1-1/(2r))$ by the chord bound. Thus each is at least $2\pi-2\theta>\pi/2$ on the band. The two other contacts are $(-u_+,v_+),(-u_-,-v_-)$ with $v_\pm=\sqrt{r-u_\pm^2}$. The gaps bound each $u_\pm$:
```
R (1−2(1/(2r)−1)^2) ≤ u± ≤ (1−2r)/(2R).
```
On a squared-radius interval $[r_l,r_h]$, enclose both $u$'s in $[u_0,u_1]$ using the lower endpoint $r_l$: $R$ and the positive lower-bound coefficient increase with $r$, while the upper bound decreases.

For planar projections $a,b$, both first coordinates are nonnegative: their maximum contact dot product is at least its convex-combination value 0. If $a\cdot b\ge0$, squared distance is at most $2r+2gR<T^2$ (checked at each case's upper $r$). Otherwise the ordinates have opposite signs; reflect to $a=(x,y)$, $b=(X,-Y)$, with all four variables nonnegative. The same-side owner inequalities give $x\ge m y$, $X\ge mY$, where $m$ is a common lower bound for $v/(R+u)$. Then negative dot implies $y>m x$, $Y>m X$. The code narrows by the four weak bounds, rounded outwards. No assumption of strict ownership or nonzero transverse height is used.

For total squared norm $n=|a|^2+h^2$, the opposite-side contact gives $n\le1-r-2(ux+vy)$; the ball gives $n\le r$. On a box, lower-bound $ux+vy$ by the lesser endpoint value of $u x_l+\sqrt{r_l-u^2}\,y_l$ on $[u_0,u_1]$ (concavity); round the roots down. Likewise bound $N=|b|^2+k^2$. Upper bounds $n_+,N_+$ yield $h_+,k_+$ by subtracting lower planar norms squared, rounding roots up, and capping the first root at $g$. Negative residual means infeasible. Bound $w=yY-xX$ from above by the minimum of the box-product bound and the two bounds from $x\ge m y$, $X\ge mY$. Test $n_++N_++2(h_+k_++w_+)$ and the upper planar squared distance plus $(h_++k_+)^2$.

Closed bisections cover their parent. Boxes close only by these bounds; a node cap or unresolved unit-width box fails. All decisions use integers: length scale $U=3{,}000{,}000$, squared scale $U^2$, exact input endpoints, integer square roots and outward divisions. The largest product is $U(U^2/2-r_l)$ in scaled units, below $4.81\times10^{18}$; all rounding additions fit signed 64 bits. Only printed endpoint labels use floating point.

## Exact strict-owner failures

Use equilateral contacts, first contact $(R,0,0,0)$, and take
```
A=(sqrt(r−h²),0,h,0),    B=(e,0,−sqrt(r−e²),0),    e=1/100000.
```
The first contact uniquely owns both. The contact squared distances are $3r\le1$; the farthest contact from either site has squared distance at most $2r+R\max(\sqrt{r-h^2},e)<3r$. Both sites lie on the radius-$R$ sphere. Add $(R-1,0,0,0)$ to attain diameter 1: its norm is $1-R$, so all distances to the radius-$R$ ball are at most 1, with equality at the first contact. The three contacts keep $R$ minimal and remain supporting contacts.

The pair's squared distance is $2r-2e\sqrt{r-h^2}+2h\sqrt{r-e^2}$. The bounds $L<\sqrt{r-e^2}<\sqrt r<H=L+.000001$ follow by squaring. Bound the pair squared distance between $2r-2eH+2hL$ and $2r+2hH$. Each lower bound exceeds $T^2=.99980001$ and each upper bound is less than 1.

| $r$ | failing $g$ | $h$ | $L$ | outward interval for squared distance |
|---|---:|---:|---:|---|
| .3277 | .301 | .300900 | .572450 | [.9998889,.9999011] |
| .331 | .294 | .293650 | .575325 | [.9998768,.9998890] |
| $1/3$ | .289 | .288600 | .577350 | [.9999015,.9999137] |

At $e=0$ the squared distance is $2r+2hR$. For any $g>(T^2-2r)/(2R)$, choose $h\le g$ strictly between that threshold and $(1-2r)/(2R)$, then choose $e>0$ sufficiently small. This gives the limiting upper obstruction for this family, without a tie.
