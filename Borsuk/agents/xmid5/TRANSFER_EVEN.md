# Regular contact cells in even dimension (n = 6, 8 transfer)

Exact derivation; separate fresh verdict needed. This concerns regular contact tuples (and upper-side perturbations), not the full rows. No computation. Extends the cone/cap argument in REVIEW_REQUEST.md.

Let `n=2h≥4`, `N=n+1`, `H=𝟙^⊥⊂ℝᴺ`, `a²=Nr/n`, `p_i=a(e_i−𝟙/N)`, `0<r≤J=n/(2N)`. Put `r_0=(n+2)/(4N)`. In the outer body `Ω=B̄(0,√r)∩⋂B̄(p_i,1)` each closed nearest-contact cell has exact diameter squared

`D_n(r)² = min(r,u_c)/r_0`, where `u_c+(2/n)√((n+2)r u_c)=1−r`.

## Proof

For `x,y` in cell 0 put `q=‖x‖²`, `t=‖y‖²`, `u=(q+t)/2`. The deficit-vector cone proof is unchanged except `‖z+w‖²≤N‖Π(z+w)‖²`; hence `‖x−y‖²≤4Nu/(N+1)=u/r_0`.

For the cap proof put `b_x=(1−r−q)/(2a)` and `b_y=(1−r−t)/(2a)`. The nonnegative shifted vector `X=x+b_x𝟙` has largest coordinate 0, so `X_0≥b_x+q/(Nb_x)`, likewise `Y_0`. The product bound `⟨x,y⟩≥X_0Y_0−Nb_xb_y` gives

`‖x−y‖²≤q+t+2(N−1)b_x b_y−(2/N)(q b_y/b_x+t b_x/b_y)−2qt/(N²b_xb_y)`.

Again the ratio sum is ≥`q+t`. Write `C=1/(4a²)`, `B=(1−r−u)/(2a)`, `v=(q−t)/2`; then `b_xb_y=B²−Cv²`, `qt=u²−v²≥0`. The right side is ≤ `L(u)+[2/(N²B²)−2nC]v²` where `L(u)=2(1−2/N)u+2nB²−2u²/(N²B²)`. The bracket is ≤0: `N² nCB²≥N² n C²(1−2r)²≥n/4≥1` since `C≥1/2` and `1−2r≥1/N`. The first two terms of `L` have derivative `2(1−2/N)−4nC(1−r−u)≤−2/N`, and its last term decreases. Thus `L` strictly decreases on `0≤u≤r`.

For a low `h`-subset `A`, put `w_A=(h𝟙/N−𝟙_A)/√n`. Then `‖w_A‖²=r_0`, bottom squared coordinate `[(n+2)/(Nn)]r_0`, and disjoint `A,B` have `‖w_A−w_B‖=1`. Choose disjoint low sets partitioning the complement of label 0 and scale both directions by `k=√(min(r,u_c)/r_0)`. This gives admissible points of the same closed outer cell: the worst squared contact distance is `r+k²r_0+(2/n)√((n+2)r k²r_0)≤1`. This attains the stated diameter. For the upper bound if `u_c≥r` use the cone bound. If `u_c<r`, the scaled pair with squared norms `u_c` attains equality in every step of the cap bound: shifted vectors take only zero or their maximum and meet in support only at coordinate 0, both `b_x=b_y=B` are the magnitude of the negative coordinate. Thus `L(u_c)=u_c/r_0`; use the cone bound below `u_c` and decreasing `L` above.

## Thresholds and scope

For `r>r_0`, the strict threshold `D_n(r)<1` is `r+(n+2)√r/(n√N)>1−r_0`. For **n=6** this gives `r>25/63` up to `J=3/7`, with a uniform margin for `r≥s>25/63`. The same comparison map as in REVIEW_REQUEST.md gives an upper perturb factor `1+(2n/(N√r)+1/(1−√r))ε` for aligned vertex error `ε`, using `⟨p_i,p_i−p_j⟩=a²` on the ideal tuple. For **n=8** the threshold is exactly `J=4/9`, so strict nearest-contact diameter fails up to and including the top. At the top, a unit pair needs `u=r_0` and equality in the cone chain: complementary `h`-subsets of deficits, constant nonzero deficit. This is precisely the equality case in simplex8/proof.md §2; the neighbourhood repair there is still required. Thus for even n this supplies an analytic replacement for that upper-cell diameter computation at Jung.

Below the thresholds with `r>r_0`, two disjoint low sets give an admissible unit pair in a single closed cell. Strict same-cell uniqueness below equality follows by shifting both points slightly toward the common contact: radial and contact-distance slack are positive, and the shift fixes all score ties without changing their distance. At equality their open segment already uniquely prefers the common contact and has diameter 1 in the convex hull with the contacts. This obstructs the nearest-contact rule, not Borsuk. All arguments apply directly to compact outer cells or compact hulls.
