# Four contacts in ℝ⁸: two fan barriers, one uniform subcase

Review requested. These are exact paper arguments, not a proof of the endpoint or a Lean settlement.

## Setup

In \(V=\mathbf1^\perp\subset\mathbb R^4\), let \(p_i=(e_i-\mathbf1/4)/\sqrt2\), \(i=1,\ldots,4\); let \(\Pi=V^\perp\) (dimension 5). Admissible \(X\) contains these contacts, lies in the centred ball of squared radius \(3/8\), and has diameter \(\le1\). The contacts force radius \(\sqrt{3/8}\) (average their squared distances to any centre) and diameter 1. No ≤3 contacts can support this radius: the barycentric variance identity and edges ≤1 give squared radius ≤\((1-1/3)/2\).

For \(x=(w,z)\), use \(h=|z|\), \(\lambda=\mathbf1/4+\sqrt2w\), \(\delta=3/8-|x|^2\). Then \(\sum\lambda_i=1\), \(|\lambda|^2+2h^2=1-2\delta\), and \(|x-p_i|^2=1-\delta-\lambda_i\), so \(\lambda_i\ge-\delta\). A nearest contact maximizes \(\lambda_i\). For \(y=(w',z')\) with parameters \(\mu,\eta,h'\),
\[
|x-y|^2=1-B-2z\cdot z',\qquad B=\delta+\eta+\lambda\cdot\mu.
\]

## A. Anchored regular nine-cone fan fails for every transverse frame

Rule: choose any centred unit-edge regular 8-simplex of scores \(s_1,\ldots,s_9\) having \(P_Vs_i=p_i\) for the first four; assign a maximizer of \(x\cdot s_i\). The frame, permutations and ties may depend on \(X\).

The first sites are \(p_i+g\) with common \(g\in\Pi\) by their unit edges. Every other site has V-projection zero, by equal distances to the first four. Their inner products with \(g\) coincide (equal distances and site norms), so their component along \(g\) is \(-4g/5\) by centring. Here \(|g|^2=4/9-3/8=5/72>0\). Identify \(\Pi\cap g^\perp\) with the sum-zero hyperplane in \(\mathbb R^5\): the last five sites' components there are \((e_j-\mathbf1/5)/\sqrt2\) up to isometry (centred unit-edge 4-simplex).

Take the contacts and the full orbit \(K_1=\{(p_1/2,u/2):u\in S(\Pi)\}\). Orbit points have squared norm \(11/32<3/8\), squared distances \(11/32\) to \(p_1\) and \(27/32\) to the others, and mutual distances ≤1. For every frame use the tangent direction \(u=(1,1,-1,-1,0)/2\) in its tangent coordinates. At both \((p_1/2,\pm u/2)\), site 1 wins strictly: its score is \(3/16\), the other contact scores \(-1/16\), and the largest extra score \(1/(4\sqrt2)<3/16\) (square both, \(8<9\)). The part diameter is **exactly 1**. This kills the rule even if it may reselect contacts: only the four contacts lie on the minimum enclosing sphere of this witness (also of its convex hull).

**Finite witness, at distance 1.** The pair for one frame remains strict on an open neighbourhood of that frame. The frame space O(5) is compact; take finitely many such pairs covering it and add the contacts. The resulting finite set defeats all frames simultaneously, at distance 1 (independent of the requested margin). This is a rule obstruction, not a non-nine-colourable set.

## B. Radial repair: one 250-point screen constrains the cutoff

Rule \(F_a\): send \(h\le a\) to a nearest contact. For \(h>a\) choose a cone of a regular six-cone central fan in \(\Pi\); five cones get dedicated labels, the remaining cone reuses the four nearest-contact labels. For each \(0<h<h_*=(2-\sqrt2)/4\), one **250-point** admissible set has a part of diameter **exactly 1** whenever \(0\le a<h\) or \(a\ge\sqrt2/3\), even with set-dependent cutoff, frame, recycled cone and arbitrary ties.

Put \(d=(\sqrt2-1)/4\), \(q=h_*^2-h^2>0\), and let \(b_1=(1,1,-1,-1)/2,\ b_2=(1,-1,1,-1)/2\) in V. At baseline, the two doublets are \((\pm b_1/2,hu)\) and \((\pm b_2/2,-hu)\) for a unit \(u\in\Pi\). They have deficit \(d+q\) and minimum barycentric coordinate \(-d\), so squared contact distances are ≤\(1-q\). Inter-doublet squared distances are \(1/2+4h^2<1-q\).

Add a large-height pair with \(\lambda=(2/3,1/3,0,0)\), \(\mu=(2/3,0,1/3,0)\), transverse coordinates \(\pm(\sqrt2/3)f\), \(f\perp u\) unit. They have zero deficits, unit separation, and unique nearest contact 1. Cross distances squared to a baseline doublet are ≤\(1-q\) by the pair identity: transverse dot is zero and the nonnegative barycentric vector averages shallow coordinates ≥\(-d\). At \(a\ge\sqrt2/3\) this pair goes to contact 1. The only four-contact support is the original tetrahedron: any other needs both new spherical points (to cancel transverse components), with weights ¼ by equality in the variance bound; their first barycentric coordinates alone sum to \(4/3>1\).

**Vary the shallow doublets without shortening their unit chords.** In orthonormal coordinates in \(\Pi\), use
\[
\theta=2\arctan t,\quad U(t)=(1,2\cos\theta,2\sin\theta,2\cos2\theta,2\sin2\theta)/3,\quad v_i(t)=b_i\cos\theta+b_{3-i}\sin\theta.
\]
Take \(u=U(0)\) and \(f=e_3\) in those coordinates. In family \(i\) replace the baseline by \((\pm v_i(t)/2,(-1)^{i-1}hU(t))\) at any 61 distinct \(t\in(0,q/16]\). Norms stay unchanged. The t-speed of \(U\) is ≤\(2\sqrt{20}/3<3\), so transverse speed is <½. The t-speed of \(v_i\) is ≤2 and its \(b_{3-i}\)-coordinate has derivative \(2(1-t^2)/(1+t^2)^2>1\) on \([0,1/8]\). Thus \(|\Delta z|\le|\Delta v_i|/2\). Within a family, opposite axial signs give squared distance ≤\(|v_i(t)+v_i(t')|^2/4+|v_i(t)-v_i(t')|^2/4=1\), with equality at equal t; same signs give ≤\(|\Delta v_i|^2/2<1\). Other formerly slack distances grow by at most \(3q/16\) since each shallow point moves by at most \(3t/2\); \(\sqrt{1-q}+3q/16<1\). This proves admissibility (244 shallow points + two large-height points + four contacts).

The direction patches are within ¼ of \(\pm u\) respectively, so cross-dots are ≤\(-7/8\) by bounding the norm of the sum. One patch entirely misses the recycled cone by the angle bound \(-1/\sqrt2\) (`../rows58/LOW.md`, Theorem LR). Each of the 15 tie hyperplanes hits a patch at at most four parameters: dot with its normal, multiply by \((1+t^2)^2\), and use the independence of \(1,\cos\theta,\sin\theta,\cos2\theta,\sin2\theta\) to get a nonzero polynomial of degree ≤4. Thus one of the 61 directions in the missing patch has a unique dedicated label. For \(a<h\) its doublet has distance exactly 1 in that label. With any prescribed upper bound \(a_0<h_*\), choose \(h\in(a_0,h_*)\); the same witness refutes all cutoffs ≤\(a_0\) or ≥\(\sqrt2/3\). No intermediate cutoff is excluded by this argument.

**Replay.** `check_screen.py` checks the geometry in \(\mathbb Q(\sqrt2)\) at \(h=7/50,\ t=j/10^6\): all 31,125 pair bounds and 129 specified unit pairs. Run `uv run --no-project --with numpy python -O Borsuk/agents/n8row4/check_screen.py`; `--mutate` raises h to 3/20 and fails at pair (0,7). The all-frame step is the polynomial argument above, not a rotation sample.

**Sharp same-vector limit.** Set \(\alpha=(\lambda+\delta\mathbf1)/(1+4\delta)\), \(\beta=(\mu+\eta\mathbf1)/(1+4\eta)\). Then \(B=(1+4\delta)(1+4\eta)\alpha\cdot\beta-4\delta\eta\ge-4\delta\eta\). For a unit pair with identical transverse vector of length \(h\), this implies \(\sqrt2h\le\delta+\eta\). The parallelogram law gives \(\delta+\eta=1/4-2|(x+y)/2|^2\le1/4-2h^2\). Thus \(h\le h_*\), attained by the shallow doublets. Higher-cutoff blockers cannot use identical transverse vectors.

## C. Uniform margin for all orbit hulls and a neighbourhood

Define \(D^2=\sup_{x,y\in X}(|w-w'|^2+(h+h')^2)\), including \(x=y\): squared diameter after taking full transverse orbits (convexifying does not increase diameter). If \(D^2\le65/64\), then **any** regular fan and recycled cone in \(F_{21/128}\) give all part diameters squared ≤\(1-5/65536\). This uses neither a \(K_8\) nor set-dependent rotation.

If both points share nearest contact \(i\), \(\alpha,\beta\) above are probabilities maximized at \(i\). Each is a mixture of uniform probabilities on subsets containing \(i\) (normalize its superlevel sets). Any two such subsets \(S,T\) have \(|S\cap T|/(|S||T|)\ge1/6\): for intersection size 1 or 2 the products are at most 6 or 9, respectively; for size ≥3 use product ≤16. Hence \(B\ge1/6+(2/3)(\delta+\eta-2\delta\eta)\ge1/6\) since \(0\le\delta,\eta\le3/8\).

Set \(a=21/128\). A monochromatic pair with \(\min(h,h')\le a\) shares a nearest contact. Its distance squared is at most \(5/6+2a\sqrt{65}/16\le5/6+2709/16384<1-5/65536\), using \(\sqrt{65}/8\le129/128\). Every other monochromatic pair shares a fan cone (including the recycled one). The regular simplex cone angle bound in dimension 5 (`../rows58/LOW.md`, Theorem LR) is \(z\cdot z'\ge-hh'/\sqrt2\ge-17hh'/24\). Thus the distance squared is at most \(65/64-(7/12)a^2=1-5/65536\). The inequalities hold on boundaries and for zero heights. Any fully invariant admissible body has \(D^2=1\). The proof covers finite and compact inputs directly; the displayed uniform gap survives taking closures of the parts.

## Next discriminator

\(D^2\) can reach \(3/2\) even after optimizing the transverse origin. Put full radius-½ spheres over barycentric positions \((1/2,1/2,0,0)\) and \((0,0,1/2,1/2)\), in orthogonal transverse subspaces of dimensions 2 and 3. They are joined by all unit cross-pairs by the pair identity. Each sphere has a point at distance ≥½ from any transverse origin, and their axial separation squared is ½. Thus the orbit-hull hypothesis is not automatic.

This extremal screen itself **passes** \(F_{21/128}\). In fan coordinates \(\mathbf1^\perp\subset\mathbb R^6\) (cone label = largest coordinate), identify the two subspaces with the spans of \(e_i-e_0/2-\sum_{j\in J}e_j/6\), \(i\in I=\{1,2\}\), and \(e_j-2e_0/3-\sum_{i\in I}e_i/6\), \(j\in J=\{3,4,5\}\). These spans are orthogonal by dot product. On each span, the opposite group's coordinates are averages with positive weights of the current group's coordinates and coordinate 0, so cannot be maxima for a nonzero vector (equality would force all coordinates equal). Recycle cone 0: the two spheres have disjoint nearest-contact lists. Within each sphere each fan part has squared diameter ≤\((1+1/\sqrt2)/2\) by the cone angle, and same-labelled sphere-point/contact distances squared are ½.

Next family: coupled latitude pairs with overlapping axial supports, not a larger orbit pool. Test \(F_{21/128}\) for a unit conflict in a dedicated cone or within a recycled contact label. An exact common-frame obstruction or a joint separation inequality would change the decision. No full-endpoint or lower-row transfer is claimed.
