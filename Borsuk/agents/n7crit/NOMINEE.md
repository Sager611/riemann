# Why the first n=7 candidate merited testing

\(H=C(11,4)[K_3]\): 33 vertices, clique number 6, independence number 4, chromatic number 9 (see `REVIEW_REQUEST.md`). It is vertex-critical: by symmetry delete one vertex at block 0; the residues of \(1,\ldots,32\bmod11\) give the remaining multiplicities (two at 0, three elsewhere). Eight consecutive chunks of length 4 give an 8-colouring. No claim of edge-criticality. The entire triangle-free circular family has a plausible 7D geometry: orthogonal triangle planes along joined edges with three dimensions left for relative centers. At the tight 8-colour boundary \(C(8,3)[K_3]\), exact 7D simplex placement works. The exclusion uses actual geometry, not the initial barriers.

**Stress diagnostic.** \(H\) has degree \(2+3\cdot4=14\), hence 231 edges and at least \(231-(7\cdot33-28)=28\) stresses if realized. Not infeasibility; `SCREENS.md` has an exact overdetermined counterexample. Common neighbours of a triangle block lie on a 4-sphere of radius² \(2/3\); the decisive screen strengthens this to affine-rank addition for a whole complete join. \(K_8\) and \(K_7\)-covered barriers are silent on the input graph. No restriction to an enumerated coordinate pool.

## Theta and signed Hoffman below 8 (exact analytic certificate)

Let \(a=\cos(3\pi/11), b=\cos(\pi/11), c=\cos(4\pi/11)\), and \(w=(b-a)/(b+c)>0\). The circulant Gram matrix \(U\) given by
\[
U_{ij}=\cos(2\pi(i-j)/11)+w\cos(8\pi(i-j)/11)
\]
is PSD (sum of two planar Gram matrices). Its diagonal is \(1+w\). At edge offsets 4 and 5 the entries are \(-a-wb\) and \(-b+wc\), respectively; these agree by the choice of \(w\). The normalized edge correlation is \(-\gamma\) with \(\gamma=(a+wb)/(1+w)\).

Exact bounds \(13/20<a<33/50,\ b>19/20,\ 0<c<21/50\) follow from \(157/50<\pi<22/7\), cosine monotonicity and its degree-2/4/6 alternating Taylor bounds (rational arithmetic in `check.py`). Hence \(4b-5a-c>0\), so \(w>1/5\). Since \(b>a\), \(\gamma>(13/20+(19/20)/5)/(1+1/5)=7/10\). Rescale \(U/(a+wb)\) to get a base matrix \(M\succeq0\) with diagonal \(T-1\), edge entries \(-1\), \(T=1+1/\gamma\). On the blow-up use \(M\otimes J_3+T I_{11}\otimes(3I_3-J_3)\), PSD with diagonal \(3T-1\), edge entries \(-1\) both within and across blocks. Thus \(\vartheta(\bar H)\) and the signed Hoffman lower bounds are ≤\(3T<51/7<8\) (`SCREENS.md`). No equal-angle or cospherical assumption on a putative diameter realization.

## Index upper certificate

Works for every triangle-free base \(C(p,q)\) with \(p<3q\). Put base points \(u_i\) on the regular \(p\)-gon of radius 1. Assign triangle vertices \(v\in\{(0,0),(1,0),(0,1)\}\) at block \(i\) the auxiliary points \((u_i,v,iv)\in\mathbb R^6\). These are **not** diameter coordinates. For disjoint nonempty sets \(A,B\) of vertices with all cross edges, their convex hulls are disjoint:

- **No split block.** Pick base indices \(a\) on shore \(A\), \(b\) on shore \(B\). Every \(A\)-base point is at angular distance >\(2\pi/3\) from \(u_b\), since edge angles are ≥\(2\pi q/p\); hence the \(A\)-bases lie in a cap of angular radius <\(\pi/3\) about \(-u_b\). Their dot product with \(u_a\) is >\(-1/2\), with \(u_b\) <\(-1/2\). Swap the shores for \(B\). The linear functional \((u_a-u_b)\cdot u\) separates the projected convex hulls.
- **One split block.** All other bases are neighbours of that block, an independent set. They can occur on at most one shore (a second shared base would split twice). Equal projected convex combinations must therefore be supported on the split block only, by extremality of a polygon vertex. Its triangle separates disjoint shores.
- **Two split blocks.** The two bases are adjacent. No third base can occur: it would be adjacent to both. Equal projected convex combinations fix the weights of the two blocks. The two planes \(\{(v,iv)\}\) and \(\{(v,jv)\}\) intersect only at 0. Equality in the last four coordinates forces equality of the weighted triangle combinations in each block. In a block of positive weight this contradicts affine independence and disjoint shores.

Map each signed box-complex vertex to its sign times the homogenized auxiliary point \((x,1)\), extend linearly and normalize. A zero on a simplex would require equal convex combinations of opposite nonempty shores (last coordinate balances weights); empty shores cannot give zero. This is an equivariant map \(B_0(H)\to S^6\), so \(\operatorname{ind} B_0(H)\le6\) (ordinary box also ≤6). The index ceiling is not the obstruction here.
