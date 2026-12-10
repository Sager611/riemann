# Q10: a minimum branching conflict, and why it needs exterior coupling

**Review requested.** The smallest possible surviving low branching kernel can have pairwise compatible path tests but no joint endpoint choice. An exact 21-point input realizes this with actual lists after a proper high choice, on an open cap. The same cap, the opposite cap, and in fact every frame and allowed tie admit a repair. More generally a short low component and all its pressure highs form a bipartite graph; a single exterior vertex covering all remaining edges cannot obstruct the existential selector. This does not refute the exact branch-path reduction or settle the unrestricted selector.

Use the [reviewed lists and freezing](../q10frame/REVIEW_REQUEST2.md): radius 1, diameter √3, `ε=1/65536`, `D²=3−ε`, low cutoff `R_l²=769/1024`, score `S=L+z−m`, top/strip cutoff `.4−1/20480`, axial band `z≥.7`, six polar patches of radius `.03`, central loan `|x|≤.73`. Every point's B labels are untouched by freezing. A far edge means square at least D².

## 1. Six-low, seven-edge actual kernel

The contacts are `a₀,a₁,a₂` in W, with `a₁,a₂=−a₀/2±(√3/2)g` for a unit g perpendicular to `a₀`. In Π start with orthonormal `e₀,f,c₀`, and write `e=λe₀+τc₀`, `n=−τe₀+λc₀`, where `(λ,τ)=(1599,80)/1601`. Set

` s=.04, μ=3ε/4, κ=μ/(2s²), ν=√(1−κ²), R²=(3−μ−2s²)/4, N=R²+s² `.

The low sites have squared norm N and the following `(w,b)` coordinates:

| side | site | w | b |
| --- | --- | --- | --- |
| X | u | `s g` | `R e` |
| X | x₁ | `s a₀` | `R e` |
| X | x₂ | `−s a₀` | `R e` |
| Y | v | `0` | `−R e+s f` |
| Y | y₁ | `−sκ a₀` | `−R e−sν f` |
| Y | y₂ | `sκ a₀` | `−R e−sν f` |

Same-side distances are at most `2s`. Cross squares are `3−μ−2w·w′`: the two pairs `x₁y₂,x₂y₁` have square `3−2μ<D²`, the pairs `x₁y₁,x₂y₂` have square 3, and the five other cross pairs have square `3−μ>D²`. The induced graph is exactly the theta of paths `uv`, `uy₁x₁v`, `uy₂x₂v`.

**Twelve pressure points.** A point tagged to side `σ` (`+1` for X, `−1` for Y) with chosen W part w and f coefficient F is

`h=(w,−σ P e+Ff+Z n)`, with `k=(3−.99−N)/2`, `d=min_q(w·w_q+F f·b_q)` over that side, `P=(k+d)/R`, `Z=√(.99−|w|²−P²−F²)`.

Its squared norm is `.99`. Each comparison on its side has square `3−2(w·w_q+F f·b_q−d)`. On each side take three pins `(w,F)=(10⁻⁵ a_i,0)`; all three lows on that side are far to each pin since the deficit is ≤`4s·10⁻⁵<ε`. Also take:

| side | target | w | F | prescribed B in the bad choice |
| --- | --- | --- | --- | --- |
| X | u | `−.07g` | `0` | B₂ |
| X | x₁ | `−.07a₀` | `0` | B₀ |
| X | x₂ | `.07a₀` | `0` | B₁ |
| Y | v | `.27g` | `−.04` | B₂ |
| Y | y₁ | `.26a₀` | `.04` | B₁ |
| Y | y₂ | `−.26a₀` | `.04` | B₀ |

Each row is far exactly to its target. The X gaps to other sites are at least `2s·.07`. The Y deficits to non-targets are at least `2s·.04(1+ν)` if one is v, and `4sκ·.26` between y₁ and y₂; these exceed ε. The formula ensures admissibility, including exact tangencies. Across all pressure rows `|d|≤max(s·10⁻⁵,s·.07,s(.04+.26κ))`, `d≤0`, `.72<P<.73`, `.61<Z<.70`, `|w|≤.27`, `|F|≤.04`. These bounds give pressure–pressure square `<4(.73²+.27²+.04²)+.09²<D²`, and on the wrong low side the dot is `>.72·.865−s·.31`, giving short distance. All contact comparisons outside the triangle are short by `|w|≤.27` (pressure) or `|w|≤s` (low). There are 21 distinct points, only the three contacts unit. Averaging squares about any centre over the contacts forces radius 1. All coordinates are algebraic.

## 2. All paths separately extend; even any two extend together

Use `c₀` with rays `e₀,−e₀/2±(√3/2)f`. All six lows are residual: `S≤s+τR`, `|z|≤τR`, and their norms exclude patch/central loans. All six pressure points from X are residual: `L≤.07`, `z=λZ−τP<.7`, `m≥λP/2`, and `.53<z<.7` avoids every patch by height. Each Y pin has `Z>.676`, so `z=λZ+τP>.7`, and is outside patches by height (`.7<z<.74<√3/2−.03`). It freezes to its unique W owner i, irrespective of whether it first passes the top test. Each Y selector has `|w|≥.26`, `Z<.65`, `z<.7`, and `S≤.27+z−(λP−τZ)<.4−1/20480`. Thus all inequalities relevant to disposition persist on an open cap. Contacts keep their own A. The nine residual highs are independent and all have all six actual colours.

Give the three residual X pins their respective Aᵢ and the six selectors the indicated B. Every low loses all A's (three actual pin deletions) and its targeted B (one actual high deletion); there is no singleton assignment or degree peel. The branch lists at u and v coincide with `{B₀,B₁}`. The direct edge requires unequal endpoints. The path through y₁ and x₁ forbids just `(B₀,B₁)` and the path through y₂ and x₂ forbids just `(B₁,B₀)` (in order u,v): each propagates its forced colour through the common interior label B₂. The two long paths together allow the diagonal, and either long path together with the direct edge allows one off-diagonal pair. All three have empty intersection.

**Exact base-cap alternatives.** For a length-three path with interior lists of size ≥2, a list of size ≥3 makes the path free. Two equal two-lists forbid only diagonal pairs; disjoint ones forbid none; two sharing one colour forbid exactly the ordered pair of their two exclusive colours. Thus each long path forbids at most one pair allowed by the direct edge. Any bad high choice must give both branches the same two-list (all low lists have size ≥2 under any proper high choice); the two long paths must forbid its two off-diagonal pairs. Since the three Y lows initially have just B and each sees one selector, the shared branch pair and the remaining label must be a permutation of B. This determines all six selector labels and makes the intersection of the required deletions on X exactly A. Hence the three common X pins must take the three A's in some order. Conversely these choices fail, as above: exactly `3!·3!=36` of `6⁹` proper high choices in this cap. No high-choice search is needed.

Deletion-minimal for the displayed high choice: relaxing any one low list by one colour either removes a long-path constraint or increases the number of eligible direct pairs beyond two. Each individual pressure source is the sole deleter of its label at some low, so deleting any one repairs. Deleting any low also repairs: with at most five lows any surviving min-degree-two core is bipartite, since on an odd k-cycle `2|x|≤k·.063` by telescoping adjacent sums, but `|x|≥D−R_l>.863` on a low edge. On ≤5 vertices a bipartite connected min-degree-two graph is C₄ or K₂,₃. For C₄, shrink to two-lists, alternate if equal, otherwise start at a list-change edge with a colour absent at the other endpoint and greedily traverse the other path. For K₂,₃ use a common branch colour if possible, or one of four branch pairs since each of three interiors forbids at most one pair for disjoint two-lists. Thus six is minimal in low vertices; seven is minimal in edges at six vertices for a connected surviving branching core (degree sum >12). No minimum total input size claimed. These are ordinary list obstructions, here realized geometrically with full actual deletions.

## 3. Repairs across choices, frames and ties

**Same cap:** give all residual highs B₂. All lows can now take B₀ on X and B₁ on Y. **Reverse cap:** reverse c₀ with the same unordered rays. Every pressure height was positive and >`.53`, so all pressure points now have `S≤.27−.53` and avoid every fixed loan. Keep the six selector labels exactly as in the bad choice and keep the X pins at Aᵢ. Reassign the former Y pins B₂. The X sites retain their former two-lists, and Y keeps every A, so give Y one common A and extend. These are strict caps containing generic chambers.

**All frames and ties:** the entire noncontact far graph is bipartite before freezing: take the X lows plus Y pressure points on one side, the Y lows plus X pressure points on the other. Restrict its fixed two-B colouring to the residual, keeping every permitted frozen A assignment. This witnesses full actual-list extension in every frame, including ties and nongeneric boundaries. In particular this is not an all-frame obstruction to joint selection.

## 4. A necessary exterior coupling for short low kernels

Let C be a connected component of the pre-freeze low far graph of graph diameter ≤7, let P be its noncontact high neighbours, and put `Z=X\(contacts∪C∪P)`. Then **the far graph on `C∪P` is bipartite**. To see this, set `δ=.063` and `M=D²−1−R_l²`. Along a low path of length k the appropriate signed difference of the endpoints has norm `<kδ` (or zero for a trivial path), since `|x+x′|²≤4R_l²−D²<δ²` on each low edge. The odd-cycle argument of §2 excludes odd cycles of length ≤27. A breadth-first tree of depth ≤7 would give an odd closed walk of length ≤15 if an edge joined two vertices of the same depth parity, so C is bipartite. A high far from a low x has `x·h≤−M/2`. It cannot see both sides, since two opposite-side low vertices have sum of norm `<7δ<M`. Two highs h,h′ adjacent to same-side lows x,x′ must be short: the low separation is at most `6δ`, and `−x·(h+h′)≥M−6δ>R_l√(4−D²)`, whereas a far pair h,h′ has sum norm ≤`√(4−D²)`. Hence each pressure side is independent. Combine each low side with the opposite pressure side.

**Direct deletion count.** In a blocked θ(1,3,3) as in §2 the three lists on each side have empty intersection: the two-list at its branch consists of the two off-diagonal labels, and each other vertex keeps just one of them. If all lists are obtained by direct deletions from outside the six lows, each side therefore needs six different-coloured sources, with no source shared between sides by the dot bound. The same-side bound also applies to contacts, so at most two contacts supply any deletions (they form a clique). This gives ≥19 total sites for such direct theta conflicts, and ≥21 if contacts are short to the lows. No minimum for kernels with prior low propagation claimed.

**An exterior edge is necessary if every high choice fails in a fixed frame:** if the surviving Z is independent, the two-B colouring on `C∪P` and the third B on Z extend, irrespective of all ties and shrinking of C/P by freezing. **A one-vertex exterior cover is insufficient even across frames:** if every pre-freeze far edge in Z touches one vertex j, then some generic chamber has full extension. This follows from the next dichotomy, which uses only the original freezing.

For any point j, write `w=|w_j|`, `r=|b_j|`. If `L(j)+r>.4`, choose the axis parallel to b_j (any axis if b_j=0): j is strictly top and remains fixed on an open cap. Otherwise, if j has any far neighbour, **all** its far neighbours are strictly top in **every** frame. Indeed `|j|>.732`, but `w/2+r≤.4` forces `r<.035` by the convex bound `|j|²≤(.8−2r)²+r²` on `[.035,.4]`; hence `w>.731`. Let φ be the angle of `−w_j` from its nearest contact aᵢ. Since `L(j)=w cos(π/3−φ)`, `.731(.998/2+(√3/2)·.063)>.4` implies `cosφ>.998` (monotonicity for `φ∈[0,π/3]`). The contact inequality gives `2w cosφ≤2−|j|²`, so `w<.734`, `|j|<.735`. For `û=−j/|j|`, this yields `|û−a_i|<.123`. A far y has `û·y≥(D²−1−|j|²)/(2|j|)>.993`, so `|û−y|<.119`. Thus `|y−a_i|<.242` and `S(y)≥1−2|y−a_i|>.4`, using `L(y)≥1−|w_y−a_i|` and `z−m≥−√2|b_y|`. This establishes the dichotomy. After freezing either j on an open region or all its neighbours everywhere, Z is residual-independent. No extra freeze rule was introduced.

**Scope.** In particular a six-low branching block with no nonlocal pressure coupling cannot obstruct the reduction, even with a star of exterior conflicts: any all-frame obstruction containing a short pre-freeze low component would need exterior vertex-cover number ≥2. No conclusion for large low components or the joint constraints of a genuinely coupled exterior. The exact branch-path compression itself remains an equivalence, not an independently sufficient path test. The finite-to-compact bridge at common D would still require the unrestricted selector on all finite inputs; the pointwise colourings above already have uniform diameter ≤`D/√3` on inputs satisfying their hypotheses. No Lean or endpoint settlement.

**Replay:** `python -B -O Borsuk/agents/q10frame2/branch.py`. `--mutate` changes the y₁ selector from B₁ to B₂ and must reject the no-common-choice assertion (joint extension returns). The checker verifies exact scalar bounds and the finite endpoint relations; all-frame coverage follows analytically above.
