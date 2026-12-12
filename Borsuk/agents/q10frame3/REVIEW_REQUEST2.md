# Q10: joint extension for two exterior edges without pressure separation

**Theorem (for review).** In the [reviewed two-edge setup](REVIEW_REQUEST.md), keep the short low component C (graph diameter ≤7, with an edge), two disjoint far exterior edges and the small endpoint `|w|≤.17` on each. No signed pressure projection is needed. One generic frame admits a jointly proper full-list colouring for **every** allowed tie in that frame. The argument even allows mixed exterior isolates.

This handles the four-mixed-endpoint case with pressure directly shared on a far edge: neither common pressure nor the other high choices need be fixed in advance. Instead, select one endpoint of **each** edge on a common axis and give any selected residual endpoint an actual owner colour. One endpoint covers each exterior edge; no joint switch condition remains.

Use radius 1, `ε=1/65536`, `D²=3−ε`, `H′=.4−1/20480`, unit contacts `a_i` in W, and `x=w+b∈W⊕Π`. The [reviewed freezing rules](../q10deep/REVIEW_REQUEST.md) use W owners for the top/strip `S=L+z−m≥H′` and high band `z≥.7`, with `L=max_i a_i·w`, axial unit c, equilateral lateral rays `f_j`, `z=c·b`, `p=b−zc`, `m=max_j f_j·p`. Remaining polar patches and central loans take A₀. A far pair has squared distance ≥`D²`; all original fixed assignments are proper for every legal tie. The [reviewed short-component lemma](../q10frame2/REVIEW_REQUEST3.md#4-a-necessary-exterior-coupling-for-short-low-kernels) gives bipartiteness of C with its noncontact pressure neighbours P. The exterior is the induced graph on the remaining noncontacts.

## 1. One transverse bisector for both edges

On an exterior far edge xy label the small endpoint x. Write `A=(1−ε)/2` and `r=|w_y|`. Squared distance gives `−b_x·b_y≥A−.17r>0`, so neither transverse vector vanishes. Since `A−.17r>0` and `(A−.17r)²−(A²−.17²)(1−r²)=(Ar−.17)²`, we have `A−.17r≥√(A²−.17²)√(1−r²)`. With `|b_x|≤1` and `|b_y|≤√(1−r²)`, the two transverse unit directions have dot `<−.47`. Their sum thus has squared norm `<1.06` on either exterior edge. Taking the dot product of the two sums, at least one cross pair u,v has transverse unit dot `>−1.06/4=−.265`. Use the normalized sum of those two **unit directions** as axis c. Each chosen point has `α=z/|b|≥√((1−.265)/2)>.6`.

Choose one roll so that for each chosen point with `p≠0` some ray lies within 30° of `−p` (reduce both bearings modulo 120° and use the midpoint of a shortest joining arc). Thus for that ray `−f_j·p≥ρ|p|`, `ρ=√3/2`. This roll need not itself be generic. The strict bounds below ensure a common open neighbourhood of usable frames.

## 2. Actual owner loan on the chosen frame

Let x be either chosen endpoint. Put `λ=|x|`, `a=|w|/λ`, `t=|b|/λ=√(1−a²)`. Since x has a far neighbour, `.732<λ≤1`. For any far neighbour y, `x̂·y≤−k(λ)` with `k(λ)=(2−ε−λ²)/(2λ)`, decreasing in λ. The existence of y ensures `0<k(λ)≤1`. If `λ<.9`, then `k(λ)>.661` and `t>.491`: either x itself has `|w|≤.17` (so `a<.233`), or its far mate has `|w_y|≤.17` and `k(λ)≤.17a+t`. In both cases `a<.872`.

**Strictly top cases.** Always `S≥λ(a/2+t(α−√(1−α²)))`. For `λ≥.9, α≥.9` the right side is `>.9·.464>.4`. For `λ<.9, α≥.93`, use `a≤.872`: the concave function `a/2+.562√(1−a²)` is ≥.562 on that interval, giving `S>.732·.562>.4`. Also `a_i·w≥(λ²−2)/2` by the contact distances, so w lies in `(2−λ²)conv{a_i}`. At owner angle ≥30° the radial extent of that triangle is ≤`(2−λ²)/√3` (project onto the outward normal of the adjoining side, at angle ≤30° from the bearing). Hence `L≥ρ|w|` whenever `|w|>(2−λ²)/√3`. This holds if `λ≥.95, a>.70` or if `.9≤λ<.95, a>.77`. In these two cases `S≥λ(ρa−.2√(1−a²))>.4`. These strict top cases require no loan.

**Top/strip compatibility otherwise.** Pick any W owner i of x and a ray `f_j` as in §1. For `n=(a_i,c−f_j)`, `|n|²=3` and `q=n·x̂≥a/2+t(α+ρ√(1−α²))`. If a far y belongs to the frozen top/strip with owner i, then `H′≤S(y)≤n·y`. Orthogonal decomposition at `x̂` instead gives

`n·y ≤ −k q + √((1−k²)(3−q²))`.

This bound decreases in nonnegative k,q. The following rational margins suffice; upper limits on a and α are from the preceding tests. By concavity in α the fourth column bounds `α+ρ√(1−α²)` below on `[.6, α_max]`. Minimize `a/2+(factor)√(1−a²)` at an endpoint of `[0,a_max]` by concavity.

| λ | a_max | α_max | factor for t | k lower | q lower |
|---|---:|---:|---:|---:|---:|
| `<.9` | .872 | .93 | 1.248 | .661 | 1.04 |
| `[.9,.95)` | .77 | .9 | 1.277 | .577 | 1.19 |
| `≥.95` | .70 | .9 | 1.277 | .49999 | 1.261 |

In every row `(1−k_lower²)(3−q_lower²)<(H′+k_lower·q_lower)²`, giving the strict contradiction.

**Band, patches, centre.** In the last two rows `z≥.6·.9√(1−.77²)>.344`; a band neighbour would give `|x+y|≥z+.7>√(1+ε)`, impossible on a far pair. In the first row `z>.6·.732·.491>.215`, while a far pair has `|x+y|²≤2λ²−1+ε≤.62+ε<(.215+.7)²`. Both use `|y|≤1`. For patches, the roll gives `f_
u·p≤ρ|p|` for **all** rays (the two other rays are at least 30° from p). As `z≥.6|b|, |p|≤.8|b|`, the dot of x with each centre `f_
u/2+ρc` is nonnegative, and that with each `−ρ f_
u+c/2` is at least `−.3|b|`. Adding patch radius .03 leaves dot ≥−.33 and squared distance ≤2.66. Central loans are universally short (`(1+.73)²<D²`). Thus Aᵢ survives in x's **actual** list, including when i=0.

Every claimed safety bound is uniform over the corresponding frozen class and strict at the selected frame. The top-or-loan alternatives persist under small changes of the axis and roll: strict top score, the selected ray's capacity inequality, and the band/patch distance bounds are all continuous (use the actual six patch centres). An owner tie is harmless since `a_i·w=L` for each owner. The common neighbourhood meets a [generic chamber](../q10frame/REVIEW_REQUEST2.md#5-frame-quantifiers-and-precise-missing-lemma) of any finite input; the actual lists for each permitted tie are constant throughout that chamber.

## 3. Simultaneous colouring and scope

Keep all prescribed frozen colours. Give any residual chosen endpoint its actual owner A; u and v are short because they belong to different edges of the induced exterior matching. Colour residual `C∪P` by its two reserves, and the remaining residual exterior (now independent) with the third. All assignments concern the same input and frame, and work for **every permitted tie** there. In particular the far shared-pressure triangles need no reserve-only passage; their pressure sites get the bipartite reserve assignment after both exterior edges are covered.

The partition has diameter at most `D/√3` in diameter-one units, uniformly over this class. The proof also applies pointwise to infinite or compact inputs with the same structural hypotheses (short-component bipartiteness uses finite paths; the frame depends only on four endpoints); genericity is asserted only for finite inputs. This does not solve larger exterior covers, long low components, or all of Q10.

**Replay:** `python -B -O Borsuk/agents/q10frame3/replay2.py` checks the strict scalar inequalities with rational arithmetic. `--mutate` weakens the last row's certified q bound and must fail the top/strip capacity check. No frame sampling, fixture rerun, or new obstruction.
