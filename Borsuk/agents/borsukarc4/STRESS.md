# A genuine finite test for translated normals

For finite X let P be the set of unordered pairs at distance **strictly** greater than √3·.9485. Ignore the trivial P=∅ case. Let nᵢ be five fixed normals, bᵢ arbitrary offsets. Require strict assignment, equivalently a fixed tie convention followed by a sufficiently small priority perturbation. Write
> Fᵢ(b)=min_{e∈P} max_{j≠i, x∈e} (bⱼ+(nⱼ−nᵢ)·x).

**Offset alternative.** Exactly one is possible:
1. Some b has Fᵢ(b)>bᵢ for all i. Then no pair lies simultaneously in the same closed winning cell. A generic small perturbation gives unique winners.
2. Some c has Fᵢ(c)≤cᵢ for all i. Equivalently, every closed winning cell contains a long pair at the **same offsets**. At most five pairs then suffice to preclude every other choice of offsets for those normals.

Indeed F is monotone and commutes with common translations. Given 2, choose i maximising bᵢ−cᵢ. Then Fᵢ(b)≤Fᵢ(c)+bᵢ−cᵢ≤bᵢ. To see exhaustiveness use G=(I+F)/2 and normalise by subtracting the fifth coordinate. If M is the maximum absolute normal-difference dot product at the sites, each Fᵢ(b) differs from max_{j≠i} bⱼ by ≤M. For span s=max b−min b, the components of bᵢ+max_{j≠i} bⱼ lie in an interval of length ≤s (at the top one uses the second-largest value). Thus span G(b)≤s/2+M. Brouwer on the compact convex set b₅=0, span b≤2M gives F(b)=b+λ1 for a scalar λ. The sign of λ gives 1 or 2. Comparing two eigenvectors at maximal and minimal differences gives uniqueness of λ, and the same comparison shows its change is bounded by the largest change of any normal-difference dot product.

This is a fixed-normal equivalence. If the normals depend on a phase or shape, a different collection of five pairs may work at each parameter. In particular a certificate for one phase must not be interpreted as a global obstruction.

## Why a diameter derivative is insufficient, and its replacement

For finite inputs the diameter objective over parameters is locally constant at every strict labelling. A zero gradient there says nothing about optimality. Instead for a long edge e and colour i set
> f_{i,e}(q,b) = max_{x∈e, j≠i} [ (nⱼ(q)−nᵢ(q))·x + bⱼ−bᵢ ],  
> H(q,b) = min_{i,e} f_{i,e}(q,b).

Here q is the shape and angle, with the discrete frame fixed. Failure for all parameters means max H≤0; this is a genuine maximisation problem. The offsets attain the maximum for fixed q by the eigenvector argument above. Use b₅=0. Their span is bounded by 2M, and q lies in a box times a circle, so a global maximum is attained.

At a maximiser, for **each** tight (i,e) pick any one attaining (x,j) in its inner max. The convex hull of these selected branch gradients must intersect the outward normal cone of the shape box (zero in offset and angle coordinates). Otherwise separation gives a feasible tangent direction in which all the chosen branches strictly increase, so all tight f increase; by finiteness the others remain above them. This contradicts maximality. Carathéodory gives ≤p+1 gradients in p variables. The following finite **necessary** system results:

1. At most p+1 mutually compatible long pairs (all their sites in the unit ball, compatible with the contact triangle). Include the triangle as fixed data. Sites may repeat.
2. Some allowed shape and phase, centred offsets b₅=0, and a scalar h≤0. For every long edge induced by the sites and the contacts and every colour require f≥h. For each selected edge/colour require f=h and one designated attaining endpoint and competing colour.
3. Nonnegative coefficients summing to one on the selected gradients. The sum of ∂/∂bₖ terms (δⱼₖ−δᵢₖ) vanishes for k<5, and the sum of the angular derivatives also vanishes. For shape k the sum of ((∂ₖ nⱼ−∂ₖ nᵢ)·x) is zero in the interior, nonnegative at the upper face, nonpositive at the lower face.

All constraints are semialgebraic, using a unit vector for the common angle; its derivative is the quarter-turn. Offsets balance directed edges i→j. Therefore every positive stress contains a directed cycle. This reduction involves no general-position or differentiability assumption at the seams.


## Exact falsifier of the local-to-global inference

The necessary system can have solutions even when the selected sites do not obstruct the rule. Use one edge with both ends on the transverse plane. In fact x=(0,0,−.84u), y=(0,0,.84u) are admissible and long; all contacts are compatible. Set bᵢ=−nᵢ·x up to a common translation and expose an edge of the convex hull of the transverse normals in direction u. Then i,j are tied for the maximum at y. Every f is ≥0 due to x. The two opposite selected branches at x cancel identically including angle and shape derivatives. This is a feasibility witness with exact algebraic coordinates whenever the chosen shape has algebraic entries. A stronger global test is essential.


For the E5 matrix (rows indexed 0,…,4 here), take θ=0, no reflection, v=(−369652115,−154534709), u=v/|v|. This is the left normal to the transverse edge from row 0 to row 2 after multiplication by 10⁹. Their common support is strictly above the other three; direct integer dot products suffice. Even adding all induced long edges gives f≥h=0. Indeed, before subtracting the common offset, b=.84 Nu (using the transverse columns) lies coordinatewise within .002 of (.202,−.123,.202,.027,−.308), by squaring 400·10⁶<|v|<402·10⁶. The three contacts thus have distinct strict winners 3,0,2 respectively (substitute 1.732<√3<1.733). The only other long pair is xy. For xy take the two tight colour indices 0,2 and select the opposite competing branch at x with weight 1/2 each. This certifies the displayed existential stress, not stationarity against every alternative branch selection. At zero offsets and half-angle tangent −2, the three contacts have distinct winners and the two transverse endpoints have distinct winners. Their mutual squared distance is 2.8224 and cross distances to the contacts are 1.7056, so this other phase succeeds on the same input. [stress.py](stress.py) provides an exact integer check.

### A stronger global condition at five parameters

For a fixed discrete frame, on the phase circle take the union over **all** ordered choices of one long pair eᵢ for each closed cell. For each such choice define

> dᵢⱼ(θ)=min_{x∈eᵢ} (nᵢ(θ)−nⱼ(θ))·x.

The five pairs occupy their five closed cells simultaneously for some offsets exactly when every directed simple cycle has nonnegative d-sum. Indeed these are precisely the difference constraints bⱼ≤bᵢ+dᵢⱼ; the converse uses shortest paths from a new root. Each cycle condition expands to the conjunction over its endpoint choices of A+B cos θ+C sin θ≥0. Thus the obstruction set is a finite union of closed arcs and isolated rays, computable by sorting their endpoints. By the offset alternative a global counterexample to E5 requires **the full circle covered in each allowed frame**. Conversely such coverage is sufficient. No bound of six pairs on the total cover follows from the local first-order argument.


## Numerical stress and offset checks at .9485

For the stress above the unnormalised transverse support values times 10⁹ are 96245335185687569, −58530079639641666, 96245335185687569, 12949076519143912, −146909667096342675, from `python3 -O stress.py`. This solves the necessary system in [E5](REDUCED.md) **with** a positive balanced stress; it does not yield a counterexample to E5. In particular its two endpoints should not be filed as a new failure in the regression list.

As a stronger numerical attack, [circle.py](circle.py) evaluates min and max of Fᵢ(b)−bᵢ at the iterated offsets (bracketing λ by monotonicity). At angle zero the unreflected template gave λ≈.121927 on the pentagon seed, .085486 on the decagon, and .053116 on each dense version. A separate 5° mesh on all six rings gave .053116, and the planar reflection gave .030163. The program also tests the contacts, an axial transverse ring of radius √3/2 and three transverse rings over ±a pᵢ (one common sign). It uses the largest common radius compatible with the contacts, the other identical-radius rings and the unit ball. Of the 33 nondegenerate choices a=.05,.10,…,.95 across the two signs, the smallest computed lower bracket was .0560799 (negative sign, a=.45). No global blocker emerged. These are **numerical mesh results**, not minima over a continuum. The genuine global circle-cover test remains open for arbitrary compatible X.

