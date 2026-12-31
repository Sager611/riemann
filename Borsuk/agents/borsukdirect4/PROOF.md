# Direct three-contact target

Fix diameter 1. Suppose that for each r∈[.322,1/3], each admissible supporting triangle of squared radius r, and each **finite** compatible set containing the triangle in its ball, there is a partition into five classes of diameter ≤.9999. Then every bounded input of this kind admits that same bound. Indeed adjoin the contacts in the closure and colour the graph with edges at distance **>.9999** by compactness of graph colouring, since we can add the contacts to every finite subsystem. Restrict to the input. The resulting colouring need not use the same parameters as a limiting classifier. No [transfer](../borsukcomplete4/TRANSFER.md) loss is incurred. One need not impose equality in the forbidden edge test. Avoiding only exact unit edges for finite inputs would not by itself prove this premise.

Write R=√r. In the equilateral trials put p₀=R(1,0) and p₁,p₂=R(−1/2,±√3/2). In the extreme trials replace −1/2 by c=1−1/(2r) and ±√3/2 by ±√(1−c²); both incident edges at p₀ have length 1. The endpoint shapes coincide. In both cases the contact triangle contains zero in its interior and fixes the unique circumball. Use b∈ℝ² for the complementary component of a point x. General triangles are still to be covered in any certificate.

The [previous C obstruction](../borsukarc4/PROOF.md) is not a .9999 obstruction by its cited lower estimate: 2.70593881/3 < .9999². This does not imply the old sites actually pass. The [qualitative endpoint proof](../borsukhalf4/CLOSED.md) does not give the particular margin .0001 either.

## Small-angle test

Distinct contacts separated by ≥.9999 can be moved slightly inward and given the same small nonzero transverse component without losing the strict inequality whenever the initial distance is >.9999. In particular at the extreme triangles a small positive angular lower bound on *all* long noncontact pairs is false. Any use of transverse separation must control points near the plane, or impose a radius cutoff.

## E5: exact finite inequality

Consider the [five-normal model](../borsukarc4/REDUCED.md) with the triangle's first contact ray fixed as the positive first axis. Let nᵢ(θ) be the rows of the published 5×4 matrix with the last two components rotated by θ. Use one fixed choice of reflections for a sufficient universal result; to disprove E5 all permitted reflections must fail.

At one phase a blocker consists of 10 sites zᵢₐ, a∈{0,1}, and four offsets b₀,…,b₃ (b₄=0). Its finite conditions at T=.9999 are

> |zᵢₐ|²≤r; |zᵢₐ−pₖ|²≤1; |zᵢₐ−zⱼᵦ|²≤1 for all sites and contacts;  
> |zᵢ₀−zᵢ₁|²>T² for i=0,…,4;  
> (nᵢ−nⱼ)·zᵢₐ + bᵢ−bⱼ ≥0 for all i,j,a.

This is equivalent to failure for every offset at that phase, by the [offset alternative](../borsukarc4/STRESS.md). For fixed r, triangle and phase: 44 real variables, or 40 after eliminating offsets. To maximise the minimum squared distance of the five designated edges introduce one additional scalar. For arbitrary r and triangle add one radial and two angular degrees of freedom. If studying one phase alone, rotate the sites to phase 0 by symmetry. For m prescribed phases use m copies **with every cross-copy distance ≤1**, hence 44m+3 degrees for a variable triangle. Failure of this relaxed finite test suffices; success is not a counterexample unless every phase in every frame is blocked by the same compatible set.

For any fixed five pairs put dᵢⱼ(θ)=minₐ (nᵢ−nⱼ)·zᵢₐ. Eliminating the b's gives all directed simple cycle sums of d nonnegative. Expanding each minimum yields a finite list A+B cos θ+C sin θ≥0. There are exactly 10·4+20·8+30·16+24·32=1448 such tests before removing duplicates. Thus phase sets of a blocker are finite unions of closed arcs (possibly isolated points). In particular a code that tests only a phase mesh cannot prove coverage. A blocker on a closed interval satisfies each of these tests at both endpoints and at the sinusoid's minimum whenever that minimum is interior. Conversely those checks suffice.


## One blocker: exact span bounds (for review)

A **labelled list** fixes one long pair for each of the five cells, not the offsets. At .9999 there exist such lists covering a continuous interval of length ≥20° at the endpoint and at .322 extreme. Throughout the band the phase locus of any one such list in a fixed frame is contained in an interval of length **<215°**. The second statement in fact only requires the four designated pairs for labels 0,1,2,4. It does not bound the combined coverage of different lists.

### Lower witness and distinct-list exclusions

The [integer lists](blocks.tsv) use units 10⁻¹⁰ in diameter-one coordinates. Fields are radius tag, angle t, planar and transverse reflection signs, then coordinates. For t=−1 the 10 sites are in order of cell index, two per cell. For every other t the first ten block phase zero with both signs +1; the second ten block t with the indicated signs. [multi.tsv](multi.tsv) stores radius tag, m and successive lists for angles 360j/m, 0≤j<m, signs +1. Radius 333 means endpoint, 322 means .322 extreme.

[cert.py](cert.py) tests all pairwise distances, designated long edges, ball membership and contact compatibility. Each contact surrogate is within 4 grid units by integer square-root rounding. All 1448 simple-cycle inequalities per list are checked exactly with normals from [family.tsv](../borsukarc4/family.tsv); 60°,120°,240° use ℚ(√3). For t=−1 substitute q=tan(θ/2); test (A−B)q²+2Cq+A+B≥0 at both endpoints of [−.08749,.08749] and any interior minimum. This contains ±tan(5°): for x=3.141593/36 the upper bound (x−x³/6+x⁵/120)/(1−x²/2+x⁴/24−x⁶/720)<.08749 follows by rational arithmetic.

Thus two lists need **not** exclude one another at separations 60°,120° or 180°, or at the three reflected choices in blocks.tsv. Nor must three lists exclude one another at 0°,120°,240°. Even the four quadrature phases can all be blocked simultaneously at 1/3. These are simultaneous obstructions to those phase choices only.

### Upper certificate

Write nᵢ=(Pᵢ,Qᵢ), x=(a,b). Suppose S is the closed locus of one list in a fixed frame. For every pair x in row i and y in row j (one endpoint from each), the two-cycle comparison gives
> (Pᵢ−Pⱼ)·(aₓ−aᵧ)+(Rθ(Qᵢ−Qⱼ))·(bₓ−bᵧ)≥0 for every θ∈S.

Use the frame's reflection to change coordinates if necessary. If S has no complementary gap longer than 2 arccos(.3), the direction opposite to any transverse difference is within arccos(.3) of one of those rotations. Therefore every cross-row choice satisfies
> L·(aₓ−aᵧ)≥.3 |D| |bₓ−bᵧ|,  L=Pᵢ−Pⱼ, D=Qᵢ−Qⱼ.                    (1)

For row i with planar endpoints a,a′ put m=max(0,T²−|a−a′|²). Adding (1) against a single endpoint y from row j, and using the triangle inequality, gives
> L·(a+a′−2aᵧ) ≥ .3 |D| √m.                                           (2)

The left side is ≤2|L| by diameter. In particular with j=1,0,4,2 respectively for i=0,1,2,4, a candidate row must satisfy .09 |D|² m ≤4|L|². Reversing roles gives (2) also for row j. These are exclusions between the *same* rows reused at a collection of phases. For distinct lists each endpoint must also be compatible with every other endpoint: for midpoints u,v and half-vectors h,k of two long segments this gives |u−v|²+|h|²+|k|²+2|h·k|≤1 by averaging each of the two opposite cross distances. More precisely both |u−v|²+|h±k|²+2|(u−v)·(h±k)|≤1 hold. No phase separation alone can discard those cross constraints.

The integer search [arcbox.cpp](arcbox.cpp) excludes (1)–(2) on the four indicated rows, **16 planar variables**. The two planar coordinate axes are taken with p₀ on the positive first axis. Here are the enclosure details:

* The three positive gaps between successive contact directions are ≤α=arccos(1−1/(2r)), so also ≥2π−2α. Throughout the band 120°≤α<124°. More sharply, c=cos α≥−89/161. Thus the first coordinates of the two remaining contacts are between −.33 and −.18: the lower bound follows from R≤.578 and c≥−89/161, the upper from cos(2α)≤2(89/161)²−1 and R≥.567. Their second coordinates have opposite signs and absolute values in [.46,.56] by r−x². Enclosures used in the checker (coordinate units 10⁻⁴) are (5725,0)±55 and (−2550,±5100)±750. These also enclose the reflected contacts.
* Each projected endpoint is in [−5888,5888]². A depth-d square has integer half-width 5888/2ᵈ. The first seven halvings are exact. Four child squares cover each parent; endpoint interchange when two parent squares coincide is immaterial. Site cuts use minimum possible planar distances to the origin and contact boxes. Projected diameter also cannot exceed 10000. Use the maximum planar separation in each row to compute a lower bound for m.
* The search uses the sign part of (1), the sum test (2) and the preceding one-row test. In the first two use maximum possible left sides, via the centre value plus the 1-norm of L times 2 or 4 half-widths. In (2) test sign before squaring. Coordinates are scaled by 10⁴, normal entries by 10⁹. Signed 64-bit intermediates suffice for dots (normal differences <10⁹/component, point differences <50000/component), then 128-bit for the squared comparisons (<10³¹).
* Each child row has ≤16 candidate endpoint boxes. Delete it only if some other row has no remaining compatible candidate. Enumerate the surviving mutually compatible tuples, descend on all, and never identify distinct parent squares. A leaf or timeout is not a proof. At k=3 (coefficient k/10) the tree returns EMPTY, 635531 nodes, maximum depth 5. This integer replay is independent of the continuous optimisers. Hence the assumed gap bound is impossible. The complementary gap exceeds 2 arccos(.3)>145°, yielding the asserted span. In particular at the three phases 0°,120°,240° not even four of the labelled pairs can be common to all three lists if those four are the indicated rows.


### Robust exclusion between distinct lists

At phases 0°,120°,240° in the same frame, take the first list as reference. Suppose in each of the four rows 0,1,2,4, the other two lists can each be matched to the reference endpoints within ε in Euclidean distance. For a cross-row comparison each of the two differences in the scalar product moves by at most ε per endpoint, so the loss is at most 2ε: direct squaring of the published normal differences gives norm <1. Use (1) with coefficient .5 and add 2ε to the left side, and use (2) with coefficient .5 and add 4ε. The one-row estimate is omitted. At ε=.005 the same integer checker returns EMPTY (495914 nodes, depth 6). Hence some row and some other phase must move by **more than .005** under either endpoint matching. This is a genuine cross-phase exclusion, not an assertion that the three blockers are incompatible. It is consistent with the exact triple witnesses above. The exclusions also hold with an arbitrary common angular shift.

### Replays

From this directory, standard Python and a C++17 compiler with signed 128-bit integer support:

    python3 -B -O cert.py
    c++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror arcbox.cpp -o work/arcbox
    work/arcbox

Create work/ first. [blocks.tsv](blocks.tsv) and [multi.tsv](multi.tsv) are the exact input certificates; no search code or fitted offsets are trusted. A survivor box or node cap printed at larger ε is not an obstruction.

