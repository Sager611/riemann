# At T=.9999: tests after the sector bound fails

The [worst margin](STRESS.md) is −.0001, so a certificate of that proposed bound is impossible. Here are strengthened rules. Only the stated reductions and barriers are claimed, not a five-colour theorem.

## S. Separate gates

For finite inputs and each owner i take the minimum height gᵢ incident to a long same-owner edge, or ∞ if none (∞ belongs to the strengthened test; in rule C itself gates are at most √r). In the mixed-safe regime (no such edge with an ineligible endpoint), these gates dominate all other choices of separate lower cuts including separate cuts on the two free arcs when each satisfies mixed safety: they delete eligible vertices and all long owner edges still have both endpoints eligible. Thus a test of R with active gates costs at most six more sites, one witnessing pair per used owner. It suffices to include, for every owner of a selected window endpoint, a long same-owner anchor pair with one endpoint no higher than any of that owner's selected endpoints. The actual minimum can be smaller; this only adds eligibility. Conversely every obstruction in a finite input at the active gates supplies such anchors, with repetitions allowed. A witness for the strengthened R test still does not determine default feasibility on a longer third arc.

The [active witnesses](../helpers/arcactive/RESULT.md) defeat the uniform-residue S test at n=3,5,8,12, both at .322 extreme and 1/3 equilateral. Their designated lengths exceed .999995 and each used owner has a strictly long anchor pair. For all four sizes the omissions are k=2 at every residue. [Continuous cover](../helpers/arcfullactive/RESULT.md): 24 designated pairs and 3 anchor pairs at .322 give minimum window length ≥.997 and anchor lengths >.99995 for all residues. With the gate defined at T this puts the signed margin of any such mesh at **most .0029**. This last result does not attain T or rule out a smaller positive margin.

## H. A uniform height cutoff for the half circle

**Proved reduction, pending review.** On the entire band use g=.37 and call h≥g high. Two low points of the same nearest owner are at distance <.995; two high points with transverse angle ≤90° are at distance <.998. The first claim deliberately says nothing about mixed pairs. Consequently the high half-circle conflict graph is bipartite, with the quadrants as sides, and the low points can be precoloured. Here is a derivation.

**Low.** If the planar dot product is nonnegative, the squared distance is at most 2r+2g²<.941. Otherwise the planar directions are on opposite sides of the owner ray with deviations α,β≤A/2<62°, α+β>90°, hence each >28°. The angle through the owner from a site to the other-side adjacent contact lies between 112°+α and 124°+α (use β for the other site). Its negative cosine is ≥cos(68°−α), since even at 186° the excess past 180° is at most 6°. Thus for planar length x and height h
> x²+h²+2cx ≤ .678,    c=.433 if α≤48°, .532 otherwise.

Indeed √r>.567 and .567 cos 40°>.433, .567 cos 20°>.532. On the quarter disk x²+h²+2cx≤.678 with x,h≥0 and h≤g, the maximum of λx²+2h² for λ≥1 is bounded by the larger of its two values at h=0,g on the curved boundary: with u=h², λ(√(.678+c²−u)−c)²+2u is convex. For the upper values λ below, one can instead check monotonicity via 2−λ(1−c/√(.678+c²−u))>0 since λ<2. At h=g the respective upper bounds on x are .421 and .376 by squaring. For the two sites the squared distance is bounded by
> (1−cos(α+β))(x²+y²)+2(h²+k²).

According as zero, one or both deviations exceed 48°, take λ=1.105,1.343,1.56 respectively (angles ≤96°,110°,124°). The three resulting bounds are <.940, <.976, <.989. All decimal trigonometric comparisons here also follow by Taylor through degree 10 with error ≤|z|¹¹/11! for |z|≤.7, using sin 6°, sin 20°, sin 34° for the three excesses.

**High.** Apply the [free-angle derivation](ANGLES.md) through the height derivative argument at g=.37. It uses no upper restriction g≤.30 until checking the diagonal cap and monotonicity. At g=.37, q/√(r−g²)<.315/.43<√(1−t²), so the cap is inactive on the diagonal. For this estimate replace T by .998; the derivative test still holds as T<1. The squared distance at transverse cosine zero in the extremal envelope is
> 4t²(H+M)²+2g²,   H²=(1−t)/2, M²=H²−g², t=1/(2r)−1.

This increases with t since 4HM>t even at t=89/161 (square both sides), and 4HM decreases with t. At that endpoint H<.473, M<.295, t<.553, so this is <.99530<.998². Thus the extremal cosine for distance .998 is negative, excluding any pair of cosine ≥0. This does not require the infimum angle at that new target to be attained.

**Remaining list problem.** Precolour the lows by owner. Let L(x) consist of the three contact colours minus those of low long neighbours. By rotating four successive 90° quadrants Q₀,…,Q₃, put the first two in colours 4 and 5. Use L on Q₂,Q₃ and allow 5 also on Q₂ whenever there is no long neighbour in Q₁. Allowing 4 instead tests the opposite extra choice (check Q₀ instead). The only surviving constraints are list membership and disequality on long edges from Q₂ to Q₃, because all within-quadrant tests pass. A fresh sixth colour, if allowed instead, makes the condition simply L(x) nonempty on Q₃; that alone would not give five. In particular raising g from the mixed-safe cuts requires handling empty lists. This is not a reduction to unconstrained bipartite colouring.

### Exact obstruction, even with either reserve colour allowed on the third arc

Take r=1/3, R=1/√3. In the two planes let eᵢ and fⱼ be unit vectors at 0°,120°,240°. Use
> pᵢ=(R eᵢ,0),   Uⱼ=(0,R fⱼ),   Vᵢⱼ=(eᵢ/2,−R fⱼ/2).

All 15 points lie on the sphere and p₀+p₁+p₂=0. Distinct p's and distinct U's have distance one. For V's, squared distance is .75 times the indicator of different i plus .25 times the indicator of different j. The p–U squared distance is 2/3, p–V at most 2/3+R/2<1. Finally |Uₖ−Vᵢⱼ|²=1 when k=j and .5 otherwise. This checks diameter one.

Each Vᵢⱼ has unique owner i and height R/2<.37. Hence **all three U's have empty lists**. They form a triangle of unit edges and cannot be coloured from the two reserves, even without any angular restrictions. This rules out every common gate >R/2, or separate gates all >R/2, when lows are permanently assigned to their nearest contact. The attack applies also if a reserve can be used in both remaining quadrants. For the fresh-sixth diagnostic the three empty sites do fit in three consecutive quadrants: place bearings 0,120,240 in quadrants beginning at −15,75,165.

This does **not** refute C. Take common g=.285, sectors [90,210), [210,270). These remove U₁,U₂ and all Vᵢ₀ from the default colours. The only other V bearings are 300 and 60. Remaining default distances are bounded by the preceding calculation (U₀ has no remaining V-neighbour of length 1); neither free interval contains a long edge. This input demonstrates exactly why raising the cutoff to make all quadrants free cannot by itself prove C.


The [five-high-site construction](../helpers/arcempty/RESULT.md) defeats even the fresh-sixth diagnostic at g=.37. For example take [the .322 extreme](../helpers/arcempty/extreme-5.json) with 5 high and 15 low sites plus the contacts. High i (numbered from zero) has three long neighbours at indices 5+3i+j strictly owned by j=0,1,2. Determinants and dot products for consecutive transverse vectors of the sorted highs, including wrap, are positive: all gaps are strictly below 90°. Hence Q₃ always contains an empty-list site. [Rational replay](../helpers/arcempty/cert.py) checks these signs and all geometric constraints. The same test applies to [the endpoint](../helpers/arcempty/third-5.json). Neither example forbids changing the cutoff. Indeed at the endpoint with g=.285, every quadrant is good by φ>92° and every list contains at least its owner by mixed safety. At that gate the fresh-sixth diagnostic succeeds for every input there.

**Numerical comparison.** On [64 other samples](../helpers/arcqchain/RESULT.md), the baseline half-circle list assignment already passed at g=.37 and the slab gates. Both reuse choices and the fresh sixth passed too, as did the .27 controls on two samples. The largest estimated within-colour distance was .9998912211, only .0000087789 below T. The explicit empty-list counterexamples above were not among these inputs.

## E5. A chain of single-row changes

Fix a frame of the [direct E5 system](../borsukdirect4/PROOF.md). For finite X a list A chooses a long pair Aᵢ in each of five rows. It blocks phase t at offsets b when for every i, x∈Aᵢ and j
> nᵢ(t)·x+bᵢ ≥ nⱼ(t)·x+bⱼ.

Let I(A) be the set of phases with such offsets. By [cycle elimination](../borsukdirect4/PROOF.md) these are finite unions of closed intervals and singleton points. Use [the offset alternative](../borsukarc4/STRESS.md) so failure at all offsets for phase t is equivalent to membership in at least one I(A).

**Exchange lemma (proved here).** For fixed t the graph of blocking lists, adjacent when differing in exactly one row, is isometric for Hamming distance. In fact if A,B have witnesses b,c, put zᵢ=min(bᵢ+s,cᵢ). At each row attaining the minimum on the first branch choose Aᵢ; on the second choose Bᵢ. Either witness branch may be used at a tie in this offset minimum; this does not change the tie convention for classifying sites. Indeed the chosen row has unchanged score relative to its own branch and competitor scores can only fall. Increase s from below all cᵢ−bᵢ to above all of them. Each differing row changes once; order tied switches one at a time at the same s. The argument works simultaneously over any finite number of lists by using the coordinatewise minimum of their shifted witnesses. It does not imply that arbitrary hybrids work.

**Circular criterion.** A complete obstruction in this frame exists on X iff there is a cyclic chain of labelled lists A¹,…,Aᵐ and increasing (not necessarily strictly) cut phases t₁≤⋯≤tₘ₊₁=t₁+360 such that each list blocks throughout its corresponding closed interval and adjacent lists including the wrap differ in at most one row. All sites come from the same compatible X. Indeed sort the finitely many endpoints of all I(A), choose one covering list inside each open gap and extend to its closure. At each seam the incident lists block together, so insert the exchange path using zero-width intervals. Conversely this chain covers every phase. This is a fixed-frame criterion; for failure of all permitted frames they must all have chains in the same X.

With m row changes on a closed chain and k rows ever changed, the number of distinct designated pairs is at most m+5−k: a changing row visits at most as many values as it makes changes. One can encode this using at most 2(m+5−k) sites, 8(m+5−k)+3 scalars before eliminating one transverse rotation, and no free offset variables. For a fixed finite set of pairs use all their sinusoid endpoints to cut the circle, rather than introducing continuous seam parameters. The criterion does not give a universal m. For any proposed chain one must check each interval, not just its end labels.

In particular, conditional on the [four-row exclusion](../borsukdirect4/PROOF.md#robust-exclusion-between-distinct-lists), ignoring changes only to row 3, at least one row change among 0,1,2,4 is necessary on every closed 120°-spaced **triple of sample phases** in the sense that the three restrictions cannot all agree. More quantitatively, somewhere in that triple two row pairs in a common row have endpoint matching distance >.005. This statement concerns the restrictions at the three phases, not the number of blocking lists sampled in one intervening gap.


### Fixed triples: a 12-variable exclusion

**Certified, pending review.** In family 0 with planar contact axis p₀, none of 014, 024, 124 can retain its three pairs unchanged over a trine, a quadrature or a full turn. Rows 012 cannot retain theirs for a full turn. Thus any full chain changes at least two of rows 0,1,2,4, requiring at least four single-row changes. This only uses two-cycle comparisons, not the offset alternative. Here “fixed” means the *same* unordered two sites in each named row, while offsets and other rows may vary at will.

For row i write nᵢ=(Pᵢ,Qᵢ), and for its endpoint x write x=(aₓ,bₓ). Between i and j let l=Pᵢ−Pⱼ and v=Qᵢ−Qⱼ. At any common blocking phase compare that endpoint with any endpoint y in j in both directions. Offsets cancel. On a trine, a quadrature or the full circle some phase rotates v to within respectively 60°,45° or 0° of the opposite of bₓ−bᵧ. Thus for c=.5,.7,1 respectively
> l·(aₓ−aᵧ) ≥ c|v| |bₓ−bᵧ|.

Add for both endpoints x,x′ of row i. A necessary condition is
> l·(aₓ+aₓ′−2aᵧ) ≥ c|v| √max(0,T²−|aₓ−aₓ′|²).

Only x,x′ and y need stay fixed through these phases. The left side is ≤2|l| by diameter. Include the analogous estimate for the row j pair. These six planar endpoints are all the continuous variables.

[Three-row replay](../helpers/arc3row/RESULT.md) specializes the [four-row test](../borsukdirect4/PROOF.md#upper-certificate). For reproducibility run its C++ checker without arguments (ε=0). Integer scaling 10⁴ for sites and 10⁹ for normals. Boxes for p₀ and its two neighbours are centred at (.5725,0) and (−.255,±.51), radii .0055 and .075 in max norm. Indeed the gaps lie between 360−2A and A, hence in [112°,124°]; .567<√r<.578 gives the stated outer intervals (for the transverse coordinate in the contact plane, sin 112°<.93 and sin 124°>.82). The initial site square has half-width .5888, halved through .0046 with common width per level. Both ends of the same row can be swapped when in the same parent square. Distance minima check ball, contacts and diameter. The upper endpoint separation bounds the missing squared length below; dot upper bounds use the centre plus the coordinate radii times the absolute normal components. Require nonnegative signs before squaring. Delete options with no partner in another retained row; test all surviving triples before splitting. A feasible triple survives by induction. Only EMPTY certifies exclusion.

| Rows | c=1 | c=.7 | c=.5 |
|---|---:|---:|---:|
|012|643465|open|open|
|014|123124|167635|337273|
|024|177310|261366|739722|
|124|61880|125216|932021|

Numbers are exhausted nodes, not margins. For 014 use the [sharper checker](../helpers/arc014/RESULT.md): scale 40000, halve through .00115 (exhausts already at depth 7). Split the squared radius into four closed bands [u,v] and each nonaxial contact's first coordinate into 15 strips [a,b] of width .01 from −.33 to −.18. Enclose its unsigned second coordinate between √(u−a²) and √(v−b²) by outward integer roots. Keep a separate bit per band and strip for each sign. All six endpoints must admit a common band and, within it, a common strip for each sign. This is necessary because both contacts are fixed across all rows. Test the one-row bound against every retained partner. All other tests are as before.

The .005 perturbed passes of the first checker did not prove exclusion. At ε=0, if only one of rows 0,1,2,4 changes, the other three stay fixed, contradicting one of the four full-turn exclusions. A changing row must change at least twice to close. Moreover at every trine, either row 4 changes among the samples or at least two of 0,1,2 do. This last assertion follows from the three trine exclusions containing row 4, not the unresolved 012 test.


### Testing the chain on supplied blockers

Use family 0 with (++), taking each line of [multi.tsv](../borsukdirect4/multi.tsv) and [blocks.tsv](../borsukdirect4/blocks.tsv) independently. In each of 17 samples, allow row i to take its prescribed pair from *any* of that line's lists, without moving endpoints. The [exact pass](../helpers/arcexact/RESULT.md) rejects all **1,860** non-original choices at every phase. Of 36 original lists, 30 have nonempty phase locus. The 24 within-line pairs have disjoint loci. Thus no chain in this restricted library covers a turn: by connectedness the disjoint closed loci cannot cover unless a single list covers the turn, excluded already by fixed triple 024. This does not test arbitrary long pairs from the same point set.

Here are the arithmetical details. Each directed edge i→j of the offset inequalities contributes the difference score at one of the two row-i sites. Scale to integers A+B cos θ+C sin θ. Test every directed simple cycle with each choice of site (40 two-cycles and 1,408 longer tests); every sum must be nonnegative. Substitute (cos θ,sin θ)=σ(1−z²,2z)/(1+z²) for z∈[−1,1] and both signs. The numerator becomes az²+bz+c with a=A−σB, b=2σC, c=A+σB for the summed coefficients. In a dyadic box z=(m+u)/d, |u|≤1, multiply by d². Writing v=am²+bmd+cd², the Bernstein coefficients on the box are
> v+a−(2am+bd),   v−a,   v+a+(2am+bd).

If all are negative the box is impossible by nonnegativity and partition of unity of the quadratic Bernstein basis. For a common-phase test one failure in either list suffices. Subdivide otherwise; a midpoint passing every inequality witnesses feasibility. [The checker](../helpers/arcexact/check.py) covers both closed charts and requires strict negativity for exclusion. The longest subdivision depth for hybrids and intersections was 2; individual classifications went to 14. A separate [5- and 6-phase fit](../helpers/arcefive/RESULT.md) did not run and supplies no evidence.


### Full C: eliminate the gate search (finite input)

This is an exact decision test, not a proof of universal success. Fix the tie convention, including κ. Let W<180° be the common width cap; allow empty widths for now. Take a start s and tentative end u∈[s,s+2W]. Let Eᵢ be the long edges whose two endpoints have owner i. For h>0 set H(x,u)=h if the bearing lifted to [s,s+360°) lies in [s,u), and 0 otherwise. Put H=0 for h=0. Define

> Gᵢ(u) = min( {√r} ∪ {max(H(x,u),H(y,u)) : xy∈Eᵢ} ).

An owner gate vector 0<gᵢ≤√r clears the default classes on this proposed union exactly if gᵢ≤Gᵢ(u) for all i: at least one endpoint of every edge in Eᵢ must leave. Thus a zero Gᵢ is impossible for this and all shorter unions. Otherwise G is the best choice for clearing the two free intervals, since raising the gates removes eligible sites. A positive Gᵢ is at least the slab gate, by mixed safety. **The maximizing gate need not be mixed-safe.** In particular it can depend on only one endpoint of an edge. This is how the test differs from S.

Let P(u) be the end obtained by two greedy advances from s at gates G(u), each capped at W, with no restriction to the proposed union. At these gates each advance is nondecreasing in its start. Increasing u increases G componentwise, so P too is nondecreasing. An end u is feasible exactly when G is positive and u≤P(u): truncate the greedy union at u for the reverse direction, and for necessity raise the gates to G(u) while keeping the same union. Thus begin at u=s+2W; on each failure replace u by P(u), or reject s if some Gᵢ=0. Each step retains every feasible end below u and strictly decreases u. Repeating a gate vector after an update forces success, since then P is unchanged. The vectors can only decrease componentwise through the heights of the N sites and √r; each height belongs to one owner. This gives at most N+1 distinct positive vectors along the iteration (an equality with √r only reduces the count). A successful end is the largest possible one at s.

It suffices to try the distinct bearings of positive-height sites. If the start is in a gap, advance it to the next bearing without passing that bearing. This removes no positive-height sites; truncate the original intervals on the left, allowing the first or both to become empty. No diameter increases. If there are no such bearings all sites default. The [empty-width repair](../borsukarc4/ORACLE.md#repair-of-a-zero-width-greedy-seam) applies. For the strict-width rule use W=180°−ε with positive infinitesimal ε: on a finite input the tests involve comparing finitely many affine functions of ε, so lexicographic comparisons at 0⁺ agree with some sufficiently small positive ε. Conversely any actual solution has some positive width slack and survives for all smaller ε. Repeat for permitted tie choices. This replaces independent enumeration of three gate ranks per start with one descending chain.


For the common-gate subfamily replace all three entries by minᵢ Gᵢ(u) before computing P. The separate-gate test alone does not certify success with a common gate. The finite-subset bridge in [FINITE.md](FINITE.md) transfers a hypothetical uniform success theorem to a five-colouring, not necessarily a rule-C witness on the closure.

