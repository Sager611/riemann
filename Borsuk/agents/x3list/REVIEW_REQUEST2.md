# Wave 3b: loan paths and a shared-axis barrier

**Review requested.** For any fixed fans on the closed row, some choice of halves limits directed loan paths to length two. This does not remove pins. At the equilateral endpoint, 101 exact points defeat **every shared half-open sector axis, even with independent sector labellings**; independent axes and actual loans succeed. The fully adaptive rule, PLE and Open3 remain open.

## 1. Fixed fans: reachability, not a cycle search (proof)

Use `REVIEW_REQUEST.md` §5. Fix the fans and halves, with independent reserves. For active vertex x of owner i, call colour i+1 **plus**, i−1 **minus** (mod 3). Its owner is blocked by an inactive same-owner neighbour. Prune against actual lists and all inactive contacts as in §5. An empty domain fails immediately. The singleton domains form plus pins P and minus pins M.

A far active pair of owners i,i−1 can share only colour i+1, which is plus at i and minus at i−1. Direct the edge i→i−1. Its clause is exactly “plus at tail implies plus at head.” In a satisfying assignment every vertex reachable from P must be plus. Conversely make precisely the vertices reachable from P plus, and the rest minus. All arcs and pins hold if the closure misses M. Thus, after the empty-domain check, failure is **a directed path from P to M**, allowing length zero; cycles without conflicting pins are harmless. `loans.py:loan_signs` computes this closure.

## 2. Some halves make every directed path short (whole-row proof)

Let the contact sectors be [αᵢ,αᵢ+120°). Some closed arc [t,t+120°] meets an endpoint of each of the three sectors. Indeed the forbidden starts for sector i form one **open** arc (αᵢ+120°,αᵢ+240°), of length 120°. Three such arcs cannot cover the circle: a positive-length overlap reduces the total covered measure below 360°, while disjoint nonempty open arcs cannot cover a connected circle. Choose in each sector the half adjacent to a hit endpoint.

Write δ=1.1°. By reviewed `xcross/REVIEW_REQUEST3.md` §1 every same-closed-owner far pair has b-angle >118.9°. If it is within a contact sector its endpoints are within δ of the opposite endpoints of that sector. Thus all selected actives are in one arc of length D=120°+2δ=122.2°, and the actives of any one owner lie in a δ-sliver. The same review gives |u|<8/25 at every active vertex: its activating edge has angle <120°. Two actives at b-angle ≤90° have squared distance ≤2/3+2(8/25)²<T². In the common unwrapped arc [0,D], any active edge joins [0,D−90°) to (90°,D]. The bands are separated by 180°−D=57.8°>δ, so no owner with active edges occurs in both bands. Therefore the active edges use a bipartite graph on the three **owner labels**, missing at least one owner pair. Three consecutive directed plus steps i→i−1 would use all three pairs. No such path exists for the selected halves.

If at most two owners can be active, their selected endpoints can instead be within 60°: the three differences of two pairs of endpoints, modulo 360°, are d,d±120°. Then all active b-angles across those owners are ≤62.2° and there are no active edges. Neither argument controls the pruned domains. Both use the inclusive radius bounds and closed-owner edge estimates; the packing uses closed arcs and the fan uses the stated half-open convention. No generic-position assumption on b bearings or owner ties.

## 3. Shortest nonempty-domain obstruction for fixed halves (exact)

At r=1/3 use the equilateral frame and 10⁸ denominator of `REVIEW_REQUEST.md` §4. Add `phase_pilot.py:FOUR` to the contacts. Checker verifies strict owners (0,1,0,1), five colours at all four patch points (X,Y,U,V), and far edges XY,XU,XV,YU,YV only. For owner 0 start the C sector at b_U; X is near its other end. For owner 1 start C at b_Y; V is near its other end. These partitions and the chosen active masks also occur in the exact event enumeration. Choose the halves activating X and Y. U,V are inactive, using 0,1 respectively. Both active domains are exactly {2}; Y is a plus pin, X a minus pin, with the single arc Y→X. Flipping both halves activates U,V instead, with no active edge or empty domain. Deleting just XY in the graph also repairs the original halves. This witnesses the path test at length one but does not defeat adaptive halves.

## 4. No shared axis, even after independent labelling (exact)

Use the same equilateral endpoint. Put t in {j/20: 0≤j≤20} ∪ {4141/10000,4143/10000}, s=2t/(1+t²), c=(1−t²)/(1+t²). For (a,b)=(c,0) or (0,c), take the coordinate row (a−s,b−s,a+s,b+s), multiply by 70,710,600 and floor each coordinate. Use the two simultaneous 120° turns too, deduplicate and sort. This gives 132 patch points with the three contacts as exterior. The checker validates the integer Gram distances, minimal ball via contacts, cutoff, strict owners and actual lists. Starting with all 132, try deleting each in sorted order; retain the deletion iff the shared-axis reserve test is still UNSAT. The remaining 98 patch points plus contacts give the stated witness. Each single **patch** deletion permits shared-axis reserves; independent axes give a proper actual-list loan colouring of all 98. Not claimed cardinality-minimal. The third-leg and radius-1/2 lens augmentations also admit independent axes (`phase_pilot.py`, `lens_pilot.py`); no inference from those controls to the row.

**Exhaustion.** In the equilateral b basis turn clockwise by 60° via (a,b)↦(b,b−a). Reduce each bearing to a>b≥0; sort the reduced rays by integer determinants. As the start increases, each crossed ray moves to the preceding cell of the 60° partition. All simultaneous events move together: at equality in [start,start+60°) the pre-crossing assignment still holds. Crossing all events only shifts the six labels. In `loans.py:common_axis` both parities of merging adjacent cells are tested. For each common axis each owner independently chooses one contact sector and either reserve order. Drop local reserve clashes, then test all pairwise compatible triples of patterns by bitsets. No loan decision can create an independent shared reserve pair if this test fails. An independent replay tests the three 120° wedges directly at each b-ray by two determinant signs, then all 6³ labellings (every constant angular bin ends at an event taking its pre-crossing value). It confirms UNSAT and a one-patch-deletion control. The barrier uses a **common counterclockwise half-open convention**; it does not enumerate arbitrary per-point closed-sector assignments at an axis boundary. For independent axes `search` runs the event sweep separately on each owner and checks returned colours against all edges and actual lists.

## Residual and replay

Find a triangle in the tripartite compatibility graph of owner patterns (vertices: own reserve sectors independent; edges: both cross reserve joins independent) with some choice of halves having nonempty domains and no opposing pin path. A sufficient sharper target: find such a triangle and a packed choice from §2 with no empty domain and no opposing pin path of length at most two. The converse for packed choices is **not** proved. §3 rules out testing only domain nonemptiness; §4 rules out reducing reserve selection to one shared axis. Reopen with a rotation-selection principle controlling both reserves and pins, or a geometric obstruction to the full independent-axis search.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
for f in phase_pilot lens_pilot; do
  bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -B -O "Borsuk/agents/x3list/$f.py" || exit
done
```

Both exact barriers are finite and already compact. A uniform finite success proof at T would give class diameters ≤T<1 by adjoining contacts and using colouring compactness with globally frozen exterior tie choices. The bridge is conditional; no row closure asserted.
