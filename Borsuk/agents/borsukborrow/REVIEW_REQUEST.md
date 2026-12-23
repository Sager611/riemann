# Q10 fails at the sharp old squared bound 3/4

**Review requested.** For every old squared bound `0≤B<3/4`, a uniform joint cutoff below 3 exists for arbitrary compatible exterior sites in the unit ball. At `B=3/4`, a 15-site compact counterexample has an old three-cover but no fresh four-cover even **without** reserve coupling. A 17-site rigid ℝ⁵ extension with two tilted typed points has old bound 9/4, three untyped borrowers, and individually compatible but jointly incompatible mirrors. No row, new phase, reserve or reflection choice is pinned. This disproves Q10, not the six-part Borsuk conjecture.

## 1. Sharp counterexample: nine typed sites and three borrowers

Use orthogonal planes. The first contains unit equilateral contacts `a₀,a₁,a₂` centered at 0. The second contains unit equilateral `u₀,u₁,u₂`, in cyclic order, and write `mᵣ=(√3/2)uᵣ`. Put
$$
x_{ri}=-a_i/2+m_r,\qquad
z_r=-u_r/\sqrt3+\sqrt{2/3}\,J u_r\quad(r,i\in\mathbb Z/3).
$$
where J rotates the second plane by +90°. All points are unit. Borrowers `zᵣ` are untyped since their three contact squares are 2. A grid point is at square 3 from its own contact and 3/2 from the others. Grid-to-grid square is `(9/4)[r≠s]+(3/4)[i≠j]`. Borrower squares are 3 between distinct borrowers. To the three grid rows `r,r+1,r−1`, borrower `zᵣ` has squared distances respectively `3,(3−√6)/2,(3+√6)/2`, independent of the column. This follows from the three dot products of `zᵣ` with `mᵣ,mᵣ₊₁,mᵣ₋₁`: `−1/2,(1+√6)/4,(1−√6)/4`. Hence every pair is compatible; contacts alone force enclosing radius 1 and diameter √3.

**Old feasibility, first.** Take grid rows as old classes, with `zᵣ` in row `r+1`. Their squared diameters are exactly 3/4, since `(3−√6)/2<3/4`. This is a separate feasibility witness, not a pin.

**All joint choices fail.** An independent set of grid vertices lies in a row or column: two distinct vertices have square 3 iff both indices differ. A three-cover therefore uses three full parallel lines (one full row and one full column cannot be disjoint). Columns cannot extend to an old cover because each borrower meets all three old marks in its target row. Thus every joint candidate uses the three rows, with arbitrary permutation of their marks. Pick its reserve row. The two other typed rows must use all three ordinary labels each: if one repeats k, the other cannot use k anywhere, so it uses and repeats one of the remaining two, say l. The first row cannot use l. The type-k spot in the first and type-l spot in the second are then both forced to the third label, an exact hit because k≠l. Consequently each borrower targeting an ordinary row sees all three ordinary labels and must go to Q. These two borrowers are adjacent. This exhausts every old choice, every reserve and every fresh assignment.

**Even plain four fails.** A colour on the grid is confined to a line, misses its own contact column if ordinary, and misses the target row of its borrower if used on the borrower triangle. If all three ordinary colours occur on borrowers, each has capacity two, so Q must fill a line of three. Relabel so borrower r has colour r and Q fills row 0 (transpose for the column case). Then colours 1 and 2 must fill columns 0,2 in row 2 and columns 0,1 in row 1, leaving the hit `(1,2),(2,1)` in colour 0.

Otherwise reorder rows so borrowers use Q,0,1 respectively, leaving colour 2 unused by borrowers. Colours 0 and 1 have capacity two; Q and 2 have capacity three, so one of the latter must fill a line. If Q fills row 1 (row 2 symmetric), `(2,0)` must be 2 and `(2,2)` must be 0. Then `(0,1)` cannot be 0 (crosses `(2,2)`), 1 (column), Q (borrower) or 2 (crosses `(2,0)`). If colour 2 fills column 0 (column 1 symmetric with rows 1/2 swapped), `(0,1)` is forced to 0 and `(1,1)` to Q; then `(2,2)` cannot be 1 (borrower), 2 (confined to column 0), 0 (crosses `(0,1)`) or Q (crosses `(1,1)`). These are exhaustive. A plain five-cover is also checked, so neither example refutes Borsuk's conjecture.

## 2. Asymmetric mixed-defect extension in ℝ⁵

Take a unit `e` perpendicular to both planes. In contact basis `(a₀,a₁)`, append
$$
x=(-3/4,-1/2)+m_0/4+\sqrt{33}\,e/8,\qquad
y=(-1/3,-2/3)+m_1/3-\sqrt{21}\,e/6.
$$
They are unit; x, y delete only contacts 0, 1. Put x in old row 0 and y in old row 1; the largest additional same-old squares are 9/4 and 2. The checker verifies every pair, also after adding **either** mate `x*=−a₀−x` or `y*=−a₁−y` separately. The four comparison squares `d²(x,y),d²(x*,y),d²(x,y*),d²(x*,y*)` are
$$
25/16+\sqrt{77}/8,\quad 39/16-\sqrt{77}/8,\quad
35/16-\sqrt{77}/8,\quad 45/16+\sqrt{77}/8.
$$
Only the last exceeds 3. Thus the actual scene is compatible, not its simultaneous reflected completion. For a direct bound against the core, write the added site's center fraction `α=(1−t)/2` with tilt modulus t. A different-type grid contact-plane dot is at least `−1/8−3t/8`; the worst center dot of the site **or its mate** is `−3α/4`, so the sum is ≥−1/2. Same-type plane dot 1/4 is larger. Borrower dots are bounded below by `−α√3/2>−1/2`. Contact squares are `3,3(1−t)/2,3(1+t)/2`. Within the site's own original row the minimum different-type dot is `−1/8−3t/8+3α/4`, giving square at most `3(1+t)/2`; squares to its same-type entry or that row's borrower are smaller than 9/4.

Asymmetry: relative to the distinguished contacts, x and y have unique sorted distance profiles `(3/4,9/4,3)` and `(1,2,3)`. Both sites are fixed by any symmetry preserving the contact set; x's distinct distances fix the contact labels. Their center components distinguish rows 0 and 1 respectively, so all grid sites are fixed, and each borrower is fixed by its target row. The points affinely span ℝ⁵. The unpinned obstruction survives restriction to the 15-site core; the two added tilted points are not needed for UNSAT.

## 3. Uniform transfer below 3/4, arbitrary sites

Let `P` be one old cell of squared diameter ≤ B. Put `δ=1−2√(B/3)>0`. If all three contacts have some `xᵢ∈P` at square > `3−δ`, then
$$
-\sum_i\langle x_i,a_i\rangle>\tfrac32(1-\delta)=\sqrt{3B}.
$$
But subtracting the mean of the three x's does not change the sum since `∑aᵢ=0`. Cauchy–Schwarz and `3∑‖xᵢ−mean‖²=∑ᵢ<ⱼ‖xᵢ−xⱼ‖²≤3B` give the opposite bound. Thus some contact i is uniformly safe across P at square ≤ `3−δ`. An empty P is safe for every contact.

More generally, for any old B<3, **one** old cell with such a safe contact and any gap `0<δ≤1` suffices. Keep the old cover, using P and a second cell R as ordinary and the third as reserve. Give P label `Aᵢ`. Set `e₀=δ²/96`. In R give each point one of the other two contact labels whenever safe at square `3−e₀`; if neither is safe, give it `Aᵢ`. For this fallback, `∑ⱼ d²(y,aⱼ)=3(1+‖y‖²)≤6` gives `d²(y,aᵢ)<2e₀`. For x∈P and such y, the triangle inequality bounds their square by
$$
(\sqrt{3-\delta}+\sqrt{2e_0})^2
\le 3-\delta+2e_0+\delta/2\le 3-e_0 .
$$
All other same-label exterior pairs are within one old cell; every same-label contact pair obeys the cutoff by construction. Thus `max(B,3−e₀)<3` is uniform, with no pairing, type or finiteness assumptions. The lower/upper boundary for an unrestricted implication depending only on B is exactly 3/4.

## 4. Compact passage and replay

Both obstructions are finite, hence compact. Moreover contract only the exterior toward 0 by `λ↑1`, fixing the contacts. All exterior–exterior and exterior–contact squares become strictly below 3 by convexity; the same old witness remains below the **fixed** B. Any candidate joint assignment pulled back to the original sites must fail on an original distance √3, so its contracted cutoff in diameter is ≥ `√3−2(1−λ)` (and tends to √3). For each λ<1 a strict assignment exists by keeping the old cover and assigning any ordinary labels; the contacts are in three distinct cells. This gives actual fixed-B thresholds approaching 3 without relying on graph compactness or separating marginal covers.

[obstruction.py](obstruction.py) independently audits all squared distances using rational radical enclosures, checks the old assignment and solves old feasibility separately, then exhausts all joint row choices and checks plain four/five. Removing any one actual borrower from the core makes joint four SAT. [Obstruction.lean](Obstruction.lean) checks the finite unpinned grid four-colour obstruction and scalar fallback bounds; the Euclidean realization is the exact calculation above and in the checker. See [QA.md](QA.md). The earlier two-port review correction is separate: [REVIEW_REQUEST_HOLD.md](REVIEW_REQUEST_HOLD.md).
