# Open5: sharp regular nearest-contact threshold and explicit slices

Status: exact arguments below; fresh verdict requested. No numerical inputs. Rule family: maximize `σ⟨x,p_i⟩+b_i` with one sign `σ∈{±1}` and arbitrary offsets `b_i` (both may depend on `K`); break ties arbitrarily. Nearest contact is `σ=+1,b=0`. Closed cells are used for upper bounds. Scope: fixed contact directions up to common sign, not arbitrary rotations or Borsuk(4).

## Statement

Let `K` have diameter 1 in ℝ⁴, smallest ball of centre 0 and squared radius `r ∈ (1521/5000, r_B)`, `r_B = 3256431/8695552`, with five affinely independent contacts `P=(p_i)` having 0 in their convex hull's interior. Upper bounds do not require the absence of other contacts or shorter contact representations. Put `r_c = (37−3√65)/40 ≈ 0.3203307`.

1. For regular `P`, the exact diameter of each closed nearest-contact cell in `Ω(P) = B̄(0,√r) ∩ ⋂_j B̄(p_j,1)` has square
   `D(r)² = (10/3) min(r, u_c(r))`, where `√u_c(r) = (√(4−5r/2)−√(3r/2))/2`. In particular `D(r)<1` iff `r>r_c`. This gives a uniform bound `D(s)<1` on `[s,r_B)` for every `s>r_c`.
2. With regular contacts the **whole signed-offset family** has exact minimax part diameter `min(1,D(r))`: for each `r` one admissible compact set forces this diameter for every sign, offset and tie-breaking. Hence no uniform subunit margin up to the threshold from above either. For each `r<r_c` the obstruction persists on an open neighbourhood of regular admissible contact tuples. For nearest contact alone below `r_c`, a strict seven-point witness has an explicit stability tolerance.
3. For arbitrary admissible `P`, let `κ = max_{i<j} |‖p_i−p_j‖²−5r/2|`. If `r>r_c` and `κ ≤ 5r/16`, nearest-contact parts have diameters at most `(1+22κ)D(r)`. In particular `r ∈ [1/3,r_B)` and `κ ≤ 1/2000` gives diameter **< 99/100** uniformly.
4. A **nonconvex lens-neighbourhood repair** splits every compact admissible `K` with regular contacts at `r_c`. There exist `r_-∈(1521/5000,r_c)`, `κ_*>0` and `T_*<1` such that every admissible `K` with `r∈[r_-,r_B)`, `κ≤κ_*` has a 5-cover with parts of diameter ≤`T_*`. This crosses the exact signed-offset barrier. The constants in this extension are existential; all upper arguments work for compact sets and restrict to bounded sets by closure.

## Exact diameter

Work in `H = 𝟙^⊥ ⊂ ℝ⁵`, put `c = 𝟙/5`, `a = √(5r/4)`, `p_i = a(e_i−c)`. Then `‖p_i‖² = r`, `⟨x,p_j⟩ = a x_j` and `‖p_i−p_j‖² = 5r/2`. Cell 0 is `x_0 ≥ x_j` for every `j`; symmetry handles the others. For `x,y` in the closed cell in `Ω`, put `q = ‖x‖²`, `t = ‖y‖²`, `u = (q+t)/2`.

**Cone bound.** Write `x = −Π z`, `y = −Π w` where `Π` projects onto `H` and `z_j = x_0−x_j`, `w_j = y_0−y_j`. Here `z,w ≥ 0` and `z_0=w_0=0`. Thus
`‖Π(z−w)‖² ≤ ‖z−w‖² ≤ ‖z+w‖² ≤ 5‖Π(z+w)‖²`,
where the last step is Cauchy–Schwarz on four coordinates. The parallelogram law gives `‖x−y‖² ≤ (5/3)(q+t) = (10/3)u`.

**Contact cap bound.** Each coordinate of `x` is ≥ `−b_x` where `b_x = (1−r−q)/(2a)>0`; similarly `b_y = (1−r−t)/(2a)>0`. Indeed this is exactly the unit-ball constraint about each `p_j`. Write `X = x+b_x𝟙`, `Y = y+b_y𝟙`. They are nonnegative, largest at 0. Thus `5b_x X_0 ≥ ‖X‖² = q+5b_x²`, likewise for `Y_0`, and `⟨x,y⟩ = ⟨X,Y⟩−5b_xb_y ≥ X_0Y_0−5b_xb_y`. Consequently

`‖x−y‖² ≤ q+t+8b_xb_y − (2/5)(q b_y/b_x+t b_x/b_y) − 2qt/(25b_xb_y)`.

The ratio sum is ≥ `q+t`: if `q≥t` then `b_y/b_x=z≥1` and the excess is `(z−1)(q−t/z)≥0`; otherwise swap `x,y`. Put `v = (q−t)/2`, `C = 1/(5r)`, `B = (1−r−u)/(2a)`. Then `b_xb_y = B²−Cv²` and `qt=u²−v²≥0`. Replacing the last term's denominator by `25B²` and expanding gives

`‖x−y‖² ≤ L_r(u) + [2/(25B²)−8C]v²`, where `L_r(u) = (6/5)u+8B²−2u²/(25B²)`.

Since `r ≤ 3/8`, `100 C B² ≥ 4(1−2r)²/r² ≥ 1`, so the correction is nonpositive. On `0≤u≤r`, `(6/5)u+8B²` decreases (derivative `(6−16(1−r−u)/r)/5<0`), and `u²/B²` increases. Hence `L_r` decreases there.

The positive root `u_c` solves `B(u_c)² = 3u_c/10` with `u_c<1−r`, i.e. `u_c+√(3ru_c/2)=1−r`. If `u_c≥r`, the cone bound gives `D²≤10r/3`. If `u_c<r`, then `L_r(u_c)=(10/3)u_c`: use the cone bound for `u≤u_c` and the decreasing cap bound for `u≥u_c`. Both cases attain the bound: put `x_*=(2,2,2,−3,−3)/10`, `y_*=(2,−3,−3,2,2)/10` and take `x=k x_*`, `y=k y_*` with `k=√((10/3)min(r,u_c))`. They lie in cell 0, have squared norms `3k²/10≤r`, worst squared contact distance `r+3k²/10+3ak/5≤1`, and mutual distance `k`.

In the band `r>3/10`, so `D<1` iff `u_c<3/10`, i.e. `r+(3/5)a>7/10`. Equality gives the smaller root of `r²−(37/20)r+49/100=0`; the sign follows by monotonicity of `r+(3/5)a`. For `r>r_c` the active bound is `u_c`, decreasing in `r` by the root equation. Each cell restricts to a part of `K⊆Ω(P)` (break ties by any fixed label if desired).

## Admissible signed-offset minimax witness

Indices are mod 5. For a low pair `A` (a two-subset) put `x_A=𝟙/5−𝟙_A/2`. Let `k=min(1,D(r))`. Use `+k x_A` for the five cycle sides `A={j,j+1}` and `−k x_A` for the five diagonals `A={j,j+2}`. The ten points have squared norms `3k²/10<r`. Worst squared contact distance in the positive group is `r+3k²/10+3ak/5≤1`; the negative group replaces `3ak/5` by `2ak/5`. Within one group squared distance is `k²(1−|A∩B|/2)`; across groups it is `k²(1/5+|A∩B|/2)≤7k²/10` because the index sets differ. Contact–contact squared distances are `5r/2<1`.

Take the convex hull of these points and the five contacts. Its diameter is 1: for `k=1` a disjoint pair in a group attains 1, and for `k=D(r)<1` the active cap `3k²/10=u_c(r)` gives a positive generator at distance 1 from either contact in its low pair. Distances in a convex hull are bounded by the maximum between generators. Only the five contacts are on its sphere by strict convexity of squared norm. Their centroid identity `Σ_j ‖p_j−z‖²/5 = r+‖z‖²` gives the unique smallest ball, and affine independence forces five positive weights in its unique contact representation. Their facet distance is `√r/4`.

For any offsets choose an index `i` with largest `b_i`. In the positive group take disjoint `A={i+1,i+2}`, `B={i+3,i+4}`; in the negative group use `A={i+1,i+3}`, `B={i+2,i+4}`. In either sign, the open segment between the two corresponding signed generators strictly prefers `i` in its **unweighted signed** scores: each endpoint's top labels are the complement of its low pair, and those complements intersect exactly at `i`. Thus the open segment still strictly prefers `i` after the offsets and has diameter `k`. This works for every sign and offsets chosen after seeing `K`. The matching upper bound comes from nearest contact and `diam K=1`. For finite witnesses against any bound `T<k`, include two opposing interior points of each indicated segment with distance `>T`, as well as the generators. No finite unit obstruction for every offset/tie-breaking is claimed. At regular `P`, any regular frame invariant under symmetries of the unordered contacts is signed: its five vertices form coordinate-permutation orbits in `H`, and a nonzero vector with orbit size ≤5 has coordinate multiplicities `(4,1)`.

The witness itself splits by another rule: color `p_j` by `j`, positive generator for `{j,j+1}` by `j+2`, negative for `{j,j+2}` by `j+1`. This is proper on all unit generator pairs, since the only possible contact–generator unit pairs are positive generators and their low contacts. For each color take the compact image of convex combinations with weight ≥`1/5` on that color. These cover; any unit pair in the hull consists of extreme points by strict convexity of squared norm, and an extreme generator lies in only its own color image. Each image has diameter <1.

**Open shape stability (strictly below `r_c`).** Align the nearby admissible `P` with the regular tuple in `H`, and let `A_P:H→H` send `v` to `Σ_j v_j p_j`. It is invertible near the regular tuple where `A_P=aI`. For `L=a(A_P*)⁻¹`, `⟨Lx,p_i−p_j⟩=a(x_i−x_j)`. Replace each signed generator by `σ t_A Lx_A`, where `σ` is its group's sign and `t_A` is positive near 1. Signed scores then have exactly the old top labels. In each group, the five disjointness edges form a 5-cycle (cyclic indexing, neighbours at steps ±2 for sides and ±1 for diagonals). Impose squared length 1 on these ten edges. At the regular tuple and `t_A=1`, the Jacobian in the ten radial factors is block diagonal; each edge row within one cycle is `dt_A+dt_B` because `‖x_A‖²=3/10`, `⟨x_A,x_B⟩=−1/5`. Its kernel is zero by alternating around an odd cycle. By the implicit function theorem the lengths are exactly 1 for positive factors depending continuously on `P` near the regular tuple. All other generator–generator and generator–contact distances are strictly <1 at the reference tuple (uses `r<r_c`); norms of generators are strictly below `√r`. These strict inequalities persist after shrinking the neighbourhood. The convex hull has only the prescribed contacts on the sphere and minimal support five (positive barycentric weights give `Σλ_j‖p_j−z‖²=r+‖z‖²`; affine independence gives uniqueness). The same open-edge argument applies. This neighbourhood can be taken uniformly on any closed radius interval contained in `(1521/5000,r_c)` by compactness and the parameter-dependent IFT; no bound at `r_c` is asserted. Depth stays non-degenerate: aligned vertex error `ε` reduces every support function of the contact hull by at most `ε`, so depth ≥ `√r/4−ε`.

**Explicit seven-point nearest-contact variant.** For `1521/5000<r<r_c`, set `m = min(r−3/10, 7/10−r−3a/5)>0`; then `m<1/25`, `a<7/10`. Shift `x_*,y_*` by `m(e_0−c)`. Their distance stays 1. Squared norms rise by `(2/5)m+(4/5)m²<m`; all squared contact distances rise by at most `(2/5+2a/5)m+(4/5)m²<(3/4)m`. Thus the shifted points are inside the ball and have squared contact distances ≤ `1−m/4`. Their score gaps in cell 0 are ≥ `a m`. If admissible contacts move by `ε≤m/16`, squared cross distances rise by at most `2ε+ε²<m/4`, and score gaps decrease by at most `2√r ε<a m`. Hence the five contacts plus this strict same-cell unit pair remain admissible.

## Uniform shape perturbation above the threshold

Suppose an ideal regular tuple `q_j` in the same space of radius `R=√r` satisfies `max_j ‖p_j−q_j‖≤ε`. In actual cell `i`, `⟨x,q_i−q_j⟩≥−2Rε` for `j≠i`, and `⟨q_i,q_i−q_j⟩=a²`. Let `b=2Rε/a²`, `g=ε/(1−R)`, `α=1/(1+b+g)`. Then `z=α(x+b q_i)` belongs to the ideal cone. It also lies in the ideal outer body: it is a convex combination of `x,q_i,0` (coefficients `α,α b,α g`), hence `‖z‖≤R`, and

`‖z−q_j‖ ≤ α(1+ε)+α b·1+α g R = 1`.

Distances are scaled exactly by `α`, so each actual cell in `Ω(P)` has diameter ≤ `(1+(8/(5R)+1/(1−R))ε)D(r)`. On `r_c<r<r_B` we have `14/25<R<31/50`, so the coefficient of `ε` is < `20/7+50/19<11/2`.

For the edge-only criterion let `G=(⟨p_i,p_j⟩)` and `E=G−a²Π`. The diagonal is zero and `|E_ij|≤κ/2` off diagonal, so the symmetric matrix has operator norm ≤ `2κ` (maximum absolute row sum). Let `A:H→ℝ⁴` send `v` to `Σ v_j p_j`, and let `p̄=Σ p_j/5`. Since `A* A = (ΠGΠ)|_H`, singular values of `A` lie in `[s,√(a²+2κ)]`, `s=√(a²−2κ)`. For `κ≤a²/4` we have `s>0`. Polar decomposition `A=U S` gives an isometry `U:H→ℝ⁴` with `‖S−aI‖≤2κ/(a+s)`. Also `A* p̄=ΠE c`, so `‖p̄‖≤2κ/(√5 s)`. The ideal tuple `q_i=U a(e_i−c)` satisfies

`‖p_i−q_i‖ ≤ ‖p̄‖ + ‖S−aI‖√(4/5) ≤ (2κ/√5)(1/s+2/(a+s)) ≤ 4κ`.

For the last inequality use `s≥(2/3)a`, `a≥5/8`, `√5>11/5`, so the coefficient is < `(16/11)(3/2+6/5)<4` (equality at `κ=0` is harmless). Thus `ε≤4κ` yields the factor `1+22κ`. Finally `D(1/3)²=(55−5√57)/18 < (979/1000)²` (use `√57>75498/10000`); hence at `κ≤1/2000` the bound is at most `(1011/1000)(979/1000)<99/100`.

## Lens-neighbourhood repair: cross the sharp cutoff

**Equality.** At `r=r_c`, a unit pair in closed cell `i` needs `u=3/10` by the strict cone/cap bounds on its two sides. Equality in the cone chain forces the four deficits `z+w` to be constant outside `i`, `z_j w_j=0` for each `j`, and `Σ(z−w)=0`. The nonzero deficits therefore have equal magnitude, on complementary two-subsets of the four labels other than `i`. With unit separation the pair is exactly `w_S,w_T`, where `w_S=x_{Sᶜ}` for a top triple `S`, `S∩T={i}` and `T={i}∪Sᶜ`. In particular each `w_S` has a unique unit partner in each cell whose label is in `S`.

**Linear gap to the partner.** By permutations use `i=0`, `S={0,1,2}`, `T={0,3,4}`, and write `d=w_T−w_S`. At `w_T` the outward normals of two active contact balls and two active cone inequalities are `n_1=w_T−p_1`, `n_2=w_T−p_2`, `n_3=e_3−e_0`, `n_4=e_4−e_0`. They span `H`: orthogonality to the last two makes coordinates `0,3,4` equal, and to `n_1−n_2` makes `1,2` equal; orthogonality to `n_1+n_2` equates the two groups. In coordinates,

`d=μ(n_1+n_2)+(n_3+n_4)/6`, with `μ=5/[6(1+a)]>1/2` since `a<2/3`.

For `z` in the closed cell put `v=z−w_T`. All `⟨n_j,v⟩≤0`, and the first two are ≤`−‖v‖²/2` by the unit-ball constraints. Thus `⟨d,v⟩≤−μ‖v‖²` and also `⟨d,v⟩≤−γ_0‖v‖` for some `γ_0>0` (the normals span, so `Σ|⟨n_j,v⟩|` has positive minimum on the unit sphere, and the coefficients of `d` are positive). Taking the convex combination with weights `1/(2μ)` on the quadratic bound and `1−1/(2μ)` on the linear one gives

`‖z−w_S‖²=1+2⟨d,v⟩+‖v‖² ≤ 1−γ‖v‖`

for `γ=2(1−1/(2μ))γ_0>0`. Use one `γ≤1/2` for all labels by permutation symmetry.

**Repair rule** (transfer of `simplex8/proof.md` §3). For each top triple `S`, let `f(S)` be the smallest cyclic run-end (a label `j∈S` with `j+1∉S`). If `S∩T={i}` and `f(S)=i`, then `i+1∈T` so `f(T)≠i`. Use only lens points `w_S∈K` for the following reassignment. Choose one `h>0` smaller than `(1−1/√2)/2`, `γ/2`, and all positive values `1−√(1−γ dist(w_T,K))` for included `w_S` and absent partner `w_T`, where the partner cell is `j=f(S)`. These values exist for absent partners since `K` is compact, and `dist(w_T,K)≤1` since `w_S∈K`. From each closed cell trace `K∩C_i`, remove the open `h`-balls about included `w_S` with `i∈S`, `f(S)≠i`. Add the closed `h`-ball trace on `K` about each included `w_S` to part `f(S)`. The result is a closed cover.

- Two retained points in one part cannot be a unit pair: the equality classification and run-end property remove at least one endpoint.
- Two added points in one part have distance ≤`1/√2+2h<1`: their centres coincide or their top triples intersect in at least two labels by the run-end property.
- For an added `y` near `w_S` and a retained `z` in part `j=f(S)`, let `w_T` be that partner. If absent, `‖y−z‖≤h+√(1−γ dist(w_T,K))<1`. If included, `‖v‖=‖z−w_T‖≥h` (its open patch removed). With `u'=y−w_S`, expand `‖y−z‖² = ‖y−w_T‖²+‖z−w_S‖²−1−2⟨u',v⟩ ≤ 1−(γ−2h)‖v‖<1`, using `y,w_T∈K`.

Thus all compact parts have diameter <1. This repairs strict cell interiors near the lens points; simply changing tie-breaking does not suffice.

**Uniform margin and perturbation.** If no uniform neighbourhood and margin exist, take compact `K_n` with `|r_n−r_c|,κ_n→0` and no 5-cover of diameter bound `1−1/n`. By the polar bound above (valid when `r_n≥5/16` and `κ_n≤5r_n/16`), align their contacts with regular templates, which converge to the regular tuple at `r_c`. Blaschke compactness in the fixed closed ball of radius `√(3/8)` gives a Hausdorff subsequence converging to a compact `K` with diameter 1, containing the limiting contacts and inside their circumball. The repair gives this `K` five compact parts of maximum diameter `T<1`; their closed neighbourhoods of radius `d_H(K_n,K)` cover `K_n` with maximum diameter ≤`T+2d_H(K_n,K)<1−1/n` eventually. Contradiction. Hence some `δ>0`, `T<1` work for `|r−r_c|,κ≤δ` (shrink `δ` within the band). Take `r_-=r_c−δ/2` and `s=r_c+δ/2`. For `[s,r_B)` use the explicit bound with `κ_*≤min(δ,5s/16,(1−D(s))/(44D(s)))`; maximum diameter ≤`max(T,(1+D(s))/2)<1` over `[r_-,r_B)`. A bounded admissible set is handled by closing it, applying a cover and restricting.

## Review / integration

Check cap balancing and sharpness, signed cycles/IFT, gap normals, mixed repair and Hausdorff transfer. `low5/NOTE.md` §2 already has the Petersen closed-power-cell obstruction with the same cutoff. New: exact regular minimax for signed offsets, stability on both sides, and repair across its sharp barrier. The note removes the explicit nearest-contact slice plus a uniform near-regular slice reaching below `r_c`; their complement stays for other rules or existing certificates. No claim for the full band or free rotations.
