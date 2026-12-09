# Open5: width obstruction to translated virtual contacts

Exact arguments; fresh review requested. No Lean claim. Here `r` is squared radius and `r_c=(37−3√65)/40`.

**Results.** On the deep five-contact box of xmid5, no translated regular simplex of radius even `1/2` fits in the contact hull, in any orientation. Every smaller inscribed template satisfying the inherited apex budget also fails if the proof retains only its virtual contact balls and the original circumball. On `31/100≤r≤33/100`, every polar-aligned rule whose apex is fixed from the contact configuration fails on some actual seven-point set, at every scale. The same actual obstruction allows even set-dependent apices through `r_c` (one finite witness per subunit margin). No claim against general rotations using the actual contact constraints.

## Setup

Work in `H=𝟙⊥⊂ℝ⁵`, `c=𝟙/5`, `u_j=e_j−c`. Put `e=u_0/√(4/5)`, `d=(0,1,1,−1,−1)/2`, `s=(0,1,−1,0,0)/√2`, `w=(0,0,0,1,−1)/√2`. The orthonormal coordinates of the deep box are

`p_0=Re`, `p_1,p_2=−Ae+Bd±Cs`, `p_3,p_4=−Ae−Bd±Cw`, where `R=√r`, `C²=r−A²−B²`, `r∈[31/100,7/20]`, `A∈[99/400,1/4]`, `B∈[1/5,41/200]`.

Here `0<C<1/2`; contact distances squared are `2r+2RA`, `4C²`, `2r+2B²−2A²`, all `<1` as `R<3/5`. The affine frame map `v↦Σ v_j p_j` on H is diagonal positive in `(e,d,s,w)` with entries `√(4/5)(R+A),2B,√2C,√2C`; hence its polar alignment is the identity. The weights `A/(R+A)` and `R/(4(R+A))` on each of the other four are positive and sum to one. These are the reviewed deep configurations in [xmid5 §C](../xmid5/REVIEW_REQUEST2.md); the cross-group squared edge differs from `5r/2` by `r/2+2A²−2B²>19/100`.

Results 1, 2 and the seven-point part of 3 also allow admissible radii-preserving perturbations `‖p'_j−p_j‖≤ε=1/10000`, measured in the perturbed tuple's own polar alignment (affine independence, positive weights and contact distances `≤1` assumed). Otherwise `p'_j=p_j` and `ε=0`. Write `L=conv{p'_j}`.

## 1. Exact dual: no large template fits

A candidate has vertices `z+bQu_j`, with `b>0`, `Q` orthogonal on H, circumradius `V=√(4/5)b`. All of `L` lies in `|d·x|≤B_*:=B+ε`.

- **Fixed polar frame (`Q=I`).** Vertices 1 and 3 force `d·z+b/2≤B_*`, `−d·z+b/2≤B_*`. Add `−b≤−1/2` (necessary for `V≥1/2`). Multipliers `(1,1,1)` give `0≤2B_*−1/2<0`: rational Farkas certificate, independent of any apex budget.
- **Every frame.** Write `t_j=d·(z+bQu_j)`. Then `Σ(t_j−t̄)²=b²` since `Qᵀd` is a unit vector in H with coordinates `(Qᵀd)·u_j`. On `[-B_*,B_*]^5`, `Σ(t_j−t̄)²` is convex separately in each coordinate, so its maximum is at a corner. There `Σ t_j²=5B_*²` and `|Σ t_j|≥B_*` (five signs), giving `b²≤24B_*²/5` and `V²≤96B_*²/25`. In the exact box this gives `V²≤5043/31250`; even with perturbation, `V²<81/500` and `b<9/20`.

Both the `23/40` nearest test and the `√r_c−2⁻¹⁸³` virtual lens test need radius `>1/2`. Neither is possible even with free rotations and translations.

## 2. Actual shifted-ball relaxation also fails

For a two-subset `M` put `a_M=c−𝟙_M/2`. Its squared norm is `3/10`; for disjoint M,N, `‖a_M−a_N‖=1`. The virtual vertices are equidistant from z, so the nearest scores are `(Qu_i)·(x−z)`. Choose i with maximal offset `−(Qu_i)·z`; take complementary pairs M,N outside i. Then `Q(a_M+t u_i),Q(a_N+t u_i)` strictly prefer i for `t=1/100`, regardless of offset ties. Their distance is 1, squared norms `3/10+2t/5+4t²/5=30408/100000<r` (since `i∉M,N`). For each endpoint before the t-shift and each virtual displacement, `‖a_M−bu_j‖²≤3/10+V²+3b/5<183/250<(43/50)²`. The inherited budget `R+‖z‖≤√(3/8)` gives `‖z‖<3/50`. Hence both shifted endpoints have distance `<43/50+3/50+1/100=93/100` to every virtual vertex. Real contacts are *not* included in this relaxation. Thus even keeping the exact, not enlarged, ball around 0 and requiring pairwise distance `≤1` cannot certify nearest-cell diameter `<1` using only the virtual constraints.

## 3. Admissible witnesses for the polar rule

Use the six sets `M=12,34,01,02,03,04`. For i=0 use M,N = `12,34`; for i=1,2,3,4 use respectively `02,34`; `01,34`; `04,12`; `03,12`. They partition the complement of i. For the actual `p_j`, `j>0`, one always has `a_M·p_j≥−33/200`: for `12,34` use `|a_M·e|<1/4`, `|a_M·d|=1/2`, `a_M⊥s,w`; for `0k` use `−a_M·e=3√5/20>1/3`, `|a_M·d|=1/4`, and `|a_M·s|,|a_M·w|≤1/(2√2)<3/8` with at most one nonzero. This gives the latter lower bound `A/3−B/4−3C/8>−5/32`. Therefore bottom squared distances are `≤r+63/100`.

**Per-contact choice, through `33/100`.** Given any z, take i maximizing `−u_i·z`, use its pair, and add the same `h=m(u_0+u_i)+t u_i` to both endpoints, where `t=1/20000`, `m=1/60` if `i≠0` and `r≥8/25`, else `m=0`. The unweighted i-score stays largest after the m-shift and becomes strictly largest after t, so offsets cannot move either endpoint. Distance is still 1. For `m>0` squared norms before t are `≤3/10+4m/5+6m²/5=941/3000`, so after t they are `<8/25`; with `m=0` they are `<31/100`. Bottom distances squared before h are `≤24/25`, and `‖h‖+ε<19/1000`; hence after motion and perturbation they are `≤24/25+2(19/1000)+(19/1000)²<1`.

For `p_0`, any M not containing 0 starts at squared distance `≤r+3/10≤63/100`, with the same motion bound. For `0∈M,m=0` necessarily `r<8/25`; the squared distance before t is `r+3/10+(3/10)√(5r)≤1999/2000` (use `√(8/5)<253/200`). For `0∈M,m=1/60`, the squared distance after the m-shift is `r+297/1000+(29/100)√(5r)≤19993/20000` (use `√(33/20)<257/200`). In both cases the t-shift and contact perturbation add at most `2(t+ε)+(t+ε)²`, leaving distance squared `<1`. The two points with the five contacts form the promised admissible set, independently of the template scale and without any restriction on z.

**Set-dependent choice, through `r_c`, exact box.** For unshifted `a_M` the `p_0` bound `r+3/10+(3/10)√(5r)≤1` holds through `r_c`, including equality. The other contact bounds hold as above; `‖a_M−a_N‖²=1−|M∩N|/2≤1` for every pair. The hull of all eleven generators (five contacts and six `a_M`) thus has diameter 1. On the open segment of the indicated M,N pair, i is strictly top in unweighted scores: the endpoint top sets intersect only at i. For each `T<1`, add two interior points at distance `>T` on each of the five segments to the eleven generators. This one finite set (at most 21 points) beats T for every z, even chosen after seeing the set; the compact hull itself gives supremal part diameter 1. Tie-breaking is immaterial.

In both actual witnesses the added generators are strictly inside `B(0,R)`; strict convexity gives the same for every noncontact point of the hull. Positive contact weights give `Σ λ_j‖p'_j−y‖²=r+‖y‖²` and affine independence forces minimal support five. Thus these are actual finite/compact obstructions, not merely outer-body failures.

## Residual and review gate

For a fixed admissible full-rank P, let `Ω=B̄(0,R)∩⋂ B̄(p'_j,1)`. With contact-dependent `(z,Q)` and `z∈int L`, the exact remaining test is `max_i diam(Ω∩C_i(z,Q))<1` for the closed cells. If some diameter is `≥1`, compactness and convexity give a same-cell pair at distance exactly 1; pull it slightly toward `z+δQu_i∈L` in the strict cell. The contacts, the original pair, and the pulled pair all lie in the hull of the contacts and original pair, hence form a diameter-one finite witness against any proposed subunit margin. Conversely a bound `<1` on all closed traces works for every admissible set with P. A uniform affirmative result on the full remaining shape/radius domain still needs one margin including all boundary degenerations; pointwise success would not establish it.

Review the variance certificate (no orientation restriction), actual-shifted-ball vs actual-contact scopes, the two quantifier orders in §3, and the included radii. Do not generalize the polar barrier to free rotations or to Open5 itself.
