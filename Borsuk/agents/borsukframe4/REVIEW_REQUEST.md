# Review request: orthogonal chord reductions and obstructions

Check the simultaneous sign-equivariant tests, completion support argument, generic dimension counts, true compatibility of centred inputs and fixed-outer-body interpretation. Independently audit the direct CNF and integer embedding checks. Both decisive proofs use forward RUP from plain CDCL; [the map](MAP.md) is numerical and is **not** a premise of the obstruction. The issue is only exclusion of whole bodies for every admissible datum. Neither adaptive frame choice nor diameter-one subsets are excluded.

The complete [proof](PROOF.md) follows.

---

# Orthogonal chord frames in dimension four

**Claims for review.** Two orthogonal centred chords at r = 0.355 and three at r = 0.366 leave bodies that cannot be covered by five sets of diameter 1 (§4). In the other direction, every compact diameter-one set X ⊂ ℝ⁴ in a centred ball of radius √r < 1 admits a simultaneous balanced chord relaxation with **three** midpoint parameters for two chords, or **six** for three. In particular these bounds are independent of contact count. This is a geometric reduction, not a five-colour theorem.

## 1. Completion and parity

Use diameter-one units (divide the coordinates of [the balanced diameter lemma](../borsuksector4/PROOF.md) by √3). Its proof works for √r < 1, including the range r > 1/3: adjoin the ball of radius 1−√r and take a maximal diameter-one extension K. K is an intersection of closed unit balls and the adjoined ball keeps it inside the original ball.

Here is the support step in detail. At a maximizer x for unit direction e, the active unit vectors x−y, y ∈ K, ‖x−y‖ = 1, form a nonempty compact set. They have dot product with x at least (1−r)/2, so their positive hull is closed. If it excludes e, separate e from it by a linear functional v with v·e > 0, nonpositive on that hull. Subtract a small positive multiple of x from v to make its values on all active vectors strictly negative, preserving v·e > 0. For sufficiently small t > 0 this gives x+tv ∈ K by uniform strict improvement near active centres and compactness off their neighbourhood, a contradiction. Thus e is a nonnegative linear combination of the active vectors with sum of coefficients ≥1. Expanding unit-ball inequalities and adding with those coefficients gives

    2e·(z−x) ≤ −‖z−x‖²    for every z ∈ K.

Hence x = x(e) is unique and x−e is within 1 of all K, so belongs to K by maximality. It must equal x(−e) by diameter. Uniqueness and compactness give continuity. Write M(e) = x(e)−e/2, a continuous even map. The equation M(e)·e = 0 is odd. At a zero the endpoints M(e)±e/2 belong to K and ‖M(e)‖² ≤ r−1/4.

**Parity lemma.** On an ordered orthonormal k-frame in ℝ⁴, 1 ≤ k ≤ 3, prescribe 4−i continuous real equations of type i, for each i = 1,…,k. Type i means odd under reversal of eᵢ and even under every other column reversal. There is a simultaneous zero. Equations may be identically zero.

This is the sign-action case of the [Stiefel Borsuk–Ulam theorem](https://arxiv.org/abs/1902.00935). For clarity, form the compact smooth manifold of ordered orthogonal **lines** by quotienting the Stiefel manifold by independent signs. Its dimension is Σ(4−i), by successively choosing lines. The tests give a section of the direct sum of 4−i copies of the i-th line bundle for each i (multiply each scalar by eᵢ). This bundle has rank equal to the base dimension. For a fixed orthonormal basis f₁,…,f₄, use the reference equations eᵢ·fⱼ = 0 for j > i. Their unique zero as lines is the coordinate flag, and the differential is invertible there: the lower triangular entries below the diagonal of the infinitesimal skew matrix in the first k columns are free coordinates. This section therefore has odd zero count. If another continuous section were nowhere zero, a sufficiently close smooth approximation would also be nowhere zero. Connect it to the reference section by linear interpolation, smooth and constant near the ends after reparametrization. By relative transversality perturb the homotopy in the interior to be transverse to zero. Its zero set would be a compact one-manifold with exactly one boundary point, impossible. This proof uses only standard smooth approximation and transversality; it needs no regularity of K.

## 2. Simultaneous choices and parameter counts

Use balance as one type-i equation per chord. An additional constraint eᵢ·M(eⱼ) = 0, j ≠ i, is type i since M is even. All sites come from the **same** K, hence obey every compatibility inequality in [MAP.md](MAP.md). Rotate the frame to the coordinate axes; signs and permutations are discrete. Counts are for fixed r.

| Chords | Generic count after rotation | Further equations | Reduced count |
|---:|---:|---|---:|
| 1 | 1 | none | 1 |
| 2 | 5 | e₁·m₂ = e₂·m₁ = 0 | 3 |
| 3 | 9 | e₁·m₂ = e₁·m₃ = e₂·m₃ = 0 | 6 |

Indeed each mᵢ = M(eᵢ) has three coordinates before the residual orthogonal action. One vector modulo O(3) has only length; for two vectors quotient their two transverse components together by O(2), losing one dimension. Three leave only a sign. With the new tests both midpoints for k = 2 lie in the same complementary plane and are specified by their 2 × 2 Gram matrix. For k = 3 the three midpoints have the forms

    m₁ = (0,a,b,c),   m₂ = (0,0,d,f),   m₃ = (0,0,0,g).

The per-column test counts, including balance, are (2,2) and (3,2,1) respectively. For two chords pad the first type with one identically zero equation. No minimization over the choice of chord is claimed. Degenerate configurations may require fewer parameters. Every X lies in the ball intersected with the unit balls at the chosen endpoints, because X ⊂ K.

**With one contact.** Fix p of norm √r and take two chords. In the two-chord row replace the type-2 additional test by e₂·p = 0 and add e₁·p = 0 as the last type-1 equation. Thus both directions are perpendicular to p and e₁·m₂ = 0. Orient p along the fourth coordinate axis. There are just five free midpoint coordinates and no further continuous group action.

**Compatibility of the centre case.** For the six radii tested, all centred chords are permitted even with four or five minimal contacts. Take a regular tetrahedron with coordinates √(r/3)(±1,±1,±1,0) of even sign parity. Squared pair distances are 8r/3 ≤ 1 and every tested axial component has magnitude ≤ √(r/3) ≤ 3/4−r. Alternatively take five sites √(5r/4) times the projected coordinate vectors in the sum-zero hyperplane of ℝ⁵. Choose up to three chord directions among

    (1,1,−1,−1,0)/2, (1,−1,1,−1,0)/2, (1,−1,−1,1,0)/2.

Again squared contact distances 5r/2 ≤ 1 and the axial components have magnitude ≤ √(5r/4)/2 ≤ 3/4−r. These are precisely the extra bounds for distances to the centred endpoints. In both examples equal weights balance the affinely independent sites, forcing the minimum ball by averaging squared distances. Adjoining the chord endpoints gives a diameter-one set, and completion preserves them. This exhibits *available* frames, not a claim that every possible frame in a completion is centred.

## 3. Combined-data families

Select four or five affinely independent balancing contacts pⱼ of a minimum ball, positive weights λⱼ summing to one. Order by decreasing λ, breaking ties arbitrarily. Existence for compact X follows by separation of zero from the contact hull (a small shift toward that hull would reduce the radius) and elimination of redundant weights. Use closure first for nonclosed X. Any selected subset of b ≤ 4 contacts is specified up to orthogonal maps by b(b−1)/2 scalar products, since its diagonal is fixed. The following counts are maximum numbers of continuous coordinates for fixed r. The constraints from hidden contacts can only shrink these domains.

| Data | Parameters | Why |
|---|---:|---|
| H1BB: heaviest plus two transverse balanced chords | 5 | §2, with one cross constraint |
| H2B: heaviest two plus balanced chord perpendicular to both | 4 | one product and three midpoint coordinates; its direction rotates freely in the complementary plane before fixing m |
| H3B: heaviest three plus balanced chord perpendicular to their differences | 7 | three products; one direction angle relative to the projected contacts; three midpoint coordinates |
| H3P: same three plus longest projection pair and cylinder | 7 | three products; one angle, projection length and two planar coordinates |
| H4: heaviest four of five | 6 | six products |
| H4: all four of four | 5 | a rank-three Gram matrix; one determinant equation, or four points on a 2-sphere modulo O(3) |
| All five (comparison) | 9 | five points on a 3-sphere modulo O(4) |

For H3B/H3P write V for the plane of contact differences and U = V⊥. H3B uses §1 restricted to the circle of U. For H3P maximize the norm B of the projection to U over the same K. Width one gives 1/2 ≤ B ≤ √r. A maximizer P supports in the direction e of that projection; by §1 the opposite Q = P−e belongs to K. Thus P = u+Be, Q = u+(B−1)e with u ∈ V; use both unit balls and the cylinder ‖proj_U x‖ ≤ B. In particular these data define relaxations **for every X with the stated support count**, even though the numerical search probes only some admissible shapes. The chosen sites are auxiliary points of a completion; they need not be points of X.

The radius bound for k balancing contacts follows by averaging squared distances with their weights: 2r ≤ 1−Σλⱼ² ≤ 1−1/k. Thus above 1/3 only k = 4,5 matter. Below and at 1/3 the three-contact case also matters and is not included in the mixed-data rows.


## 4. Finite obstructions to a partition of the whole relaxed body

For k centred chords along coordinate axes the relaxation in diameter-one units is
$$
 \Omega_k(r)=\{x: \|x\|^2\le r,\quad \|x\|^2+|x_i|\le 3/4\quad(1\le i\le k)\}.
$$
Removing chord pairs or increasing r can only enlarge the relaxation. **No five subsets of diameter ≤ 1 cover this relaxation** at r ≥ 0.355 for k = 1,2 or r ≥ 0.366 for k = 3. This includes the reduced frame conditions from §2. The conclusion concerns using the whole body for *every* admissible frame. It does not exclude adapting the frame to X or using compatibility between additional points.

Each witness file contains four integers per line, scaled by 10⁷.

| Witness | r | k | Points | Edges > 1 |
|---|---:|---:|---:|---:|
| [unit-2-355.txt](unit-2-355.txt) | 0.355 | 2 | 1400 | 241493 |
| [unit-3.txt](unit-3.txt) | 0.366 | 3 | 1200 | 190794 |
| [unit-2.txt](unit-2.txt) | 0.366 | 2 | 1200 | 195324 |
| [unit-1.txt](unit-1.txt) | 0.366 | 1 | 1200 | 171027 |

The first two rows suffice for the exclusion. All four have passed proof checking. Interpret each line as a point x. [obstruct.py](obstruct.py) checks the inequalities above exactly and joins pairs at distance **strictly greater** than 1. Each such pair must be separated in any diameter-≤1 covering: assign any one covering label to each point. It therefore suffices that the finite graph is not five-colourable.

Two encodings:

1. Direct encoding. For vertex i, use variables meaning it has each of the five colours. Require at least one per vertex; forbid both ends of each edge to have the same colour. After ordering vertices with a greedy clique first, at position j (one-based) require a colour among the first min(j,5). This is harmless by naming colours in order of first use. Multiple assigned colours never invalidate the reduction: choose any permitted one. The direct clauses use the actual integer squared distances. Kissat generated an UNSAT proof and drat-trim verified it for each graph. For the two decisive cases the replay uses plain CDCL and forward RUP checking without deletions.
2. [Compressed encoding](../borsukcell5/MAP.md). Delete isolated vertices and those whose neighbourhood is contained in another retained vertex's; each deleted vertex can copy its dominator. Child-to-parent implications with binary clauses on complete bipartite subgraphs encode all remaining conflicts. The independent solver also returned UNSAT.

The centred inputs in §2 show that these constraints can actually occur with either support count. The obstructing sample itself need not have diameter one; indeed it has larger distances. There is no contradiction with the known five-part result on actual sets at this radius.


**Stability.** For unit-3.txt the stronger exact checks in [checks.py](checks.py) are ‖x‖² ≤ 0.3659995 and ‖x‖²+|xᵢ| ≤ 0.749999. Thus the same obstruction works for r ≥ 0.3659995 if ‖mᵢ‖ ≤ 4·10⁻⁷: adding each offset increases the squared distance to its site by at most 2‖mᵢ‖+‖mᵢ‖² < 10⁻⁶. The checks reject a point outside the ball, one outside only an axial cut and a falsely decreased radius.


### Replays

From the repository root, with assertions enabled and Kissat and drat-trim on PATH (or set KISSAT and DRAT_TRIM to their executables):

```sh
cd Borsuk/agents/borsukframe4
run() { uv run --no-project --with numpy --with scipy --with python-sat python "$@"; }
run checks.py
run obstruct.py unit-3.txt
run obstruct.py unit-2-355.txt
```

The latter checks use only the integer files, not a reconstruction from the sampler. For the compressed cross-checks, in a copy run `run obstruct.py 1`, `run obstruct.py 2`, `run obstruct.py 3` and `run lower355.py`. These regenerate the samples and may replace files; integer membership and distance tests are decisive, not the floating-point proposals.

The three-chord sample was generated by clamping directions to retain points near both the sphere and the axial cuts. The base map instead uses radial truncation. Thus the exact obstructions can be stronger than the lower column of [the map](MAP.md). All conclusions are about fixed outer bodies. A compact subset of diameter one still requires a separate argument; this construction cannot be used to disprove Borsuk's conjecture.

