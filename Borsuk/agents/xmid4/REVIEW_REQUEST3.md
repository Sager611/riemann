# Wave 3 — FREECAP implication cores

**Target (predeclared):** `T₀=9999/10000`, squared radius `[17/50,71/200]`, four minimal contacts with weights `≥1/5`, facet distances `≥7/50`. Sides are the continued B(0.365) sites; least index on ties. Neither a band-wide exclusion nor an admissible contradictory cycle was obtained. The claims below reduce the remaining exclusion problem; they are not Open4 coverage.

## F. Exact quotient and small cores

Let `G` be the graph of distances `>T₀`, `H` its same-side edges. FREECAP chooses an independent cap in `G` covering every edge of `H`. Each `H` edge has exactly one endpoint in cap. Therefore:

- An odd cycle in `H` obstructs. Otherwise take the two parts in every nontrivial connected component of `H`, select exactly one per component, and discard isolated vertices from the cap. Each part is G-independent: the whole component has one side label, so any far pair in a part would already be an `H` edge. Between components, forbid each pair of parts linked by any G edge. This quotient 2-SAT is equivalent, and has no initial unit clauses. All its cross edges are between different side labels.
- `G` is K₄-free on this band. For four points the sum of six squared distances is `4Σ|xᵢ|²−|Σxᵢ|² ≤ 16r < 6T₀²`. Likewise `G` is triangle-free when `r≤T₀²/3`.

**At most five non-isolated H vertices:** every obstruction contains a monochromatic triangle, a monochromatic 5-cycle, or the five-vertex fan `a₁−b₁−b₂−a₂` with hub `a` joined to all four (`a,a₁,a₂` on one side, `b₁,b₂` on another). These all obstruct. Proof: an odd `H` cycle here has length 3 or 5. In the bipartite case, zero or one nontrivial component is feasible. For two components all four choices must be forbidden. Two edges would then give a K₄. The only other sizes are 3 and 2, with the 3-path centred at `a`. Both `bⱼ` must be far from `a`, and each must be far from a leaf. No leaf can be far from both `bⱼ` (K₄), giving the fan. The fan also forbids all four choices directly.

**Exactly three nontrivial components, each an edge:** let the `H` edges (rungs) be `aa′, bb′, cc′`. Up to rung and endpoint swaps, UNSAT is equivalent to containing at least one of these cross-edge sets:

| Core | Required cross edges |
|---|---|
| Separate guards | `ab, ab′, a′c, a′c′` |
| Shared guard | `ab, ab′, cb, cb′, a′c′` |
| Diamond-ear | `ab, ab′, a′b, a′c, b′c′` |
| Triangular prism | `ab, bc, ca, a′b′, b′c′, c′a′` |

Each guard triangle forces its singleton endpoint out. Thus the first two rows forbid both choices on a rung, or force adjacent mates in. In the diamond-ear the triangles force `a,b` out, `a′,b′` in, excluding both endpoints of the third rung. A prism demands three cap points but its two triangles admit at most two.

For necessity, first suppose some endpoint sees both ends of another rung, say `a` sees `b,b′`. This pins `a′` in. If it excludes both ends of C, obtain separate guards; it cannot exclude both ends of B (K₄). Otherwise take the nonempty sets of remaining choices on B and C. For failure all pairs across them must be edges. Both sets cannot have size two (K₄). If both singleton, rename them `b′,c′`; this is diamond-ear. If only B singleton (`b′`), then `b` sees both A endpoints and `b′` sees both C endpoints: separate guards with B central. If only C singleton (`c′`), then `c′` sees both B endpoints and `a′c` is an edge, giving shared guard after swapping C ends. If no endpoint sees both ends of another rung, each cross pair of rungs has 0, 1, or 2 edges forming a matching. A 2-edge matching enforces a parity between the rung choices. With two such parities there are two complementary choices, so at most one remaining singleton cross edge cannot kill both. With one parity, at most two forbidden assignments on two remaining bits cannot kill all four. With none, three singleton constraints exclude at most six of eight assignments. With three parities only inconsistent parity fails; then the three *forbidden* matchings have even parity and can be relabelled into the two triangles shown.

Consequently on the widened lower band `[.305,T₀²/3]`, FREECAP gives the uniform `T₀` whenever `H` has at most four non-isolated vertices, or is a matching of at most three edges. Those are graph subclasses, not all admissible sets.

## G. Exact geometric restrictions for longer cores

**Common far neighbours.** For any far pair `a,b`, put `m=(a+b)/2`. We have `|m|²≤r−T₀²/4`, and any common far neighbour `x` satisfies `x·m<r−T₀²/2` (average its two far dot-product bounds). If a common neighbour exists, `m≠0`. With `u=−m/|m|` and `σ=(T₀²/2−r)/|m|>0`, each such `x` lies in the ball centred at `σu` of squared radius `r−σ²`, by expanding `|x−σu|²`. Its diameter squared is bounded by

`4(r−(T₀²/2−r)²/(r−T₀²/4)) = T₀²(3r−T₀²)/(r−T₀²/4)`.

The expression increases with `r`. Hence the two wings of any far diamond have distance `<.48` at `r=.34`, and `<.8` throughout the starting band. This does not forbid the diamond itself.

**Side-specific chord constraint.** For two monochromatic far chords with different side labels, write their endpoints `m±u/2, n±v/2` and let `g` be the linear part of the first side score minus the second. Dominance at the four endpoints implies `g·(m−n)≥(|g·u|+|g·v|)/2`. Averaging the opposite-sign and same-sign cross distances gives `|m−n|²≤1−(|u|²+|v|²+2|u·v|)/4`. These constraints use actual compatibility and two distinct site winners, not just outer-body widths.

**Slack reduction, not a grid proposal.** Fix a frame and sign. A contradiction at `T₀` persists in a restricted witness at `T₀−2δ` (`0<2δ<T₀`): take a maximal δ-separated set of representatives per side label and send every point to a same-side representative within δ. Each far edge still maps to a far edge, so a solution on the representatives would pull back. The four contacts and endpoints of an actual diameter pair can be kept (also keep a sign-forcing point when needed). Packing δ/2 balls bounds the number of representatives by `4(1+2√r/δ)^4`. This is not a usable small-core bound, nor does a unit-edge-only exclusion imply a uniform margin.

## Numerical tests and residual

No candidate had strict slack. On the original band: c26 fan −.01520, same-colour path −.02129; tied triple-prism −.01314 best, generic prism −.00781 best; C3/C5 −.01083 best; diamond-ear −.00295 best (c29 continuation); shared guard −.03293 best. Widening to `[.305,.355]`: same-colour disk −.00487, C5 −.00339. These are local optimizer outcomes, not geometric exclusions.

New analytic test (also negative numerically): place a half-unit disk parallel to the common kernel D of two side-score differences, centred at a triple tie. Require a small thickening in D⊥ to fit the circumball, contact balls and oriented slab, with the fourth site strictly lower there and the normal forced. For sufficiently large odd N and evenly spaced plane unit vectors `wᵢ`, use `c+bMwᵢ±Dwᵢ/2`, `b=tan(π/(2N))/2`, with M and D orthogonal isometries into the respective planes. Rungs are unit with identical winning side. Each rail's longest chords give a unit odd cycle (step `(N−1)/2`, coprime to N). Cross squared distances are `1+(2b²−1/2)(1−cos Δ)≤1`. Selecting one cap point per rung would require alternating rails along the odd cycle, impossible. No actual disk met these conditions: best seam slacks −.06776 original, −.05154 widened. This is not an admissible-set witness without the contact/score conditions.

**Next proof obligation:** exclude arbitrary contradictory components using actual cone score geometry; small-core exclusions do not suffice. A uniform positive result on all finite members of a parameter sub-band needs `FiniteMargin` (keep the chosen contacts in finite subsets); no Lean claim. The graph-feature subclasses above do not imply coverage of the radius band.

```sh
D=Borsuk/agents/xmid4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
bash .scratch/memcap.sh 290 20 uv run --no-project --with numpy python -O "$D/cycle_core_check.py"
```
Expected: 49,848 five-or-fewer graph/label cases (4,103 UNSAT); 2,827 K₄-free three-rung cases (678 UNSAT). Checker also verifies each displayed cross-edge template loses UNSAT on deleting any cross edge and checks the rational radius constants.

## H. One-bridge continuation (13:35 brief)

**Exact clause-deletion criterion, same X and frame.** Suppose `H` is bipartite. Keep all its XOR constraints and let `F(S)` retain only the different-side far clauses indexed by `S`. Then full FREECAP fails iff some satisfiable `F(S)` forces both endpoints `u,v` of an unused opposite-side far edge into cap. Necessity: choose an inclusion-minimal set of different-side clauses causing failure (nonempty because the H-only system is satisfiable); delete one clause `¬u∨¬v`. Every remaining model must violate it. Sufficiency: reinserting the clause excludes every remaining model. No disjoint-arm hypothesis. If the edge separates two independent pieces of the clause graph, this is precisely one forced endpoint in each piece (or one piece already fails).

For satisfiable 2-SAT, a literal `u` is forced iff `¬u→u` in its implication graph. To see necessity, add the unit `¬u` (arc `u→¬u`); the resulting contradiction uses the new arc in a strongly connected component, so there is a return path `¬u→u` not using it (truncate at first `u`). Thus inserting the bridge gives both paths for `u`: `¬u→u`, and `u→¬v→v→¬u`. The exact residual is: for every admissible frame, prove H bipartite and prove the forced-in set of every satisfiable `F(S)` G-independent. Checking disconnected arms alone is insufficient.

**Reviewer falsification pilot, unchanged band/threshold.** Prescribe two triangle-plus-tail arms on the same contact frame, with site pairs `(1,4)/(3,2)`, one opposite-side far bridge between their forced tips, opposite tip heights, and other cross pairs not far. Fixing E's contact frame and arm at `r=(147/250)²` returned slack `−.10107`; two simultaneous fits in c26 returned no candidate passing primal residual tolerance. Numerical only. Tip-distance quadratic dual and site-2 enclosing-ball dual did not certify exclusion. No further motif or grid runs.

**Exact one-way bridge on the E frame, `r∈[.345,.346]`.** Add `v=(-377073,5470956,27343,-924575)/10⁷` to the nine points in `REVIEW_REQUEST2.md`. It is strictly interior, belongs to side 3, has negative height, and its only new far edge is to the forced positive-height tip D (side 1), with `T₀²<|D−v|²≤1` (approximately `.99989999` squared). Thus far bridges from forced-in points do exist on the same fat contacts. The existing literal path is `¬D→A→¬B→C→¬A→D`. The bridge gives `D→¬v`, but cannot supply the return: v has no same-side far mate even in a further extension preserving this frame/radius. The ten-point fixture has cap `{C,D}`.

**Mate bound.** Write `ℓ₃−ℓⱼ=gⱼ·x+bⱼ` for `j=1,2`; use `μ=(12/25,41/100)` and `e=v−Σμⱼgⱼ`. Every site-3 point `w` in the circumball satisfies `v·w≥−Σμⱼbⱼ−√r|e|`, so

`|w−v|² ≤ r+|v|²+2Σμⱼbⱼ+2√r|e| < 39/50 < T₀²`.

`bridge_check.py` verifies the strict rational bound: the residual e is affine in `√r`, so its squared norm is bounded at the two bracket endpoints; bound `r,√r` by their upper bracket and compare squares after checking the sign. The same endpoints bound contact distances (convex) and strict site comparisons (affine). E already supplies the unique forced frame and unit diameter. The new literal `¬v` has no outgoing implication and `v` has no incoming one, so neither bridge arc lies on *any* directed cycle of a same-frame extension. This excludes a return only at this tip, not every location of the bridge.

```sh
bash .scratch/memcap.sh 290 15 uv run --no-project --with numpy python -O Borsuk/agents/xmid4/bridge_check.py
```

No certified two-way witness or band-wide margin. Review requested for the deletion equivalence and exact one-way bridge, not the numerical negatives.
