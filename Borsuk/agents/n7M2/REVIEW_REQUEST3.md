# Target c=433/625: enlarged relaxation feasible, full (M) open

**For review.** `target6.json` is a six-dimensional exact assignment for all pair constraints, the 451 inherited cuts, all 689,052 five/fold cuts and every other cut of size ≥5 at `346399/500000 = 0.692798 < 433/625`. It excludes any above-target lower bound from those constraints, including their joint antipodal consequences. Any two additional cuts still admit a strict assignment by relabelling; full `(M)` remains undecided.

## 1. Exact coupled pair/cut inequalities

Use outward unit rays, omitted masks, and an antipodal pair `b,−b` of free nonsingleton Boolean centres. Hold the other rays fixed, including the axes. The incident pair constraints become slabs: `ℓ≤b·u≤h` after absorbing both signs. For every cut of the form `{σ b}∪R` with `σ=±1`, the exact incident inequality family is

`σ b·q ≤ c` for every unit `q` with `r·q>c` for all `r∈R`.

A cut containing both antipodes is automatically safe since `c>0`. The displayed inequalities and the pair slabs define a convex intersection of halfspaces; a unit point in that intersection is **equivalent** to simultaneous feasibility of all incident cuts and pairs, for the fixed other rays. Indeed, the omitted union has a common cap hit iff a test direction violates its inequality. The probe sets are open; equality directions are not tested except by limits. No looser pairwise or separately chosen centre substitutions enter this description.

For a cut with a fixed candidate `y∈conv(R)`, its segment to `σ b` meets the `c`-ball iff `‖y‖≤c` or

`σ b·y ≤ c²−√((1−c²)(‖y‖²−c²))`.

For `‖y‖>c`, write the segment with nonnegative ratio `t` of the coefficient of `σ b` to that of `y`. The norm inequality is the quadratic `(1−c²)t²+2(σ b·y−c²)t+‖y‖²−c²≤0`; both outer coefficients are positive, giving the exact discriminant and sign condition. The full cut permits any such `y`. For one nonempty incident pair slab `ℓ≤(σ b)·u≤h` with unit `u`, the sharp lower dot in this test is `s(u·y)−√((1−s²)(‖y‖²−(u·y)²))`, with `s=clamp(−(u·y)/‖y‖,ℓ,h)` (intersect the slab with `[-1,1]` first). This follows by aligning the orthogonal component opposite that of `y` and minimizing over `s`. The relaxation must use the **same** centre across different slabs and cuts; separately minimizing yields only necessary tests.

For a reflected double exchange `{a,b}∪R`, `{−a,−b}∪R`, set `m=(a+b)/2`, `d=(a−b)/2` and `P=proj_(d⊥)`. Each sign must have some `y∈conv(R)`, `t∈[0,1]` with

`‖±t m+(1−t)Py‖² + max(0,(1−t)|y·d/‖d‖|−t‖d‖)² ≤ c²`.

If `d=0`, use `P=Id` and zero residual. Indeed `m⊥d` and the segment coefficient along `d` ranges from `−t` to `t`. Cancelling the orthogonal-coordinate remainder as far as that interval allows gives the stated distance exactly, rather than dropping it as in the projection-only bound. Both tests share `a,b`, their dot and every incident pair constraint.

## 2. Exact target decision for the enlarged system

Use the same integer-ray table and exact signed-pair/DFS semantics as RR2. At `346399/500000`, `verify_family.py --scope five` accepts `target6.json`: 76,609 prefixes and 27,758 integer hull prunes, all 238 typed caps in the six-dimensional sum-zero hyperplane. Positivity, Boolean complements, positive axis dependence and common radial axes are all checked. No added coordinate or fixed-shape hypothesis. Strict feasibility at target follows because increasing `c` weakens every pair and cut test. Table SHA-256: `0bc8d89210372fd19f15c579d454178ed380e12853d597edc3c6612e611b52f6`. Rooted batch fitting from the RR2 five/fold table, then three local LP repair steps, proposed the table; neither optimization result is trusted by replay.

At `433/625`, full replay instead finds `z124,z122,w89`, a minimal mixed triple with private bits `4,2,1`. The integer probe `Q=(935281,1100576,1654549,−802107,−799714,−595955,−1492630)` strictly hits all three outward caps by positive dots and exact squared comparison. This is a smallest **cut size** missing from the enlarged system on this assignment: all pairs pass. No free-centre obstruction follows from the triple.

## 3. Exact support bounds: why one or two extra cuts do not decide it

Start from the RR2 DFS. Instead of exiting at an unverified full union, `Coverage` charges it as possibly bad; all omitted branches have a certified empty subcut or cannot contain a minimal union. This conservative charge set is safe under every relabelling; projection weights only propose exact integer hull witnesses. All searches abort on a truncated budget.

**First test, original 451 baseline.** For `strong.json` at `692799/10⁶`, charge 486 five/fold cuts. The 441 skeleton cuts are label-invariant. Keep those permutations for which none of the ten anchored cuts maps to a charged cut; 4,852 of 5,040 remain. A single cut of an orbit with `m` charges out of `n` members spoils at most `5040·m/n` permutations; the maximum is 864 (36 of 210). Five additions cannot cover all 4,852. For a six-cut cover every member must cover at least `4852−5·864=532` admissible permutations: five eligible orbits and 651 labelled cuts. For each possible largest set `P` of spoiled permutations, bound a six-set union by `|P|` plus the five largest sizes of other sets outside `P`, none larger than `P` before subtraction. No pivot reaches 4,852. Thus **any six** additions from five/fold are strictly feasible with all pairs and the 451, even when their rays use the same antipodal variables. This test moved the geometry by relabelling rather than freezing the failed witness.

**At target, all remaining cuts.** The enlarged scope is label-invariant: it contains the ten anchored folds and the invariant 441. The full conservative inventory for `target6.json` at `346399/500000` charges only **1,981 triples and 1,007 non-fold four-cuts**, none at sizes 2 or 5–7. No orbit is fully charged. Worst orbit fractions are `27/35` for triples and `5/14` for fours. A pair of added cuts could cover all 5,040 relabellings only if both charges are at least `8/35`. Of seven eligible orbits (945 labelled cuts), no pair's exact bitset union covers all relabellings. Thus any one or two additional cuts from full `(M)` can be imposed **simultaneously** with the enlarged scope and all ≥5 cuts at the strict threshold. A hypothetical infeasible augmentation needs at least three added cuts. This is a support lower bound, not the exact minimum size of a globally infeasible core.

**Focused remaining test, numerical only.** The observed mixed triple belongs to a 420-cut orbit: for distinct root `i` and leaves `j,k`, take `a=z_{ij}, b=z_{ik}`, `T=[7]−{i,j,k}`, and cuts `{−a,−b,w_{(T−h)∪i}}` for each `h∈T`. `check_exchange.py` also adds `{a,b,w_T}` and the two signs of `{±a,±b,w_{T∪i}}`, for a 735-cut diagnostic including the exact reflected constraints. From `target6.json`, eight bounded batches with all original variables free left max pair/cut residuals `.004698/.004398` at working `c=.692795`. This is not an infeasibility result. The next gap is not any single cut in that orbit; it is joint compatibility among multiple remaining triples or non-fold fours.

## Replay

```sh
p=Borsuk/agents/n7M2
clang++ -std=c++17 -O3 -shared -fPIC Borsuk/agents/n7M/scan.cpp -o "$p/scan.dylib"
python -O "$p/verify_family.py" "$p/target6.json" --c 346399/500000 --scope five
python -O "$p/check_coupled.py"
python -O "$p/check_coupled.py" --gap
python -O "$p/verify_family.py" "$p/target6.json" --scope full  # rejects on the strict triple
```

NumPy supplies proposals only. The certificate is not a colouring or Lean settlement. Recent/prior-work screen: [LITERATURE.md](LITERATURE.md).
